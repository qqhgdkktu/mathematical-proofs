"""Rebuild all four-word sectors. Python 3.10+ and a C++17 compiler with int128."""
import argparse
import concurrent.futures
import itertools as it
import os
from collections import defaultdict
from pathlib import Path
import subprocess
import tempfile

if not __debug__:
    raise RuntimeError("Run without -O")

HERE = Path(__file__).resolve().parent
# Bloch multiplier 542/769. D is the common denominator for each site.
D, T, K, H = 1538, 1084, 1311, 227
SCALE = 1 << 48
assert (2*K, 2*H) == (D+T, D-T)
BITS = [tuple((i >> j) & 1 for j in range(5)) for i in range(32)]


def representatives():
    def permute(c, perm):
        value = sum(((c >> j) & 1) << i for i, j in enumerate(perm))
        return value if value < 8 else value ^ 15

    group = [[permute(c, perm) for c in range(8)]
             for perm in it.permutations(range(4))]
    for cols in it.combinations_with_replacement(range(1, 8), 5):
        words = tuple(sum(((c >> i) & 1) << j for j, c in enumerate(cols))
                      for i in range(4))
        if len(set(words)) < 4:
            continue
        if min(tuple(sorted(p[c] for c in cols)) for p in group) == cols:
            yield cols, words


def det(a):
    if not a:
        return 1
    return sum((-1)**i * row[0] * det([r[1:] for r in a[:i]+a[i+1:]])
               for i, row in enumerate(a))


def labeler(words):
    # Choose independent rows and pivot columns. Clear denominators in
    # Cramer's rule, retaining residue classes as well as the free coordinates.
    for rank in [3, 2]:
        for basis in it.combinations(words[:3], rank):
            rows = [BITS[i] for i in basis]
            for pivots in it.combinations(range(5), rank):
                mat = [tuple(x[j] for j in pivots) for x in rows]
                delta = det(mat)
                if delta:
                    break
            if delta:
                break
        if delta:
            break
    assert delta

    def label(x):
        entry = tuple(x[j] for j in pivots)
        quot = [det(mat[:i]+[entry]+mat[i+1:]) // delta for i in range(rank)]
        return tuple(v-sum(q*r[j] for q, r in zip(quot, rows)) for j, v in enumerate(x))

    assert all(label(BITS[w]) == BITS[0] for w in words)
    # This also checks that the chosen rows generate the whole integer lattice.
    return rank, label


def sectors(cols, words):
    rank, label = labeler(words)
    outputs = defaultdict(list)
    for i, x in enumerate(BITS):
        outputs[label(x)].append(i)
    keep = set()
    cells, ops = {}, {}
    for q, targets in outputs.items():
        # A match gives a site permutation within equal columns taking
        # one output to another and therefore matching their entire sectors.
        key = min(tuple(sum(BITS[v][j] for j, c in enumerate(cols) if c == a)
                        for a in sorted(set(cols))) for v in targets)
        if key in keep:
            continue
        keep.add(key)
        parts = defaultdict(int)
        for i, c in enumerate(cols):
            parts[c, tuple(BITS[v][i] for v in targets)] |= 1 << i
        cells[q] = tuple(parts.values())
        ops[q] = defaultdict(list)
    for i, x in enumerate(BITS):
        for j, y in enumerate(BITS):
            q = label(tuple(a-b for a, b in zip(x, y)))
            if q not in ops or i == j == 0:
                continue
            sig = tuple((u & m).bit_count() for m in cells[q] for u in (i, j, i & j))
            ops[q][sig].append((i, j))
    for q in ops:
        yield rank, outputs[q], list(ops[q].values())


def gram(words, targets, orbits):
    """Integer matrices G[a,b] multiplying conjugate(u[a]) * u[b]."""
    def image(i, j, x):
        if (i ^ j) & (j ^ x):
            return 0
        r, s = (i ^ j).bit_count(), (j ^ x).bit_count()
        return T**r * K**(5-r-s) * H**s

    m = len(orbits)
    index = {v: k for k, v in enumerate(targets)}
    A = {(i, j): [[0]*m for _ in range(m)] for i in range(4) for j in range(4)}
    C = [[[0]*m for _ in targets] for _ in words]
    rho = defaultdict(list)
    for a, x in enumerate(words):
        for b, y in enumerate(words):
            for k in range(32):
                v = image(x, y, k)
                if v:
                    rho[x ^ y ^ k, k].append((a, b, v * D**5))
    for p, orbit in enumerate(orbits):
        for i, j in orbit:
            for a, x in enumerate(words):
                v = image(i, j, x)
                if v:
                    C[a][index[i ^ j ^ x]][p] += v
        for r, other in enumerate(orbits):
            for i, j in orbit:
                for k, l in other:
                    if i == k:
                        for a, b, v in rho.get((l, j), ()):
                            A[b, a][p][r] += v
                    if j == l:
                        for a, b, v in rho.get((i, k), ()):
                            A[b, a][p][r] += v
    for (a, b), block in A.items():
        for u, v in zip(C[a], C[b]):
            nz = [(j, y) for j, y in enumerate(v) if y]
            for i, x in enumerate(u):
                if x:
                    for j, y in nz:
                        block[i][j] -= 2*x*y
    for (a, b), block in A.items():
        assert list(zip(*block)) == list(map(tuple, A[b, a]))
    return A


def coefficients(A, sign):
    # sign==0: four real nonnegative variables. Otherwise replace u[3]
    # by sign*x[3]+i*x[4], and realify the Hermitian operator matrix.
    m = len(A[0, 0])
    d, n = (5, 2*m) if sign else (4, m)
    yield d, n
    for i, j in it.combinations_with_replacement(range(d), 2):
        a, b = min(i, 3), min(j, 3)
        factor = sign if (i == 3) != (j == 3) and sign else 1
        imaginary = i < 4 and j == 4
        lhs, rhs = A[a, b], A[b, a]
        row = []
        for p in range(n):
            for r in range(p, n):
                val = 0
                if imaginary == (p < m <= r):
                    # top-right block is minus the imaginary part
                    h, k = p % m, r % m
                    val = rhs[h][k] + (-1 if imaginary else 1)*lhs[h][k]
                    val = (SCALE*factor*val) // (2*D**10)
                row.append(val)
        yield row


def verify_type(job):
    exe, idx, cols, words = job
    result = []
    for j, (rank, targets, orbits) in enumerate(sectors(cols, words)):
        A = gram(words, targets, orbits)
        for sign in ([0] if rank == 3 else [1, -1]):
            data = ''.join(' '.join(map(str, row))+'\n' for row in coefficients(A, sign))
            child = subprocess.run([exe], input=data, text=True, capture_output=True)
            if child.returncode:
                raise RuntimeError((idx, cols, j, sign, child.stderr))
            stats = list(map(int, child.stdout.split()))
            assert len(stats) == 3 and stats[0] > 0 and stats[1] > 0
            result.append((idx, ''.join(map(str, cols)), j, rank, sign,
                           len(targets), len(orbits), *stats))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=1)
    parser.add_argument('--integer', action='store_true',
                        help='Use integer division throughout and reverse the basis.')
    parser.add_argument('--only', type=int, choices=range(28))
    args = parser.parse_args()
    types = list(representatives())
    assert len(types) == 28
    with tempfile.TemporaryDirectory() as work:
        exe = str(Path(work) / 'cone')
        subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                        *(['-DINTEGER_DIVISION'] if args.integer else []),
                        str(HERE / 'cone.cpp'), '-o', exe], check=True)
        jobs = [(exe, i, *t) for i, t in enumerate(types) if args.only in (None, i)]
        with concurrent.futures.ProcessPoolExecutor(args.jobs) as pool:
            rows = []
            print('type columns sector rank sign outputs orbit_dim leaves positive_pairs depth')
            for batch in pool.map(verify_type, jobs):
                for row in batch:
                    print(*row, flush=True)
                rows.extend(batch)
    if args.only is None:
        assert len(set(r[:3] for r in rows)) == 195 and len(rows) == 205
        assert [i for i, (_, w) in enumerate(types) if labeler(w)[0] == 2] == [24, 25]
        assert max(r[6] for r in rows) == 103
    print('types', len(jobs), 'sectors', len(set(r[:3] for r in rows)),
          'cones', len(rows), 'leaves', sum(r[7] for r in rows),
          'positive_pairs', sum(r[8] for r in rows), 'depth', max(r[9] for r in rows))
    print('PASS at t = 542/769', '(subset)' if args.only is not None else '(all types)')


if __name__ == '__main__':
    main()
