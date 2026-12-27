"""Alternative construction of the combinatorial reductions and all Gram entries."""
import itertools as it
import subprocess
import tempfile
import os
from collections import defaultdict, Counter
from pathlib import Path
import verify as v

if not __debug__:
    raise RuntimeError("Run without -O")


def move(i, p):
    return sum(((i >> source) & 1) << dest for dest, source in enumerate(p))


def support_audit(reps):
    # Generate the full orbits, without adopting a column orientation.
    perms = list(it.permutations(range(5)))
    covered = set()
    for cols, words in reps:
        orbit = {tuple(sorted(move(w, p) ^ x for w in words))
                 for x in range(32) for p in perms}
        assert covered.isdisjoint(orbit)
        covered.update(orbit)
        assert all(w == sum((1 << j) for j in range(5) if cols[j] & (1 << i))
                   for i, w in enumerate(words))
    active = {s for s in it.combinations(range(32), 4)
              if (s[0] ^ s[1]) | (s[0] ^ s[2]) | (s[0] ^ s[3]) == 31}
    assert covered == active
    print(len(covered), 'fully active unordered supports, disjoint orbits', len(reps))


def lattice_audit(words, cols, sectors):
    rank, label = v.labeler(words)
    assert (rank == 2) == (sum(words[:3]) == 62 and
                           all(c.bit_count() == 2 for c in cols) and len(set(cols)) == 2)
    # Check every label comparison used. Brute-force combinations suffice:
    # inverse minors of binary 3x3 matrices have entries bounded by one,
    # and coordinate differences between these charges are at most two.
    rows = [v.BITS[w] for w in words[:3]]
    lattice = {tuple(sum(q*x for q, x in zip(z, column)) for column in zip(*rows))
               for z in it.product(range(-6, 7), repeat=3)}
    labels = {tuple(a-b for a, b in zip(x, y)) for x in v.BITS for y in v.BITS}
    for x in labels:
        for y in v.BITS:
            diff = tuple(a-b for a, b in zip(x, y))
            assert (label(x) == label(y)) == (diff in lattice)
    permutations = [[move(i, p) for i in range(32)]
                    for p in it.permutations(range(5)) if all(move(w, p) == w for w in words)]
    targets_seen = set()
    for _, targets, orbits in sectors:
        anchor = v.BITS[targets[0]]
        def included(x):
            return tuple(a-b for a, b in zip(x, anchor)) in lattice
        assert set(targets) == {i for i in range(32) if included(v.BITS[i])}
        targets_seen.update(p[i] for p in permutations for i in targets)
        fixes = [p for p in permutations if all(p[i] == i for i in targets)]
        pairs = {(i, j) for i, x in enumerate(v.BITS) for j, y in enumerate(v.BITS)
                 if (i or j) and included(tuple(a-b for a, b in zip(x, y)))}
        for orbit in orbits:
            i, j = orbit[0]
            assert set(orbit) == {(p[i], p[j]) for p in fixes}
            assert len(orbit) == len(set(orbit)) and pairs.issuperset(orbit)
            pairs.difference_update(orbit)
        assert not pairs
    assert targets_seen == set(range(32))


def basis_images():
    # Tensor up T(E_ij) explicitly, low output bit last.
    images = {(0, 0): {(0, 0): 1}}
    site = {(0, 0): {(0, 0): 1311, (1, 1): 227},
            (1, 1): {(1, 1): 1311, (0, 0): 227},
            (0, 1): {(0, 1): 1084}, (1, 0): {(1, 0): 1084}}
    for _ in range(5):
        images = {(2*i+k, 2*j+l): {(2*r+a, 2*s+b): p*q
                                  for (r, s), p in big.items() for (a, b), q in small.items()}
                  for (i, j), big in images.items() for (k, l), small in site.items()}
    return images


def check_entries(images, words, targets, orbits, gram, rank):
    # Work in the input picture. Calculate the 4x4 compression of
    # Phi(O^*R + RO^*) - 2 Phi(O)^* Phi(R) by sparse unit products.
    word = {w: i for i, w in enumerate(words)}
    compressed = {ij: [(word[x], word[y], z * 1538**5)
                       for (x, y), z in img.items() if x in word and y in word]
                  for ij, img in images.items()}
    positions = [(i, j, p) for p, orbit in enumerate(orbits) for i, j in orbit]
    terms = defaultdict(list)
    for i, j, p in positions:
        for (x, y), z in images[i, j].items():
            if y in word:
                assert x in targets
                terms[x].append((word[y], p, z))
    rec = Counter()
    for i, j, p in positions:
        for k, l, r in positions:
            if i == k:
                for a, b, z in compressed[j, l]:
                    rec[a, b, p, r] += z
            if j == l:
                for a, b, z in compressed[k, i]:
                    rec[a, b, p, r] += z
    for layer in terms.values():
        for a, p, z in layer:
            for b, r, w in layer:
                rec[a, b, p, r] -= 2*z*w
    n = len(orbits)
    for (a, b), block in gram.items():
        for p in range(n):
            for r in range(n):
                assert block[p][r] == rec[a, b, p, r]
    # Check every rounded coefficient by a real basis transformation.
    # A power of i records the phase of a variable or a matrix basis element.
    for sign in ([0] if rank == 3 else [1, -1]):
        data = v.coefficients(gram, sign)
        d, m = next(data)
        phase = [0, 0, 0, 2 if sign == -1 else 0, 1]
        for x, y in it.combinations_with_replacement(range(d), 2):
            vals = iter(next(data))
            for p in range(m):
                for r in range(p, m):
                    z = 0
                    for a, b in ((x, y), (y, x)):
                        power = (phase[b]-phase[a]+r//n-p//n) % 4
                        z += (1, 0, -1, 0)[power]*rec[min(a, 3), min(b, 3), p % n, r % n]
                    assert next(vals) == (z << 47) // 1538**10
            assert next(vals, None) is None
        assert next(data, None) is None


def controls():
    # The second form has positive vertices and a negative midpoint.
    with tempfile.TemporaryDirectory() as work:
        exe = str(Path(work) / 'test')
        subprocess.run([os.environ.get('CXX', 'c++'), '-O2', '-std=c++17',
                        str(v.HERE / 'cone.cpp'), '-o', exe], check=True)
        for cross, ok in [(1, True), (-2, False), (-1, False)]:
            data = '4 1\n'+' '.join(str((cross if (i, j) == (0, 1) else 1) << 40)
                                    for i, j in it.combinations_with_replacement(range(4), 2))
            p = subprocess.run([exe], text=True, input=data, capture_output=True)
            assert p.returncode == (0 if ok else 1)
        # A two by two matrix with positive diagonal but a negative eigenvalue.
        for off, ok in [(2, True), (5, False)]:
            data = '4 2\n'+('4000 %d 4000\n' % (off*1000))*10
            p = subprocess.run([exe], text=True, input=data, capture_output=True)
            assert p.returncode == (0 if ok else 1)
        # Genuine channel control below q_W. The three words 20,24,0
        # are a W state up to XOR 16. The output sector contains 4,8,28.
        old = v.D, v.T, v.K, v.H
        try:
            v.D, v.T, v.K, v.H = 34, 24, 29, 5
            cols, words = list(v.representatives())[7]
            assert words == (3, 20, 24, 0)
            _, targets, orbits = list(v.sectors(cols, words))[2]
            assert {4, 8, 28} <= set(targets)
            A = v.gram(words, targets, orbits)
            # Replace vertex zero by the sum of those three input words.
            m = len(orbits)
            for i in range(m):
                for j in range(m):
                    A[0, 0][i][j] = sum(A[a, b][i][j] for a in range(1, 4)
                                        for b in range(1, 4))
            data = ''.join(' '.join(map(str, row))+'\n' for row in v.coefficients(A, 0))
            p = subprocess.run([exe], text=True, input=data, capture_output=True)
            assert p.returncode == 1
        finally:
            v.D, v.T, v.K, v.H = old
    print('positive, negative, singular and W-state controls passed')


if __name__ == '__main__':
    reps = list(v.representatives())
    support_audit(reps)
    images = basis_images()
    count = entries = 0
    for cols, words in reps:
        sectors = list(v.sectors(cols, words))
        lattice_audit(words, cols, sectors)
        for rank, targets, orbits in sectors:
            A = v.gram(words, targets, orbits)
            check_entries(images, words, targets, orbits, A, rank)
            count += 1
            entries += 16*len(orbits)**2
    print(count, 'sectors,', entries, 'ordered Gram entries verified')
    controls()
