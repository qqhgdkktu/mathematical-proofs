"""Recheck local square classes and reject six altered inputs in memory."""

from contextlib import redirect_stdout
from io import StringIO


import selmer012 as m

nf, P = m.nf, m.P
with redirect_stdout(StringIO()):
    D = m.global_basis()
V = [*D, *m.lists[0], *m.lists[1]]
reals = tuple(m.real_codes())
signs33, signs105 = nf.nfeltsign(m.sqrt33), nf.nfeltsign(m.sqrt105)
keys = [(f(m.sqrt33), f(m.sqrt105)) for f in reals]
assert len(set(keys)) == 4
order = [keys.index((int(x < 0), int(y < 0))) for x, y in zip(signs33, signs105)]
for z in V:
    assert [int(r < 0) for r in nf.nfeltsign(z)] == [reals[j](z) for j in order]
print("Exact signs against PARI nfeltsign:", len(V) * 4, "OK")
num = 0
for p, pr in m.places:
    code, pi = m.finite_code(p, pr)
    reps = {}
    for z in V:
        c = code(z)
        assert bool(nf.nfislocalpower(pr, z, 2)) == (c == 0)
        if c in reps:
            assert nf.nfislocalpower(pr, z * reps[c], 2)
        else:
            assert not any(nf.nfislocalpower(pr, z * v, 2) for v in reps.values())
            reps[c] = z
        num += 1
    for a, r in reps.items():
        for b, s in reps.items():
            assert code(r * s) == a ^ b
    matrices = m.finite_images(p, pr, code, pi)
    if p <= 23:
        from itertools import product

        if p == 2:
            reps.update(
                {
                    code(P(i).Mod(m.poly)): P(i).Mod(m.poly)
                    for i in [1, 2, 3, 5, 7, 6, 10, 14]
                }
            )
        else:
            for coeff in product(range(4), repeat=4):
                x = nf.nfbasistoalg(P.Col(coeff))
                if x and code(x) == 2:
                    reps.update({0: P(1).Mod(m.poly), 1: pi, 2: x, 3: x * pi})
                    break
        assert len(reps) == 1 << (3 if p == 2 else 2)
        for k, r in reps.items():
            assert code(r) == k
        for i, col in enumerate(matrices):
            for z in col.values():
                for d in m.lists[1 - i]:
                    assert nf.nfhilbert(reps[z], d, pr) == 1
print(
    "Finite local square tests against nfislocalpower and coset representatives:",
    num,
    "OK",
)
print("Small-place Hilbert test against opposite candidates: OK")
for i in [0, 1]:
    trials = [m.lists[i][1], m.lists[i][0] * 41, -m.lists[i][0]]
    for j, u in enumerate(trials):
        save = m.lists[i][0]
        m.lists[i][0] = u
        try:
            with redirect_stdout(StringIO()):
                m.verify()
        except AssertionError:
            print("Rejected altered list", i, j)
        else:
            raise AssertionError(("Invalid list accepted", i, j))
        finally:
            m.lists[i][0] = save
