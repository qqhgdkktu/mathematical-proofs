"""Positive controls with an assigned 3+3 split; pair conditions are not assumed."""
from triples import *
from random import Random

def make_cases():
    rng = Random(103742)
    for p in (2, 3, 5, 7, 11, 13, 19, 23, 29, 59, 113):
        for depth in (-17, -3, -1, 0, 1, 3, 17):
            for D in (2, -3, 5, -7, 11, -13, p):
                unit = Fraction(rng.choice([-1, 1])*127, 131)
                z = unit * Fraction(p)**depth
                # Both local classes may have odd valuation.
                common = rng.choice([1, -1, p, -p, 3*p, -3*p])
                vals = []
                for group in range(2):
                    for j in range(3):
                        x = Fraction(rng.randint(2, 101), rng.randint(1, 13)) * Fraction(p)**(j*depth)
                        t = (common*(D if group else 1)*x*x-1)/z
                        vals.append((t, group))
                vals.sort()
                if len({v for v, _ in vals}) != 6 or not all(v for v, _ in vals):
                    continue
                t, bits = zip(*vals)
                mask = sum((b ^ bits[0]) << i for i, b in enumerate(bits))
                yield t, z, mask, D, p

if __name__ == '__main__':
    tests = visits = 0
    for t, z, mask, D, p in make_cases():
        c = [x.numerator for x in t]
        d = [x.denominator for x in t]
        det = {(j, k): c[j]*d[k] - c[k]*d[j] for j, k in PAIRS}
        assert D > 0 or mask == 56
        values = [abs(n) for n in (*c, *d, *det.values())]
        qs = coprime_basis(values)
        target = next(q for q in qs if q % abs(D) == 0)
        assert mask in possible_splits(c, d, det, target), (t, z, mask, D, p)
        tests += 1
        for ell in sorted({p, abs(D), 2, 3, 7, 113}):
            k = square_class(D, ell)
            if k:
                assert (mask, k) in local_classes(c, d, det, ell), (t, z, mask, D, p, ell)
                visits += 1
    print('positive 3+3 controls', tests, 'nontrivial local tests', visits)
