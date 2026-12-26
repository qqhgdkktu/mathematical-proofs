"""Cross-check a direction by a norm identity, independently of divisor addition.

The Padé construction is adapted from M. Aharodni, unbounded/genus2/jet.py.
A polynomial is a low-degree-first list. Arithmetic is over F_p except at the
final step, where the norm is computed modulo p^2.
"""


def trim(a):
    while len(a) > 1 and not a[-1]:
        a.pop()
    return a


def subtract(a, b, p):
    s = a + [0] * max(0, len(b) - len(a))
    for j, c in enumerate(b):
        s[j] = (s[j] - c) % p
    return trim(s)


def multiply(a, b, p):
    s = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                s[i + j] += x * y
    return trim([z % p for z in s])


def divide(a, b, p):
    a = a[:]
    quotient = [0] * max(1, len(a) - len(b) + 1)
    inverse = pow(b[-1], -1, p)
    while len(a) >= len(b) and a != [0]:
        k = len(a) - len(b)
        w = quotient[k] = a[-1] * inverse % p
        for i, x in enumerate(b):
            a[k + i] = (a[k + i] - w * x) % p
        trim(a)
    return trim(quotient), a


def inverse_root(f, p, n):
    g = [1]
    d = 1
    while d < n:
        d = min(n, 2 * d)
        a = multiply(f, multiply(g, g, p)[:d], p)[:d]
        g = multiply(g, subtract([3], a, p), p)[:d]
        g = [x * pow(2, -1, p) % p for x in g]
    g += [0] * (n - len(g))
    assert trim(multiply(f, multiply(g, g, p), p)[:n]) == [1]
    return g


def norm_direction(f, p, n):
    """Return both coefficients and the polynomial norm witness."""
    assert n >= 5 and f[0] == 1
    g = inverse_root(f, p, n)
    y = multiply(f, g, p)[:n]
    a, b, u, v = [0] * n + [1], trim(y), [0], [1]
    while len(b) - 1 > n // 2:
        q, r = divide(a, b, p)
        a, b, u, v = b, r, v, subtract(u, multiply(q, v, p), p)
    A = multiply(b, [-pow(v[0], -1, p)], p)
    B = multiply(v, [pow(v[0], -1, p)], p)
    assert 2 * (len(A) - 1) <= n and 2 * (len(B) - 1) + 5 <= n
    assert A[0] == p - 1 and B[0] == 1
    m = p * p
    norm = subtract(multiply(A, A, m), multiply(f, multiply(B, B, m), m), m)
    assert len(norm) == n + 1 and norm[n] % p
    assert all(t % p == 0 for t in norm[:n])
    c = pow(norm[n], -1, p)

    def coeff(k):
        return c * sum((norm[z] // p) * g[k - z] for z in range(k + 1)) % p

    return (coeff(n - 1), coeff(n - 2)), A, B
