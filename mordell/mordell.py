"""Arithmetic checks for Appendix B. All bounds use integers or fractions."""
from fractions import Fraction as F
from math import comb, isqrt, gcd
if not __debug__:
    raise RuntimeError('Enable assertions')
for d, modulus in [(-1, 16), (3, 9), (-3, 9)]:
    squares = {i * i % modulus for i in range(modulus)}
    for r in range(modulus):
        for t in range(modulus):
            if gcd(r, t, modulus) == 1:
                assert (d * r ** 4 + 36 * r * r * t * t - 828 // d * t ** 4) % modulus not in squares

def add(P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if u == x and v == -y:
        return None
    b = F(y - v, x - u) if x != u else F(3 * x * x + 180, 2 * y)
    t = b * b - x - u
    return (t, b * (x - t) - y)

def mul(P, k):
    return None if k == 0 else add(P, mul(P, k - 1)) if k > 0 else mul((P[0], -P[1]), -k)
P = (-3, 27)
Q = (10, 64)
T = (-6, 0)

def pts(k):
    return {add(add(mul(P, i), mul(Q, j)), t) for i in range(-k, k + 1) for j in range(-k, k + 1) for t in (None, T)}
small = pts(3)
a = []
for D in range(1, 82):
    for U in range(-6700, 6701):
        if gcd(U, D) != 1:
            continue
        y2 = U ** 3 + 180 * U * D ** 4 + 1296 * D ** 6
        if y2 >= 0 and isqrt(y2) ** 2 == y2:
            a.append((F(U, D ** 2), F(isqrt(y2), D ** 3)))
assert len(a) == 22 and (not set(a) - small)
points = {(x, y) for x, y in pts(19) - {None} if x.denominator == 1 and y >= 0}
for x in range(-6, 1):
    m = x ** 3 + 180 * x + 1296
    if isqrt(m) ** 2 == m:
        points.add((x, isqrt(m)))
assert sorted((x for x, y in points)) == [-6, -3, 0, 10, 12, 42, 69, 90, 444, 4602]
solutions = sorted(((int(x // 6), int(y // 36)) for x, y in points if x % 6 == 0 and y % 36 == 0))
assert solutions == [(-1, 0), (0, 1), (2, 2), (7, 8), (15, 24), (74, 260), (767, 8672)]
assert all((6 * y * y == (x + 1) * (x * x - x + 6) for x, y in solutions))
for R, expected in zip([P, Q, add(P, (10, -64))], [10380, 8277, 6523]):
    for i in range(6):
        R = add(R, R)
    k = max(abs(R[0].numerator), R[0].denominator).bit_length() - 1
    assert k == expected


# Outward square roots, Machin bounds for pi and monotone AGM bounds.
def rt(x):
    n = 10 ** 70
    m = isqrt(int(x * n * n))
    return (F(m, n), F(m + 1, n))

def atan(n):
    a = sum((F((-1) ** i, n ** (2 * i + 1) * (2 * i + 1)) for i in range(66)))
    return (a, a + F(1, n ** 133 * 133))
p, q = atan(5)
r, s = atan(239)
pi = (16 * p - 4 * s, 16 * q - 4 * r)

def agm(x, high):
    a, b = (F(1), x)
    for _ in range(10):
        a, b = ((a + b) / 2, rt(a * b)[high])
    return a if high else b
l, h = rt(F(288))
lo = rt(l)[0]
hi = rt(h)[1]
wl = pi[0] / hi / agm(rt((1 - 9 / h) / 2)[1], 1)
wh = pi[1] / lo / agm(rt((1 - 9 / l) / 2)[0], 0)
C = 10 ** 38
il = pi[0] / hi / agm(rt((1 + 9 / l) / 2)[1], 1)
ih = pi[1] / lo / agm(rt((1 + 9 / h) / 2)[0], 0)
assert F('1.06') < wl < wh < F('1.07')
assert F('.383') < il / (2 * wh) < ih / (2 * wl) < F('.385')
assert 25 * F('.879') + 16 * F('.701') + 512 * pi[1] / F('.383') * (F(1, 50) + F('.005') ** 2 + F('.028') ** 2) < 125
assert 10 ** 22 // 4 > 3 * 10 ** 20 * F(5, 4) ** 8 + 6
N = [-422772282268521266574808148548925479, -2779721101719065876193257545220982338]

# Enclose C times each logarithm using the binomial series through degree 19.
for n, R in zip(N, [mul(P, 5), mul(Q, 4)]):
    x = R[0]
    A = 180 / x ** 2
    B = 1296 / x ** 3
    assert A + B < F(1, 1000) and R[1] > 0
    u = sum((F((-1) ** j * comb(2 * j, j), 4 ** j) * sum((comb(j, k) * A ** (j - k) * B ** k / (4 * j + 2 * k + 1) for k in range(j + 1))) for j in range(20)))
    v = -C * (u + F(1, 10 ** 60)) / (wl * rt(x)[0])
    w = -C * u / (wh * rt(x)[1])
    assert max(abs(v), abs(w)) < C * F(5 if n == N[0] else 28, 1000)
    assert n - F(1, 2) < v < w < n + F(1, 2)

# Gram determinants of the row prefixes are D, E and C squared.
M = [(1185607819983, 1625005564183, -1545482446711), (-4413164670445, 2746360141681, -1753779862023), (-1153024566405, -5207748641868, -4991052739621)]

def dot(u, v):
    return sum((x * y for x, y in zip(u, v)))
u, v, w = M
r = [u[i - 2] * v[i - 1] - u[i - 1] * v[i - 2] for i in range(3)]
assert abs(dot(r, w)) == C and all(((x * N[0] + y * N[1] - z) % C == 0 for x, y, z in M))
D = dot(u, u)
E = dot(r, r)
assert min(D, F(E, D), F(C * C, E)) > 6 * 10 ** 24 > 9 * (5 * 10 ** 11) ** 2
print('Appendix B: 22 representatives up to sign, 10 abscissas, 7 solutions.')
print(solutions)
