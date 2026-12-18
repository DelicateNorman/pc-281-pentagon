"""Exact certificate for the whole unit disk; see proof.md."""

import sympy as S
from sympy import Rational as Q

x, w, r = S.symbols("x w r")
g = S.sqrt(5)
c = (g - 1) / 2
d = -(1 + g) / 4
e = 1 - d * d
a = Q(732, 10000)
l = Q(1845, 10000)
A = Q(771, 1000)
t = Q(5, 8)
b = Q(111, 100)
U = 1 + t * d * x
D = U**2 - t * t * e * w
F = (1 + t * x) * (
    ((2 - c) * a + g * l * x) * D
    + A * (2 * U * (d * d * w + e * x * x) + 4 * t * d * e * x * w)
) - c * A * w * D
H = S.expand((1 - a - (b - l) * x) * (1 + t * x) - A * (1 - x * x))
G = S.expand(F.subs(w, (1 - x * x) * r))

# Check directly against both rotated supports before reducing to a quartic.
y, s = S.symbols("y s")


def h(X, Y):
    return a - l * X + A * Y**2 / (1 + t * X)


xp, xm = d * x + s * y, d * x - s * y
yp, ym = d * y - s * x, d * y + s * x
actual = (
    (h(xp, yp) + h(xm, ym) - c * h(x, y)) * (1 + t * x) * (1 + t * xp) * (1 + t * xm)
)
residual = S.cancel(S.together(actual)) - F.subs(w, y * y)
assert S.expand(S.expand(residual).subs(s**2, e)) == 0
assert S.discriminant(H, x) == -Q(9271, 80000000) and H.coeff(x, 2) > 0
P = [G.subs(r, 0), G.subs(r, 0) + S.diff(G, r).subs(r, 0) / 2, G.subs(r, 1)]
assert S.expand(G - ((1 - r) ** 2 * P[0] + 2 * r * (1 - r) * P[1] + r * r * P[2])) == 0
print("Denominators cleared, support and Bernstein identities verified")
print("Probability quadratic discriminant:", S.discriminant(H, x))


def bounds(v):
    v = S.expand(v)
    B = v.coeff(g)
    C = S.expand(v - B * g)
    assert B.is_Rational and C.is_Rational
    return sorted([C + B * j for j in (Q(22360679774, 10**10), Q(22360679775, 10**10))])


assert Q(22360679774, 10**10) ** 2 < 5 < Q(22360679775, 10**10) ** 2
for j, (p, shift) in enumerate(zip(P, [Q(56, 100), Q(86, 100), Q(893, 1000)])):
    q = S.expand(p.subs(x, x - shift))
    vals = [bounds(q.coeff(x, i)) for i in range(5)]
    bins = [int(S.floor(10**6 * v[0])) for v in vals]
    assert all(10**6 * v[1] < u + 1 for u, v in zip(bins, vals))
    print(j, bins)
    a0, a1, a2, a3, a4 = bins
    assert a0 > 0 and (abs(a1) + 1) ** 2 < 4 * a0 * 100000
    if j == 0:
        assert a4 < 0 and a3 > 0
        for v in [shift - 1, shift + 1]:
            assert a2 - 100000 + a3 * v + a4 * v * v - abs(v) > 0
    else:
        assert a4 > 0 and (abs(a3) + 1) ** 2 < 4 * a4 * (a2 - 100000)
print("All three quartic certificates passed")
