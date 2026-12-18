"""Independent interpolation directly from rotated supports and tensor checks."""

import mpmath as mp
import numpy as np
from itertools import product
from pathlib import Path

mp.mp.dps = 80
m = mp.mpf
beta = 4 * mp.pi / 5
c = 2 * mp.cos(2 * mp.pi / 5)


def sample(x, r):
    y = mp.sqrt(r * (1 - x * x))
    val = 0
    den = 1
    for angle, k in [(beta, 1), (-beta, 1), (0, -c)]:
        p = mp.cos(angle) * x + mp.sin(angle) * y
        q = -mp.sin(angle) * x + mp.cos(angle) * y
        D = 1 + m(".625") * p
        den *= D
        val += k * (m(".0732") - m(".1845") * p + m(".771") * q * q / D)
    return den * val


text = Path(__file__).with_name("proof.md").read_text()
xs = [m(i) / 2 for i in range(-2, 3)]
ys = []
for x in xs:
    a, b, d = [sample(x, m(i) / 2) for i in range(3)]
    ys.append((a, 2 * b - (a + d) / 2, d))
for j, shift in enumerate(["0.560", "0.860", "0.893"]):
    t = m(shift)
    L = mp.lu_solve(
        mp.matrix([[(x + t) ** i for i in range(5)] for x in xs]),
        mp.matrix([row[j] for row in ys]),
    )
    row = "&".join([str(j), shift] + [str(int(mp.floor(10**6 * u))) for u in L])
    assert row in text
print("Direct trigonometric interpolation at 80 digits matched all 15 table entries")

# Direct moment maps for a rotated pair of frames, including negative determinant.
rng = np.random.default_rng(281)
U = np.linalg.qr(rng.normal(size=(3, 3)))[0]
V = -np.linalg.qr(rng.normal(size=(3, 3)))[0]
a = np.arange(5) * 2 * np.pi / 5
Z = np.c_[np.cos(2 * a), np.sin(2 * a)]
circle = np.c_[np.cos(a), np.sin(a)]
count = 0
for i, j in ((0, 1), (1, 2), (2, 0)):
    X = circle @ U[:, [i, j]].T
    for signs in product([-1, 1], repeat=2):
        Y = (circle * signs) @ V[:, [i, j]].T
        goal = -0.555 * U[:, [i, j]] @ np.diag(signs) @ V[:, [i, j]].T
        assert np.max(abs(-1.11 * X.T @ Y / 5 - goal)) < 1e-12
        assert np.max(abs(Z.T @ Y)) < 1e-12
        count += 1
print(count, "signed rank-two tensor maps and cancellation checks passed")
