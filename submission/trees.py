"""Independent numerical test of the causal construction on actual instruments."""

import numpy as np
from itertools import combinations

rng = np.random.default_rng(28137)
I = np.eye(2)
pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)
rho = 0.37 * np.outer(singlet, singlet) + 0.63 * np.eye(4) / 4
a = np.arange(5) * 2 * np.pi / 5
directions = np.stack((np.cos(a), np.sin(a)), axis=1)
normal = np.stack((np.cos(2 * a), np.sin(2 * a)), axis=1)
N = np.array(
    [
        directions @ I3
        for I3 in (np.eye(3)[[0, 1]], np.eye(3)[[1, 2]], np.eye(3)[[2, 0]])
    ]
)
M = np.array(
    [
        np.column_stack((-np.sin(a), np.cos(a))) @ I3
        for I3 in (np.eye(3)[[0, 1]], np.eye(3)[[1, 2]], np.eye(3)[[2, 0]])
    ]
)


def close(a, b, tol=5e-10):
    err = np.max(abs(a - b))
    assert err < tol, err


def bounds(u):
    x = N @ u
    return 0.0732 - 0.1845 * x + 0.771 * (M @ u) ** 2 / (1 + 0.625 * x)


def density(u, T):
    f = 1 - 1.11 * (N @ u) - T @ normal.T
    assert f.min() > 0
    close(f.mean(), 1)
    close(np.einsum("ij,ijh->h", f, N) / 15, -0.37 * u)
    return f


def vertices(h):
    # enumerate all intersections instead of assuming the normal fan
    V = {}
    for a, b in combinations(range(5), 2):
        X = np.linalg.solve(normal[[a, b]], h[[a, b]])
        if np.max(normal @ X - h) < 1e-10:
            V[a, b] = X
    assert set(V) == {(0, 2), (1, 3), (2, 4), (0, 3), (1, 4)}
    return np.array(list(V.values()))


def split(T, p, children):
    H = np.array([bounds(u) for u in children])
    B = np.zeros((len(p), 3, 2))
    for j in range(3):
        avg = p @ H[:, j]
        V = vertices(avg)
        assert np.max(normal @ T[j] - avg) < 1e-9
        for ids in combinations(range(5), 3):
            weights = np.linalg.solve(
                np.c_[V[list(ids)], np.ones(3)].T, np.r_[T[j], 1.0]
            )
            if min(weights) > -1e-10:
                for i in range(len(p)):
                    B[i, j] = weights @ vertices(H[i, j])[list(ids)]
                break
        else:
            raise ValueError("no barycentric coordinates")
    close(np.einsum("i,ijk->jk", p, B), T)
    assert (B @ normal.T - H).max() < 1e-9
    return B


def vector(E):
    mass = np.trace(E).real / 2
    return mass, np.einsum("ijk,kj->i", pauli, E).real / (2 * mass)


def instrument(n):
    if n == 1:
        return [[np.diag([1, 0])], [np.diag([0, 1])], [0 * I]]
    z = rng.normal(size=(4 * n, 2)) + 1j * rng.normal(size=(4 * n, 2))
    U, _ = np.linalg.qr(z)
    return U.reshape(n, 2, 2, 2)


def adj(branch, E):
    return sum(A.conj().T @ E @ A for A in branch)


def tree(outputs, alice, E=I, pull=lambda q: q, T=np.zeros((3, 2)), depth=0):
    m, u = vector(E)
    f = density(u, T) if alice else 1 + N @ u
    outputs.append((E, m * f.ravel()))
    if depth == 3:
        return
    for n in (2, 3) if depth < 2 else (1, 2):
        br = instrument(n)
        eff = np.array([pull(adj(b, I)) for b in br])
        close(sum(eff), E)
        active = [i for i, e in enumerate(eff) if np.trace(e).real > 0]
        p, U = map(np.array, zip(*(vector(eff[i]) for i in active)))
        p /= m
        close(p.sum(), 1)
        close(p @ U, u)
        B = split(T, p, U) if alice else [None] * len(p)
        rows = []
        for i, idx in enumerate(active):
            rows.append(p[i] * (density(U[i], B[i]) if alice else 1 + N @ U[i]))
            tree(
                outputs,
                alice,
                eff[idx],
                lambda q: pull(adj(br[idx], q)),
                B[i],
                depth + 1,
            )
        close(sum(rows), f)


left = []
right = []
tree(left, True)
tree(right, False)
E, P = map(np.array, zip(*left))
G, R = map(np.array, zip(*right))
direct = np.einsum("aij,bkl,jlik->ab", E, G, rho.reshape(2, 2, 2, 2), optimize=True)
table = P @ R.T / 15
close(direct, table)
assert np.max(abs(P @ np.roll(R, 1, axis=1).T / 15 - direct)) > 0.01
print(len(left) * len(right), "pairs of prefixes matched; shifted Bob labels rejected")
# Include pure children, null outcomes, and long paths of many different decompositions.
for trial in range(5):
    T = np.zeros((3, 2))
    u = np.zeros(3)
    for depth in range(100):
        v = rng.normal(size=3)
        v /= np.linalg.norm(v)
        d = np.sqrt((v @ u) ** 2 + 1 - u @ u)
        lo, hi = -v @ u - d, -v @ u + d
        p = np.array([hi / (hi - lo), -lo / (hi - lo)])
        step = np.array([lo, hi]) * rng.uniform(0.02, 0.08)
        U = u + np.outer(step, v)
        B = split(T, p, U)
        close(p @ U, u)
        close(sum(w * density(z, T1) for w, z, T1 in zip(p, U, B)), density(u, T))
        i = rng.choice(2, p=p)
        T, u = B[i], U[i]
print("5 paths of 100 refinements each passed")
x = 0.9
h = 0.0732 - 0.1845 * x + 0.771 * (1 - x * x) / (1 + 0.625 * x)
assert 1 - 1.11 * x - h > 0 > 1 - 1.111 * x - h
print("Increasing the slope to 1.111 fails the density check at x=0.9")
