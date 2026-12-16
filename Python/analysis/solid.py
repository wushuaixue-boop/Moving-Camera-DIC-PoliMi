"""3D small-strain Q1 elastic solid. Units N, mm, MPa. Run python solid.py.
x along span, d rearward, w down. Unilateral contact at rigid roller lines.
Exact element integrals via tensor products. Fixed horizontal coordinates
only remove rigid translations and yaw. CSV and surface data are incremental
(loaded including self-weight minus self-weight alone).
"""

import os

for key in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[key] = "1"
import json
import time
from pathlib import Path

import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import splu

root = Path(__file__).resolve().parent
out = root / "recomputed"
out.mkdir(exist_ok=True)
W, H = 250.0, 19.6
P = 9.52
G = 25 * 1e-9 * 9.81  # N/mm^3


def axes(t):
    h = np.diff(t)
    r = np.arange(len(h))
    n = np.stack((r, r + 1), axis=1)

    def mat(val):
        return sp.coo_matrix(
            (
                val.ravel(),
                (np.repeat(n, 2, axis=1).ravel(), np.tile(n, (1, 2)).ravel()),
            ),
            shape=(len(t),) * 2,
        ).tocsr()

    # integrals of N_i*N_j, dN_i*dN_j, dN_i*N_j, N_i*dN_j
    M = mat(h[:, None] * np.array([2, 1, 1, 2]) / 6)
    K = mat(np.array([1, -1, -1, 1]) / h[:, None])
    D = mat(np.tile([-0.5, -0.5, 0.5, 0.5], (len(r), 1)))
    return M, K, D, D.T


def elastic(grid, E, nu):
    m = [axes(t) for t in grid]

    def grad(i, j):
        a, b, c = [
            r[(1 if i == j else 2) if k == i else (3 if k == j else 0)]
            for k, r in enumerate(m)
        ]
        v = sp.kron(sp.kron(a, b, format="csr"), c, format="csr")
        v.eliminate_zeros()
        return v

    lam = E * nu / (1 + nu) / (1 - 2 * nu)
    mu = E / (2 * (1 + nu))
    lap = mu * sum(grad(i, i) for i in range(3))
    blocks = [[None] * 3 for _ in range(3)]
    for i in range(3):
        blocks[i][i] = lap + (lam + mu) * grad(i, i)
        for j in range(i + 1, 3):
            Dij = grad(i, j)
            blocks[i][j] = lam * Dij + mu * Dij.T
            blocks[j][i] = blocks[i][j].T
    return sp.bmat(blocks, format="csr"), [
        np.asarray(r[0].sum(axis=1)).ravel() for r in m
    ]


def dissection(v):
    # Split the rectangular mesh on its longest side before factoring
    if v.size <= 38:
        return v.ravel()
    k = np.argmax(v.shape)
    a = np.moveaxis(v, k, 0)
    i = len(a) // 2
    return np.concatenate([dissection(z) for z in [a[:i], a[i + 1 :], a[i : i + 1]]])


def disk(x, d, x0, d0, r, inner):
    # Consistent top-surface loads, area quadrature points interpolated
    # to the surrounding four nodes. Total force is normalized exactly.
    p = (np.arange(240) + 0.5) / 240
    phi = 2 * np.pi * p[None, :]
    radius = np.sqrt(inner**2 + (r**2 - inner**2) * p[:, None])
    X = x0 + radius * np.cos(phi)
    D = d0 + radius * np.sin(phi)
    assert (X >= 0).all() and (D >= 0).all() and (D <= 250).all()
    i, j = np.searchsorted(x, X) - 1, np.searchsorted(d, D) - 1
    dx = (X - x[i]) / (x[i + 1] - x[i])
    dd = (D - d[j]) / (d[j + 1] - d[j])
    f = np.zeros((len(x), len(d)))
    for a, F in enumerate([1 - dx, dx]):
        for b, L in enumerate([1 - dd, dd]):
            np.add.at(f, (i + a, j + b), F * L)
    return P * f / f.sum()


def contact(S, F):
    # solve min 0.5*w^T S w -F^T w subject to w<=0
    # Reaction on plate is upward. Lifted nodes carry zero reaction.
    w = np.zeros(len(F))
    fixed = np.ones(len(F), dtype=bool)
    for it in range(250):
        trial = np.zeros_like(w)
        free = ~fixed
        if free.any():
            trial[free] = np.linalg.solve(S[np.ix_(free, free)], F[free])
        if np.max(trial) > 1.0e-10:
            test = np.flatnonzero(trial > 1.0e-10)
            r = -w[test] / (trial[test] - w[test])
            j = np.argmin(r)
            w += r[j] * (trial - w)
            fixed[test[j]] = True
            w[test[j]] = 0
        else:
            w = trial
            R = F - S @ w
            if R.min() > -1.0e-9:
                return w, R
            fixed[R.argmin()] = False
    raise RuntimeError("contact active set")


cases = [
    ("base", 122.5, 40, 30, 0),
    ("small", 122.5, 40, 20, 0),
    ("large", 122.5, 40, 40, 0),
    ("ring", 122.5, 40, 37, 29),
    ("near", 122.5, 30, 25, 0),
    ("rear", 122.5, 60, 30, 0),
    ("left", 112.5, 40, 30, 0),
    ("right", 132.5, 40, 30, 0),
    ("middle", 125.0, 125.0, 30, 0),
]


def solve(name, nx, nd, nh, E=7.0, nu=0.12, support=175.0, offset=2.5, loads=cases):
    t0 = time.time()
    x = np.linspace(0, W, nx + 1)
    if offset and 250 / nx > offset:
        x[1:-1] += offset
    d = np.linspace(0, W, nd + 1)
    h = np.linspace(0, H, nh + 1)
    ix = [np.argmin(abs(x - a - offset)) for a in [5, 245]]
    assert np.max(np.abs(x[ix] - [5 + offset, 245 + offset])) < 1e-8
    nodes = np.arange(len(x) * len(d) * len(h)).reshape(len(x), len(d), len(h))
    N = nodes.size
    K, m = elastic([x, d, h], E, nu)
    pins = [
        nodes[ix[0], 0, nh // 2],
        N + nodes[ix[0], 0, nh // 2],
        N + nodes[ix[1], 0, nh // 2],
    ]
    active = d <= support + 0.0001
    c = 2 * N + nodes[ix, :, :][:, active, -1].ravel()
    free = (dissection(nodes)[:, None] + np.arange(3)[None, :] * N).ravel()
    free = free[~np.isin(free, np.r_[pins, c])]
    print(
        name,
        "nodes",
        N,
        "K nnz",
        K.nnz,
        "support stations",
        len(c),
        "s",
        time.time() - t0,
        flush=True,
    )
    fac = splu(
        K[free, :][:, free].tocsc(),
        permc_spec="NATURAL",
        diag_pivot_thresh=0,
        options={"SymmetricMode": True, "Equil": False},
    )
    print("LU", fac.nnz, "s", time.time() - t0, flush=True)
    # Static condensation to the contact lines
    B = K[c, :][:, free].tocsr()
    S = K[c, :][:, c].toarray()
    for j in range(0, len(c), 10):
        S[:, j : j + 10] -= B @ fac.solve(B[j : j + 10, :].T.toarray())
    assert np.allclose(S, S.T, atol=1.0e-8)
    gravity = np.zeros(3 * N)
    gravity[2 * N :] = G * np.einsum("i,j,k->ijk", *m).ravel()
    assert abs(gravity.sum() - W * W * H * G) < 1e-9

    def state(F):
        w, R = contact(S, F[c] - B @ fac.solve(F[free]))
        u = np.zeros_like(F)
        u[c] = w
        u[free] = fac.solve(F[free] - B.T @ w)
        check = F - K @ u
        err = max(
            abs(check[free]).max(), abs(check[pins]).max(), abs(check[c] - R).max()
        )
        assert (
            err < 1.0e-7
            and abs(R.sum() - F.sum()) < 1.0e-6
            and np.max(np.abs(w * R)) < 1.0e-7
        )
        return u.reshape((3, *nodes.shape)), R, err

    u0, r0, err0 = state(gravity)
    for key, xc, dc, r, r0disk in loads:
        F = gravity.copy()
        F[2 * N + nodes[:, :, 0]] += disk(x, d, xc, dc, r, r0disk)
        u, R, err = state(F)
        delta = u - u0
        params = dict(
            mesh=name,
            nx=nx,
            nd=nd,
            nh=nh,
            load=key,
            xc=xc,
            dc=dc,
            r=r,
            inner=r0disk,
            E=E,
            nu=nu,
            roll_x=x[ix].tolist(),
            support=support,
            nodes=N,
            nelem=nx * nd * nh,
            load_N=P,
            gravity_N=gravity.sum(),
            reaction_N=float((R - r0).sum()),
            max_residual_N=max(err0, err),
            min_R_N=min(r0.min(), R.min()),
            open_nodes=int((R < 1e-8).sum()),
            n_support=len(R),
        )
        np.savez_compressed(
            out / (name + "_" + key + ".npz"),
            x=x,
            d=d,
            h=h,
            **{"displ": delta},
            R=R,
            R0=r0,
            params=json.dumps(params),
        )
        print(
            key,
            "max down",
            round(delta[2].max(), 4),
            "front mid",
            np.round(delta[:, nx // 2, 0, nh // 2], 4),
            "balance",
            round((R - r0).sum(), 6),
            "open",
            params["open_nodes"],
            flush=True,
        )
    print(name, "completed in", round(time.time() - t0, 1), "s", flush=True)


if __name__ == "__main__":
    solve("main", 50, 50, 6, loads=cases[:1])
    with (
        np.load(out / "main_base.npz") as run,
        np.load(root / "inputs/main_base.npz") as archive,
    ):
        np.testing.assert_allclose(
            run["displ"], archive["displ"], atol=1.0e-6, rtol=0.0
        )
    print("3D solution verified against archived nodal displacement (mm)")
