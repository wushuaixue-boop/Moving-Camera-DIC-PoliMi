"""Use frozen rational poses and refit the zero-motion spline.
Replay each raw frame using one interpolation per output pixel per model.
"""

import json
from concurrent.futures import ThreadPoolExecutor

import cv2 as cv
import numpy as np
from scipy.interpolate import CubicSpline

from dic import (
    SCALE,
    SCALE_FACTOR,
    K,
    Rt,
    dist,
    geom,
    inputs,
    out,
    pairs,
    plane_grid,
    poses,
    raw,
    read,
    readcsv,
    remap,
    root,
    xyz,
)

cfg = read(inputs / "rational_spline.json")
lens = cfg["camera"]
M = np.array(lens["M"])
d = np.array(lens["d"])


def radial(pose, abc, xy, N=12, limit=0.6):
    # Delta in normalized coordinates * 6059 px. dQ/d(normalized)
    # is the inverse plane projection Jacobian, matched to remap below.
    R, t = Rt(pose)
    q = np.c_[xy, xy @ abc[:2] + abc[2]] @ R.T + t
    m = q[:, :2] / q[:, 2:]
    r = np.linalg.norm(m, axis=1)
    dxy = R[:, :2] + R[:, 2:] * abc[:2]
    J = (dxy[None, :2, :] - m[:, :, None] * dxy[None, 2:, :]) / q[:, 2:, None]
    ray = (
        np.linalg.solve(J, (m / np.maximum(r[:, None], 1e-10))[:, :, None])[:, :, 0]
        / 6059
    )
    knots = np.linspace(0, limit, N + 1)
    basis = CubicSpline(knots, np.eye(N + 1)[:, 1:-1], axis=0, bc_type="natural")(
        np.minimum(limit, r)
    )
    return ray[:, :, None] * basis[:, None, :], r


def ga(points):
    G = np.zeros((len(points), len(points)))
    for i, pt in enumerate(points):
        dx = points[:, 0] - pt[0]
        ok = (np.arange(len(points)) % 3 == i % 3) & (abs(dx) <= 80)
        if ok.sum() >= 5 and dx[ok].min() < 0 < dx[ok].max() and np.ptp(dx[ok]) >= 120:
            x = (dx[ok] - dx[ok].mean()) * SCALE
            G[i, ok] = 100 * x / (x @ x)
        else:
            G[i, :] = np.nan
    return G


def regress(U, A, G, fold, reg, exxWeight, wy, degree):
    select = np.arange(4) != fold
    # Differences in average shift can reflect pose translation. For degree=1
    # also allow a nuisance linear trend in training. Neither offsets nor trends
    # get transferred or subtracted from the test data.
    a = A[select]
    u = U[select]
    m = a.shape[-1]
    weight = np.array([1.0, wy])[None, None, :, None]
    rows = np.concatenate([a, u[:, :, :, None]], axis=-1)
    tracks = rows.reshape(len(rows), 85, 3, 2, -1)
    B = np.vander(np.linspace(-1, 1, 85), degree + 1)
    residual = tracks - np.einsum("ij,tj...->ti...", B @ np.linalg.pinv(B), tracks)
    D = (residual.reshape(rows.shape) * weight).reshape(-1, m + 1)
    e = (G @ rows[:, :, 0]).reshape(-1, m + 1)
    e = e[np.isfinite(e[:, 0])]
    D = np.vstack([D, e * exxWeight])
    curvature = np.diff(np.eye(m + 2)[:, 1:-1], 2, axis=0)
    prior = np.r_[reg * curvature, 0.0002 * np.eye(m)]
    return np.linalg.lstsq(
        np.vstack([D[:, :-1], prior]), np.r_[D[:, -1], np.zeros(len(prior))], rcond=None
    )[0]


def setup(s):
    ps, pt, f, abc = geom(s)
    r = (
        readcsv(inputs / (s + "_rational_poses.csv"))
        .query("model=='rational'")
        .reset_index(drop=True)
    )
    assert r.filename.equals(ps.filename)
    assert np.array_equal(r.group, ps.group)
    assert r.max_roi_r.max() < 0.6
    for i, rec in r.iterrows():
        a = cv.Rodrigues(rec[["rx", "ry", "rz"]].to_numpy(dtype=float))[0]
        ps.loc[i, [f"R{ii}{jj}" for ii in [1, 2, 3] for jj in [1, 2, 3]]] = a.ravel()
        ps.loc[i, ["tx", "ty", "tz"]] = rec[["tx", "ty", "tz"]].to_numpy(dtype=float)
    return ps, pt, f, abc


def calibrate():

    ps, pt, f, abc = setup("Z")
    G = ga(pt)
    N = cfg["n"]
    z = readcsv(out / "Z_checker.csv").query("2<=group<=5")
    U = z[["u_mm", "v_mm"]].values.reshape(4, 255, 2)
    assert np.allclose(
        U[:, :, 0] @ G.T, z.apparent_exx_pct.values.reshape(4, 255), equal_nan=True
    )
    loc = xyz(pt, abc)[:, :2]

    def field(g, xy):
        return np.mean(
            [radial(ps.iloc[i], abc, xy, N)[0] for i in range(4 * g, 4 * g + 4)], axis=0
        )

    A = np.stack([field(i + 1, loc + U[i]) for i in range(4)]) - field(0, loc)[None]
    c = regress(
        U,
        A,
        G,
        -1,
        cfg["smooth"],
        cfg["strain_weight"],
        cfg["vertical_weight"],
        cfg["degree"],
    )
    m = {
        k: cfg[k]
        for k in [
            "n",
            "smooth",
            "strain_weight",
            "vertical_weight",
            "degree",
            "dev_groups",
            "holdout_groups",
            "knots",
            "focal_scale_px",
        ]
    }
    m.update(coeff=[0] + c.tolist() + [0], camera=lens)
    (out / "rational_spline.json").write_text(json.dumps(m, indent=2))
    return m


def factor(s):
    return (1 + s * (d[0] + s * (d[1] + s * d[2]))) / (
        1 + s * (d[3] + s * (d[4] + s * d[5]))
    )


def apply(s, m=None):
    ps, pt, f, (a, b, c) = setup(s)
    x = np.arange(2361, dtype=float) * SCALE + 40 * SCALE_FACTOR
    y = np.arange(601, dtype=float) * SCALE - 12 * SCALE_FACTOR
    train = m is None
    if train:
        m = cfg
    spl = CubicSpline(m["knots"], m["coeff"], bc_type="natural")
    r0 = np.linspace(0, 0.6, 12001)
    r1 = r0 + spl(r0) / 6059
    assert (np.diff(r1 * factor(r1**2)) > 0).all()
    P = poses(s)
    X, Y, xyz0 = plane_grid(a, b, intercept=c)

    def frame(i):
        im = raw(s, i)
        R, t = Rt(ps.iloc[i])
        H = R @ np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [a, b, c]])
        H[:, 2] += t
        dst = np.empty((2, len(y), len(x)), dtype=np.uint8)
        if train:
            dst[1] = remap(im, xyz0, P[i], K, dist, X.shape)
        for j in range(0, len(y), 96):
            u, v, z = (
                H[:, 0, None, None] * x[None, None, :]
                + H[:, 1, None, None] * y[None, j : j + 96, None]
                + H[:, 2, None, None]
            )
            xx, yy = u / z, v / z
            r = np.sqrt(xx * xx + yy * yy)
            assert r.max() < 0.60
            for k, mag in (
                [(0, 1.0)]
                if train
                else [(0, 1.0), (1, 1.0 + spl(r) / (6059 * np.maximum(1.0e-10, r)))]
            ):
                ax, ay = xx * mag, yy * mag
                fac = factor(ax * ax + ay * ay)
                uv = np.dstack(
                    (M[0, 0] * ax * fac + M[0, 2], M[1, 1] * ay * fac + M[1, 2])
                ).astype("float32")
                dst[k, j : j + 96] = cv.remap(im, uv, None, cv.INTER_LINEAR)
        return dst

    with ThreadPoolExecutor(max_workers=3) as pool:
        maps = list(pool.map(frame, range(len(ps))))

    for i, tag in enumerate(["checker", "original"] if train else ["checker", "plus"]):
        prev = readcsv(root / "fields" / (s + "_" + tag + ".csv"))
        imgs = np.stack([a[i] for a in maps]).reshape(-1, 4, 601, 2361)
        fields = pairs(s, imgs)
        fields.to_csv(out / (s + "_" + tag + ".csv"), index=False)
        assert np.array_equal(
            prev[["group", "node", "x", "y"]], fields[["group", "node", "x", "y"]]
        )
        assert fields.accepted.all()
        assert (fields.groupby("group").apparent_exx_pct.count() == 243).all()
        assert np.array_equal(
            fields.apparent_exx_pct.isna(), prev.apparent_exx_pct.isna()
        )
        cols = ["u_mm", "v_mm", "apparent_exx_pct"]
        print(
            "Max difference from published",
            tag,
            (prev[cols] - fields[cols]).abs().max().to_dict(),
        )
        np.testing.assert_allclose(
            fields[cols], prev[cols], atol=0.002, rtol=0, equal_nan=True
        )


def main():
    for s in ["Z", "W"]:
        apply(s)
    m = calibrate()
    np.testing.assert_allclose(m["coeff"], cfg["coeff"], atol=0.005, rtol=0.0)
    for s in ["Z", "W"]:
        apply(s, m)


if __name__ == "__main__":
    import dic
    import photos

    dic.src = photos.resolve()
    main()
