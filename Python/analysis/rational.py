"""Fit rational intrinsics on 1,296 measured corners and refit 44 tag poses."""

import json

import cv2 as cv
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from dic import Rt, conf, geom, inputs, out, read, readcsv


def blocks():
    df = readcsv(inputs / "corners.csv")
    return {
        name: (
            np.ascontiguousarray(rows[["X_mm", "Y_mm", "Z_mm"]].values.astype(float)),
            np.ascontiguousarray(rows[["u_px_0", "v_px_0"]].values),
            ((rows.col_0 + rows.row_0) % 2).values,
        )
        for name, rows in df.groupby("file")
    }


def basefit(train, rational=False):
    flags = cv.CALIB_ZERO_TANGENT_DIST | cv.CALIB_USE_QR
    if rational:
        flags |= cv.CALIB_RATIONAL_MODEL
    e, M, D, rv, tv = cv.calibrateCamera(
        [v[0].astype("f") for v in train],
        [v[1].astype("f") for v in train],
        (8192, 6144),
        None,
        None,
        flags=flags,
        criteria=(3, 160, 1.0e-10),
    )
    return (
        M,
        D.ravel()[[0, 1, 4, 5, 6, 7] if rational else [0, 1, 4]],
        np.stack([np.r_[r.ravel(), t.ravel()] for r, t in zip(rv, tv)]),
        e,
    )


def polyval(s, co):
    b = 0.0
    for k in co[::-1]:
        b = (b + k) * s
    return 1.0 + b


def project(a, M, d, key):
    s = np.sum(a * a, axis=-1, keepdims=True)
    fac = polyval(s, d[:3]) / polyval(s, d[3:]) if key == "rational" else polyval(s, d)
    uv = a * fac * np.diag(M)[:2] + M[:2, 2]
    return uv


def points(X, rt, M, d, key):
    z = X @ cv.Rodrigues(rt[:3])[0].T + rt[3:]
    return project(z[:, :2] / z[:, 2:], M, d, key)


def pose(X, obs, t0, M, d, key):
    sol = least_squares(
        lambda p: (points(X, p, M, d, key) - obs).ravel(), t0, method="lm", max_nfev=100
    )
    assert sol.success
    return sol.x


def validate(test, M, d, key):
    errors = []
    for X, obs, parity in test:
        for i in [0, 1]:
            sel = parity == i
            ok, rv, tv = cv.solvePnP(X[sel], obs[sel], M, None)
            assert ok
            rt = pose(X[sel], obs[sel], np.r_[rv.ravel(), tv.ravel()], M, d, key)
            errors.extend(points(X[~sel], rt, M, d, key) - obs[~sel])
    return np.sum(np.array(errors) ** 2), len(errors)


def safety(M, d, key):
    r = np.linspace(0, 0.87, 10001)
    uv = project(np.c_[r, 0.0 * r], M, d, key)
    rd = (uv[:, 0] - M[0, 2]) / M[0, 0]
    den = polyval(r * r, d[3:]).min() if key == "rational" else 1.0
    corn = np.array([[a, b] for a in [0, 8191] for b in [0, 6143]])
    corner_r = np.linalg.norm((corn - M[:2, 2]) / np.diag(M)[:2], axis=1).max()
    jac = np.gradient(rd, r).min()
    print(
        "safety",
        key,
        "den",
        den,
        "min derivative",
        jac,
        "r_end",
        rd[-1],
        "corner",
        corner_r,
        flush=True,
    )
    assert den > 0.001 and jac > 0.01 and rd[-1] > corner_r
    return dict(min_denom=den, min_derivative=jac, rd_end=rd[-1], corner_r=corner_r)


def fit():
    data = blocks()
    ss = 0.0
    n = 0
    for fold in conf["validation"]["folds"] + [[]]:
        train = [v for k, v in data.items() if k not in fold]
        test = [v for k, v in data.items() if k in fold]
        M, d, rt, e = basefit(train, True)
        diagnostics = safety(M, d, "rational")
        if fold:
            se, count = validate(test, M, d, "rational")
            ss += se
            n += count
    assert n == 1296
    model = dict(
        M=M.tolist(),
        d=d.tolist(),
        check_rms_px=float(e),
        cv_rms_px=np.sqrt(ss / n),
        **diagnostics,
    )
    reference = read(inputs / "rational_spline.json")["camera"]
    np.testing.assert_allclose(model["cv_rms_px"], reference["cv_rms_px"], atol=1.0e-4)
    for k in ["M", "d"]:
        np.testing.assert_allclose(model[k], reference[k], rtol=1.0e-4, atol=1.0e-4)
    (out / "rational.json").write_text(json.dumps(model, indent=2))
    print("Five-fold RMS (px)", model["cv_rms_px"])
    for s in ["Z", "W"]:
        ps = geom(s)[0]
        ob = readcsv(inputs / (s + "_tag_corners.csv"))
        tag = readcsv(inputs / (s + "_tag_map_mm.csv"))
        rows = []
        for i, p in ps.iterrows():
            f = tag.merge(
                ob[ob.filename == p.filename],
                on=["id", "corner"],
                validate="one_to_one",
            )
            assert len(f) == 16
            X = np.ascontiguousarray(f[["X", "Y", "Z"]].to_numpy(float))
            uv = np.ascontiguousarray(f[["u_px_0", "v_px_0"]].to_numpy(float))
            R, t = Rt(p)
            ext = pose(X, uv, np.r_[cv.Rodrigues(R)[0].ravel(), t], M, d, "rational")
            pred = points(X, ext, M, d, "rational")
            rms = np.sqrt(np.mean(np.sum((pred - uv) ** 2, axis=1)))
            rows.append([p.filename, p.group, rms, *ext])
        r = pd.DataFrame(
            rows,
            columns=[
                "filename",
                "group",
                "refitpose_rms_px",
                "rx",
                "ry",
                "rz",
                "tx",
                "ty",
                "tz",
            ],
        )
        r.to_csv(out / (s + "_rational_poses.csv"), index=False)
        saved = readcsv(inputs / (s + "_rational_poses.csv"))
        assert r.filename.equals(saved.filename)
        for k in ["rx", "ry", "rz", "tx", "ty", "tz"]:
            np.testing.assert_allclose(r[k], saved[k], atol=1.0e-4, rtol=1.0e-5)
        print(s, "verified", len(r), "rational poses")


if __name__ == "__main__":
    fit()
