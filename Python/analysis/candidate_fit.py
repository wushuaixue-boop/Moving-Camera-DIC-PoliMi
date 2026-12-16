"""Slide 17. Compare the candidate checkerboard models before the speckle fit.
Adapted from model_study/checker/fit.py and optics/apply_lens.py.
Run candidate_spline.py first. The rational candidate is handled in rational.py.
"""

import cv2 as cv
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
import json
from dic import inputs as cal, out as here, read, K, dist
from rational import blocks, basefit, polyval

model = read(here / "lens.json")
spline = CubicSpline(model["knots_px"], model["delta_px"], bc_type="natural")
center = np.asarray(model["center"])


def correct(uv):
    z = np.asarray(uv) - center
    radius = np.sqrt(z[..., 0] ** 2 + z[..., 1] ** 2)
    return (
        uv
        + z * (spline(np.minimum(radius, 4800)) / np.maximum(radius, 1e-15))[..., None]
    )


def undo(uv):
    out = np.asarray(uv).copy()
    for _ in range(6):
        out += uv - correct(out)
    return out


def polyfit(train, order=5):
    M, D, RT, e = basefit(train)
    p0 = np.r_[M[0, 0], M[1, 1], M[0, 2], M[1, 2], D, np.zeros(order - 3), RT.ravel()]
    count = order + 4
    X = [v[0] for v in train]
    obs = np.vstack([v[1] for v in train])

    def residual(p, jac=False):
        f = p[:2]
        c = p[2:4]
        ks = p[4:count]
        rows = [
            cv.projectPoints(x, rt[:3], rt[3:], np.eye(3), None)
            for x, rt in zip(X, p[count:].reshape(-1, 6))
        ]
        a = np.vstack([r[0] for r in rows]).reshape(-1, 2)
        s = np.sum(a * a, axis=1, keepdims=True)
        basis = s ** np.arange(1, order + 1)
        h = 1.0 + (basis @ ks[:, None])
        if not jac:
            return (a * f * h + c - obs).ravel()
        J = np.zeros((len(a) * 2, len(p)))
        J[::2, 0] = a[:, 0] * h[:, 0]
        J[1::2, 1] = a[:, 1] * h[:, 0]
        J[::2, 2] = J[1::2, 3] = 1
        J[:, 4:count] = ((a * f)[:, :, None] * basis[:, None, :]).reshape(-1, order)
        dh = (s ** np.arange(order)) @ (ks * np.arange(1, order + 1))
        T = (
            h[:, :, None] * np.eye(2)
            + 2.0 * dh[:, None, None] * a[:, :, None] * a[:, None, :]
        ) * f[None, :, None]
        j = 0
        for i, (uv, A) in enumerate(rows):
            l = len(uv)
            J[2 * j : 2 * (j + l), count + 6 * i : count + 6 * i + 6] = (
                T[j : j + l] @ A[:, :6].reshape(-1, 2, 6)
            ).reshape(-1, 6)
            j += l
        return J

    result = least_squares(
        residual,
        p0,
        method="lm",
        jac=lambda p: residual(p, True),
        x_scale="jac",
        max_nfev=100,
        ftol=1.0e-11,
        xtol=1.0e-11,
    )
    assert result.success
    p = result.x
    M = np.array([[p[0], 0.0, p[2]], [0.0, p[1], p[3]], [0.0, 0.0, 1.0]])
    return M, p[4:count], p[count:].reshape(-1, 6), np.sqrt(np.mean(result.fun**2) * 2)


def project(a, M, d, key):
    s = np.sum(a * a, axis=-1, keepdims=True)
    fac = polyval(s, d)
    uv = a * fac * np.diag(M)[:2] + M[:2, 2]
    return correct(uv.astype("float32")) if key == "spline" else uv


def points(X, rt, M, d, key):
    z = X @ cv.Rodrigues(rt[:3])[0].T + rt[3:]
    return project(z[:, :2] / z[:, 2:], M, d, key)


def pose(X, obs, t0, M, d, key):
    if key == "spline":
        ok, rv, tv = cv.solvePnP(
            X,
            np.ascontiguousarray(undo(obs)),
            K,
            dist,
            t0[:3].copy(),
            t0[3:].reshape(-1, 1).copy(),
            True,
            flags=cv.SOLVEPNP_ITERATIVE,
        )
        assert ok
        return np.r_[rv.ravel(), tv.ravel()]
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
    den = 1.0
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


def main():
    conf = read(cal / "calibration.json")
    data = blocks()
    models = {}
    for key in ["poly", "spline"]:
        err = 0.0
        n = 0
        cvlist = []
        if key == "spline":
            lens = model
            M = K
            d = dist[[0, 1, 4]]
            metrics = safety(M, d, key)
            rms = lens["cv_rms_px"][lens["selection"]]
            fit = None
        else:
            for fold in [*conf["validation"]["folds"], []]:
                train = [v for n0, v in data.items() if n0 not in fold]
                test = [v for n0, v in data.items() if n0 in fold]
                M, d, RT, fit = polyfit(train)
                metrics = safety(M, d, key)
                if fold:
                    e, c = validate(test, M, d, key)
                    err += e
                    n += c
                    cvlist.append(np.sqrt(e / c))
            assert n == 1296
            rms = np.sqrt(err / n)
        models[key] = dict(
            M=M.tolist(),
            d=d.tolist(),
            check_rms_px=fit,
            cv_rms_px=rms,
            fold_rms_px=cvlist,
            **metrics
        )
        print(models[key])
    (here / "models.json").write_text(json.dumps(models, indent=2))


if __name__ == "__main__":
    main()
