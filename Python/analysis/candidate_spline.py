"""Learn a radial pixel correction only from the 24 calibration checkerboards.
Cross-validation refits the initial k1,k2,k3 model per fold. CV test views
estimate pose from alternate checkerboard corners before scoring the others.
No foam data enter the fit or select model complexity.
"""

import numpy as np, cv2 as cv, pandas as pd, json
from scipy.interpolate import CubicSpline
from pathlib import Path

here = Path(__file__).resolve().parent
cal = here / "inputs"
here = here / "recomputed"
here.mkdir(exist_ok=True)


def jread(f):
    return json.loads(Path(f).read_text(encoding="utf-8-sig"))


def basis(uv, K, n):
    p = uv - K[:2, 2]
    r = np.linalg.norm(p, axis=1)
    knots = np.linspace(0, 4800, n + 1)
    # Radial increment in raw pixels, constrained to zero at the centre.
    B = CubicSpline(knots, np.eye(n + 1)[:, 1:], bc_type="natural")(np.minimum(r, 4800))
    return (B[:, None, :] * (p / (r[:, None] + 1.0e-20))[:, :, None]).reshape(-1, n)


def project(obj, rt, K, D):
    uv, J = cv.projectPoints(np.ascontiguousarray(obj), rt[:3], rt[3:], K, D)
    return uv.reshape(-1, 2), J[:, :6]


def initial(obj, observed, K, D):
    ok, r, t = cv.solvePnP(
        np.ascontiguousarray(obj), np.ascontiguousarray(observed), K, D
    )
    assert ok
    return np.r_[r.ravel(), t.ravel()]


def sample(blocks, K, D, n):
    sets = []
    for obj, observed, _ in blocks:
        rt = initial(obj, observed, K, D)
        uv, J = project(obj, rt, K, D)
        B = basis(uv, K, n)
        tag = np.c_[B, (observed - uv).ravel()]
        sets.append(tag - J @ np.linalg.lstsq(J, tag, rcond=None)[0])
    return np.vstack(sets)


def solve(sets, penalty):
    n = sets.shape[1] - 1
    reg = np.diff(np.eye(n + 1), axis=0, n=2)[:, 1:]
    lhs = np.vstack([sets[:, :-1], reg * np.sqrt(penalty), np.eye(n) * 0.015])
    rhs = np.r_[sets[:, -1], np.zeros(len(reg) + n)]
    return np.linalg.lstsq(lhs, rhs, rcond=None)[0]


def test(hold, K, D, coef):
    diffs = []
    for obj, observed, parity in hold:
        for i in [0, 1]:
            sel = parity == i
            rt = initial(obj[sel], observed[sel], K, D)
            for _ in range(3):
                uv, J = project(obj[sel], rt, K, D)
                rhs = (observed[sel] - uv).ravel() - basis(uv, K, len(coef)) @ coef
                rt += np.linalg.lstsq(J, rhs, rcond=None)[0]
            uv, _ = project(obj[~sel], rt, K, D)
            diffs.append(
                (observed[~sel] - uv) - (basis(uv, K, len(coef)) @ coef).reshape(-1, 2)
            )
    return np.sum(np.vstack(diffs) ** 2)


def main():
    conf = jread(cal / "calibration.json")
    df = pd.read_csv(cal / "corners.csv")
    data = {
        name: (
            rows[["X_mm", "Y_mm", "Z_mm"]].values.astype(float),
            rows[["u_px_0", "v_px_0"]].values,
            ((rows.col_0 + rows.row_0) % 2).values,
        )
        for name, rows in df.groupby("file")
    }
    folds = conf["validation"]["folds"]
    scores = {}
    for i, holdout in enumerate(folds):
        train = [val for key, val in data.items() if key not in holdout]
        hold = [data[key] for key in holdout]
        _, K, D, _, _ = cv.calibrateCamera(
            [v[0].astype("f") for v in train],
            [v[1].astype("f") for v in train],
            (8192, 6144),
            None,
            None,
            flags=cv.CALIB_ZERO_TANGENT_DIST | cv.CALIB_USE_QR,
        )
        scores["baseline"] = scores.get("baseline", 0) + test(hold, K, D, np.zeros(7))
        for n in [8, 12, 16, 24, 32, 48]:
            s = sample(train, K, D, n)
            for penalty in [0.03, 0.3, 3.0, 30.0]:
                key = str(n) + "_" + str(penalty)
                scores[key] = scores.get(key, 0) + test(hold, K, D, solve(s, penalty))
    scores = {k: (v / len(df)) ** 0.5 for k, v in scores.items()}
    print(scores)
    k = min(scores, key=scores.get)
    n, penalty = k.split("_")
    K = np.array(conf["K"])
    D = np.array(conf["distortion"])
    coef = solve(sample(list(data.values()), K, D, int(n)), float(penalty))
    result = dict(
        knots_px=np.linspace(0, 4800, len(coef) + 1).tolist(),
        delta_px=[0.0] + coef.tolist(),
        center=K[:2, 2].tolist(),
        selection=k,
        cv_rms_px=scores,
    )
    (here / "lens.json").write_text(json.dumps(result, indent=2))
    print(k, scores[k], coef)


if __name__ == "__main__":
    main()
