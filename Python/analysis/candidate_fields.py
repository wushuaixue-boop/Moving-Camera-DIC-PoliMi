"""Slide 17. Refit four-tag poses and repeat DIC for the two alternative lens models."""

import cv2 as cv
import numpy as np
import pandas as pd
import dic
from dic import (
    read,
    readcsv,
    inputs,
    fields,
    out as here,
    Rt,
    K,
    dist,
    SCALE,
    SCALE_FACTOR,
    geom,
    raw,
    pairs,
)
from candidate_fit import pose, points, correct, polyval
from concurrent.futures import ThreadPoolExecutor


def warp(uv):
    # Radial baseline before the checkerboard-only spline.
    x, y = uv[..., 0], uv[..., 1]
    r2 = x * x + y * y
    f = 1.0 + r2 * (dist[0] + r2 * (dist[1] + r2 * dist[4]))
    return np.dstack((K[0, 0] * x * f + K[0, 2], K[1, 1] * y * f + K[1, 2])).astype(
        "float32"
    )


def run(series):
    models = read(here / "models.json")
    ps, points0, frac, (a, b, c) = geom(series)
    obs = readcsv(inputs / (series + "_tag_corners.csv"))
    tagmap = readcsv(inputs / (series + "_tag_map_mm.csv"))
    x = np.arange(2361, dtype=float) * SCALE + 40 * SCALE_FACTOR
    y = np.arange(601, dtype=float) * SCALE - 12 * SCALE_FACTOR

    def frame(i):
        p = ps.iloc[i]
        R, t = Rt(p)
        joined = tagmap.merge(
            obs[obs.filename == p.filename], on=["id", "corner"], validate="one_to_one"
        )
        assert len(joined) == 16
        X = np.ascontiguousarray(joined[["X", "Y", "Z"]].to_numpy(float))
        uv = np.ascontiguousarray(joined[["u_px_0", "v_px_0"]].to_numpy(float))
        rv = cv.Rodrigues(R)[0]

        def err(pred):
            return np.sqrt(np.mean(np.sum((pred - uv) ** 2, axis=1)))

        e0 = err(cv.projectPoints(X, rv, t, K, dist)[0].reshape(-1, 2))
        assert abs(e0 - p.reprojection_rms_px) < 0.00001
        im = raw(series, i)
        dest = {}
        rec = []
        for key, m in models.items():
            M = np.array(m["M"])
            d = np.array(m["d"])
            rt = pose(X, uv, np.r_[rv.ravel(), t.ravel()], M, d, key)
            e = err(points(X, rt, M, d, key))
            A = cv.Rodrigues(rt[:3])[0]
            H = A @ np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [a, b, c]])
            H[:, 2] += rt[3:]
            image = np.empty((len(y), len(x)), dtype=np.uint8)
            maxr2 = 0.0
            for j in range(0, len(y), 96):
                u, v, z = (
                    H[:, 0, None, None] * x[None, None, :]
                    + H[:, 1, None, None] * y[None, j : j + 96, None]
                    + H[:, 2, None, None]
                )
                un, vn = u / z, v / z
                s = un**2 + vn**2
                maxr2 = max(maxr2, float(s.max()))
                if key == "spline":
                    uv1 = correct(warp(np.dstack((un, vn)))).astype(np.float32)
                else:
                    fac = polyval(s, d)
                    uv1 = np.dstack(
                        (M[0, 0] * un * fac + M[0, 2], M[1, 1] * vn * fac + M[1, 2])
                    ).astype("float32")
                image[j : j + 96] = cv.remap(im, uv1, None, cv.INTER_LINEAR)
            assert maxr2 < 0.87**2
            dest[key] = image
            rec.append([p.filename, p.group, key, e0, e, np.sqrt(maxr2), *rt])
        print(series, i + 1, flush=True)
        return dest, rec

    with ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(frame, range(len(ps))))
    pd.DataFrame(
        [r for f in results for r in f[1]],
        columns=[
            "filename",
            "group",
            "model",
            "original_rms_px",
            "refitpose_rms_px",
            "max_roi_r",
            "rx",
            "ry",
            "rz",
            "tx",
            "ty",
            "tz",
        ],
    ).to_csv(here / (series + "_poses.csv"), index=False)
    base = readcsv(fields / (series + "_original.csv"))
    for key in models:
        print("DIC", series, key)
        f = pairs(
            series, np.stack([r[0][key] for r in results]).reshape(-1, 4, 601, 2361)
        )
        f.to_csv(here / (series + "_" + key + ".csv"), index=False)
        assert np.allclose(
            f[["group", "node", "x", "y"]], base[["group", "node", "x", "y"]]
        )
        assert f.accepted.all()
        assert (f.apparent_exx_pct.notna() == base.apparent_exx_pct.notna()).all()


if __name__ == "__main__":
    dic.src = inputs.parents[2] / "data"
    for s in ["W", "Z"]:
        run(s)
