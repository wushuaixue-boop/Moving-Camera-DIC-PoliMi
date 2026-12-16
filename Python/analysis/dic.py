"""Raw pipeline. Coordinates use the original 28.7 mm tag scale and native JPEG pixels."""

import json
from pathlib import Path

import cv2 as cv
import numpy as np
import pandas as pd

cv.setNumThreads(2)
root = Path(__file__).resolve().parent
src = root / "images"
inputs = root / "inputs"
fields = root / "fields"
out = root / "recomputed"
out.mkdir(exist_ok=True)


def read(p):
    return json.loads(Path(p).read_text(encoding="utf-8-sig"))


def readcsv(p):
    import warnings

    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="The 'float_precision' argument is deprecated.*"
        )
        return pd.read_csv(p, float_precision="round_trip")


SCALE_FACTOR = 28.7 / 30
SCALE = GRID_PITCH_MM = 0.125 * SCALE_FACTOR
RADIUS = 26
SEARCH = 76


def project(xyz, pose, K, dist):
    return cv.projectPoints(np.ascontiguousarray(xyz), pose[:3], pose[3:], K, dist)[
        0
    ].reshape(-1, 2)


def gray(path):
    return cv.imdecode(
        np.fromfile(path, np.uint8), cv.IMREAD_GRAYSCALE | cv.IMREAD_IGNORE_ORIENTATION
    )


def remap(im, xyz, p, K, dist, shape):
    # Evaluate in strips to avoid allocating the large OpenCV Jacobian for the whole grid.
    # Match the original floating-point interpolation coordinates. Rounding
    # the measured millimetres first can move a source pixel across a lookup bin.
    raster_points = np.float32(xyz / SCALE_FACTOR)
    raster_pose = np.r_[p[:3], p[3:] / SCALE_FACTOR]
    uv = (
        np.vstack(
            [
                project(chunk, raster_pose, K, dist)
                for chunk in np.array_split(raster_points, 64)
            ]
        )
        .astype(np.float32)
        .reshape(*shape, 2)
    )
    return cv.remap(im, uv, None, cv.INTER_LINEAR)


def plane_grid(ax, ay, pixel=GRID_PITCH_MM, intercept=0.0):
    x = 40 * SCALE_FACTOR + pixel * np.arange(round(295 * SCALE_FACTOR / pixel) + 1)
    y = -12 * SCALE_FACTOR + pixel * np.arange(round(75 * SCALE_FACTOR / pixel) + 1)
    X, Y = np.meshgrid(x, y)
    depth = np.float32((ax * X + ay * Y) / SCALE_FACTOR)
    depth += intercept / SCALE_FACTOR
    return (
        X,
        Y,
        np.stack((X, Y, depth.astype(float) * SCALE_FACTOR), axis=-1).reshape(-1, 3),
    )


def grid_points(roi):
    x, top, bottom = roi.T
    # Keep the 24-pixel column pitch and the original upper/middle/lower subsets.
    columns = np.linspace(
        x[0] + RADIUS + 5,
        x[-1] - RADIUS - 5,
        round((x[-1] - x[0] - 2 * (RADIUS + 5)) / 24) + 1,
    )
    points = []
    for column in columns:
        lower = np.interp(column, x, bottom) - RADIUS - 3
        upper = np.interp(column, x, top) + RADIUS + 3
        if lower <= upper:
            raise ValueError("Subset crosses boundary of speckled face")
        for ordinate in np.linspace(upper, lower, 3):
            points.append((round(column), round(ordinate)))
    return np.int32(points)


def peak(a, b, x, y, dx, dy, search):
    r = RADIUS
    if not (r <= x < a.shape[1] - r and r <= y < a.shape[0] - r):
        return np.nan, np.nan, np.nan, np.nan
    x0, x1 = max(r, x + dx - search), min(b.shape[1] - r - 1, x + dx + search)
    y0, y1 = max(r, y + dy - search), min(b.shape[0] - r - 1, y + dy + search)
    patch = a[y - r : y + r + 1, x - r : x + r + 1]
    if x1 - x0 < 3 or y1 - y0 < 3 or np.std(patch) < 6.375:
        return np.nan, np.nan, np.nan, np.nan
    surface = cv.matchTemplate(
        b[y0 - r : y1 + r + 1, x0 - r : x1 + r + 1], patch, cv.TM_CCOEFF_NORMED
    )
    _, value, _, (i, j) = cv.minMaxLoc(surface)
    if i == 0 or j == 0 or i == surface.shape[1] - 1 or j == surface.shape[0] - 1:
        return np.nan, np.nan, value, np.nan
    m = np.float64(surface[j - 1 : j + 2, i - 1 : i + 2])
    dxy = (m[2, 2] - m[0, 2] - m[2, 0] + m[0, 0]) / 4
    H = np.array(
        [[m[1, 2] - 2 * m[1, 1] + m[1, 0], dxy], [dxy, m[2, 1] - 2 * m[1, 1] + m[0, 1]]]
    )
    if H[0, 0] >= 0 or np.linalg.det(H) < 1e-10:
        return np.nan, np.nan, value, np.nan
    offset = np.linalg.solve(H, -np.array([m[1, 2] - m[1, 0], m[2, 1] - m[0, 1]]) / 2)
    if np.max(np.abs(offset)) > 1:
        return np.nan, np.nan, value, np.nan
    surface[max(0, j - 4) : j + 5, max(0, i - 4) : i + 5] = -np.inf
    return (
        x0 + i + offset[0] - x,
        y0 + j + offset[1] - y,
        value,
        value - float(surface.max()),
    )


def correlate(a, b, points):
    offsets = np.empty((len(points), 2))
    corr, gap, closure = np.full((3, len(points)), np.nan)
    for i, (x, y) in enumerate(points):
        dx, dy, corr[i], gap[i] = peak(a, b, x, y, 0, 0, SEARCH)
        offsets[i] = dx, dy
        if corr[i] >= 0.75 and gap[i] >= 0.015 and np.isfinite(dx):
            u, v = round(dx), round(dy)
            reverse = peak(b, a, x + u, y + v, -u, -v, 12)
            closure[i] = np.hypot(dx + reverse[0], dy + reverse[1])
    good = closure <= 0.75
    return offsets, corr, gap, closure, good


def mean_image(images):
    return np.rint(np.mean(images, axis=0)).astype(np.uint8)


def rms(values):
    return float(np.sqrt(np.mean(np.asarray(values) ** 2))) if len(values) else np.nan


def percentile_abs(values, percent=95):
    return float(np.percentile(np.abs(values), percent)) if len(values) else np.nan


def axial_strain(u, points, good):
    # Same horizontal material-coordinate gauge as the bottle experiment.
    result = np.full(len(points), np.nan)
    layers = np.arange(len(points)) % 3
    for i in np.flatnonzero(good):
        dx_px = points[:, 0] - points[i, 0]
        use = good & (layers == layers[i]) & (np.abs(dx_px) <= 80)
        if (
            use.sum() >= 5
            and dx_px[use].min() < 0 < dx_px[use].max()
            and np.ptp(dx_px[use]) >= 120
        ):
            result[i] = 100 * np.polyfit(dx_px[use] * SCALE, u[use], 1)[0]
    return result


def bend_metrics(v, frac):
    # At least two of the three layers must be valid in each column.
    columns = v.reshape(-1, 3)
    usable = np.isfinite(columns).sum(axis=1) >= 2
    ordinate = np.full(len(columns), np.nan)
    if usable.any():
        ordinate[usable] = np.nanmedian(columns[usable], axis=1)
    pos = frac[::3]
    left, center, right = [
        (pos >= lo) & (pos <= hi) & usable
        for lo, hi in [(0.05, 0.15), (0.45, 0.55), (0.85, 0.95)]
    ]
    bend = np.nan
    if min(left.sum(), center.sum(), right.sum()) >= 2:
        line = np.interp(
            pos[center],
            [np.median(pos[left]), np.median(pos[right])],
            [np.median(ordinate[left]), np.median(ordinate[right])],
        )
        bend = float(np.median(ordinate[center] - line))
    return dict(
        band_columns_left=int(left.sum()),
        band_columns_center=int(center.sum()),
        band_columns_right=int(right.sum()),
        center_bend_mm=bend,
    )


def measure(a, b, points, frac):
    uv, corr, gap, closure, good = correlate(a, b, points)
    displacement = np.where(good[:, None], uv * SCALE, np.nan)
    u, v = displacement.T
    vector = np.hypot(u[good], v[good])
    strain = axial_strain(u, points, good)
    e = strain[np.isfinite(strain)]
    summary = dict(
        n_nodes=len(points),
        n_valid=int(good.sum()),
        n_exx=len(e),
        u_mean_mm=float(u[good].mean()) if good.any() else np.nan,
        v_mean_mm=float(v[good].mean()) if good.any() else np.nan,
        u_rms_mm=rms(u[good]),
        v_rms_mm=rms(v[good]),
        vector_rms_mm=rms(vector),
        vector_p95_mm=percentile_abs(vector),
        exx_mean_pct=float(e.mean()) if len(e) else np.nan,
        exx_rms_pct=rms(e),
        exx_abs_p95_pct=percentile_abs(e),
        median_zncc=float(np.median(corr[good])) if good.any() else np.nan,
        **bend_metrics(v, frac),
    )
    fields = dict(
        accepted=good,
        u_mm=u,
        v_mm=v,
        apparent_exx_pct=strain,
        zncc=corr,
        peak_gap=gap,
        roundtrip_px=closure,
    )
    return summary, fields


conf = read(inputs / "calibration.json")
K = np.array(conf["K"])
dist = np.array(conf["distortion"])


def geom(series):
    roi = readcsv(inputs / (series + "_roi.csv")).values
    pts = grid_points(roi)
    frac = (pts[:, 0] - roi[0, 0]) / (roi[-1, 0] - roi[0, 0])
    ps = (
        readcsv(inputs / (series + "_camera_poses.csv"))
        .sort_values("filename")
        .reset_index(drop=True)
    )
    abc = read(inputs / (series + "_plane.json"))["a_b_c"]
    return ps, pts, frac, np.array(abc)


def Rt(r):
    R = (
        r[[f"R{i}{j}" for i in [1, 2, 3] for j in [1, 2, 3]]]
        .to_numpy(dtype=float)
        .reshape(3, 3)
    )
    return R, r[["tx", "ty", "tz"]].to_numpy(dtype=float)


def xyz(points, abc):
    xy = points * SCALE + np.array([40, -12]) * SCALE_FACTOR
    return np.c_[xy, xy @ abc[:2] + abc[-1]]


def poses(series):
    ps, _, _, _ = geom(series)
    return np.stack(
        [np.r_[cv.Rodrigues(Rt(r)[0])[0].ravel(), Rt(r)[1]] for _, r in ps.iterrows()]
    )


def raw(series, i):
    ps = geom(series)[0]
    photo = (
        src / ("photo_zero" if series == "Z" else "photo_water") / ps.filename.iloc[i]
    )
    img = gray(photo)
    assert img.shape == (6144, 8192)
    return img


def pairs(series, images, which=None):
    ps, points, frac, _ = geom(series)
    means = [mean_image(g) for g in images]
    records = []
    for i, im in enumerate(means):
        if which is not None and i not in which:
            continue
        if not i:
            a, b = mean_image(images[0, :2]), mean_image(images[0, 2:])
        else:
            a, b = means[0], im
        sums, field = measure(a, b, points, frac)
        records.append(
            pd.DataFrame(
                dict(
                    group=i + 1,
                    node=np.arange(len(points)) + 1,
                    layer=np.tile([1, 2, 3], 85),
                    frac=frac,
                    x=points[:, 0],
                    y=points[:, 1],
                    **field,
                )
            )
        )
        print(
            series,
            i + 1,
            "valid",
            sums["n_valid"],
            "e RMS",
            round(sums["exx_rms_pct"], 6),
            "uv RMS",
            round(sums["vector_rms_mm"], 6),
            flush=True,
        )
    return pd.concat(records, ignore_index=True)
