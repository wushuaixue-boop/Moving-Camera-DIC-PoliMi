"""Project Q1 front-face displacements onto the original gauge grid."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

root = Path(__file__).resolve().parent
data = root / "inputs"


def read(f):
    return json.loads((data / f).read_text(encoding="utf-8-sig"))


a, b, c = read("W_plane.json")["a_b_c"]
poses = pd.read_csv(data / "W_camera_poses.csv")
C = poses[["Cx", "Cy", "Cz"]].to_numpy().reshape(4, 4, 3)
g = read("W_grid.json")
s = g["mm_per_pixel"]
X0 = g["x_at_col1_mm"]
Y0 = g["y_at_row1_mm"]
roi = pd.read_csv(data / "W_roi.csv").values
views = ["front", "left", "right"]


def mat(v):
    return np.array(v).reshape(-1, 3)


f = pd.read_csv(root / "fields/W_original.csv").query("group==2")
frac = f.frac.to_numpy()[::3]
px, py = map(mat, [f.x, f.y])
X = X0 + px * s
Y = Y0 + py * s
phi = np.arctan(np.polyfit(roi[:, 0], np.mean(roi[:, 1:], axis=1), 1)[0])
L, MID, R = [
    (frac >= l) & (frac <= h) for l, h in [(0.05, 0.15), (0.45, 0.55), (0.85, 0.95)]
]


def geometry(x, y):
    # Map the observed visible span onto the reported 250 mm width.
    # Preserve absolute height spacing between tracks, locate midline from ROI.
    xm = (x - roi[0, 0]) / (roi[-1, 0] - roi[0, 0]) * 250
    h = 9.8 + (y - np.interp(x, roi[:, 0], np.mean(roi[:, 1:], axis=1))) * s * np.cos(
        phi
    )
    return np.clip(xm, 0.0, 250.0), np.clip(h, 0.0, 19.6)


def gauge(u):
    v = np.full_like(u, np.nan, dtype=float)
    for i in range(len(u)):
        q = px[:, 0] - px[i, 0]
        ok = np.abs(q) <= 80
        if ok.sum() >= 5 and np.ptp(q[ok]) >= 120 and q[ok].min() < 0 < q[ok].max():
            t = q[ok].astype(float) * s
            t -= t.mean()
            v[i, :] = 100 * (t @ u[ok]) / (t @ t)
    return v


def central(u):
    return np.median(gauge(u)[MID, :], axis=0)


def profile(v):
    z = np.median(v, axis=1)
    return (
        z
        - np.median(z[L])
        - (np.median(z[R]) - np.median(z[L]))
        * (frac - np.median(frac[L]))
        / (np.median(frac[R]) - np.median(frac[L]))
    )


def bend(v):
    return np.median(profile(v)[MID])


def parallax(x, y, delta, group):
    # For each camera centre project the spatial point back to the fitted plane
    # along its ray. Equivalent to pinhole projection then exact rectification.
    u = np.zeros_like(x)
    v = np.zeros_like(y)
    for cx, cy, cz in C[group]:
        mult = delta / (a * cx + b * cy + c - cz + delta)
        u += (cx - x) * mult / 4
        v += (cy - y) * mult / 4
    return u, v


def fit(path, fac=1.0, refit=True):
    z = np.load(path)
    f = RegularGridInterpolator(
        (z["x"], z["h"]), np.moveaxis(z["displ"][:, :, 0, :], 0, -1)
    )

    def calc(px, py):
        u, d, w = np.moveaxis(f(geometry(px, py)), -1, 0) * fac
        return u * np.cos(phi) - w * np.sin(phi), w * np.cos(phi) + u * np.sin(phi), d

    u, w, d = calc(px, py)
    xf = X + u
    yf = Y + w
    design = np.stack((xf, yf, np.ones_like(xf)), axis=-1).reshape(-1, 3)
    plane = np.linalg.lstsq(design, d.ravel(), rcond=None)[0] if refit else np.zeros(3)

    def shift(xx, yy):
        u, v, dd = calc(xx, yy)
        x = X0 + xx * s + u
        y = Y0 + yy * s + v
        return u, v, dd - (plane[0] * x + plane[1] * y + plane[2])

    return shift, json.loads(str(z["params"])), plane, d
