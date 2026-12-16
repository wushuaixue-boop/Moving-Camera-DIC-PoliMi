"""Slides 11 and 19. Measure center clearance from the eight frontal JPEGs.

Adapted from water_20261209_17/validation in the 847ecd80 experiment.
The edge detector is the original lower_edge.py function. We rectify in
memory and sample the fixed midpoint, as in center_clearance/center.py.
"""

import sys
from pathlib import Path

import cv2 as cv
import numpy as np

HERE = Path(__file__).resolve().parent
RECORDS = HERE / "records"
PHOTOS = HERE.parents[1] / "data" / "photo_water"
sys.path.insert(0, str(HERE.parent / "analysis"))
import dic


# Pixel coordinates on the fixed 2361 x 601 rectified grid. The endpoints establish
# the same span fractions as the face ROI used for material-point DIC.
LEFT, RIGHT = 104, 2184
XS = np.arange(LEFT + 40, RIGHT - 39, 4)
FRACTION = (XS - LEFT) / (RIGHT - LEFT)


def lower_edge(gray):
    # Track the bright foam-to-dark-background transition. The broad row
    # interval contains both the loaded and unloaded edges in all front views.
    # A continuous path suppresses bright/dark transitions around single dots.
    first, last = 238, 363
    im = cv.GaussianBlur(gray.astype(np.float32), (0, 0), sigmaX=5, sigmaY=1.5)
    strength = im[first-1:last, XS] - im[first+1:last+2, XS]
    transitions = np.array([-2, -1, 0, 1, 2])
    back = np.zeros_like(strength, dtype=np.int16)
    previous = strength[:, 0].copy()
    rows = np.arange(len(previous))
    for col in range(1, len(XS)):
        from_rows = rows[:, None] + transitions
        valid = (from_rows >= 0) & (from_rows < len(rows))
        score = previous[from_rows.clip(0, len(rows)-1)] - 3 * np.abs(transitions)
        score[~valid] = -np.inf
        best = np.argmax(score, axis=1)
        back[:, col] = from_rows[rows, best]
        previous = strength[:, col] + score[rows, best]
    path = np.zeros(len(XS), dtype=int)
    path[-1] = previous.argmax()
    for col in range(len(XS)-1, 0, -1):
        path[col-1] = back[path[col], col]
    if path.min() < 1 or path.max() >= len(rows)-1:
        raise ValueError("Selected contour touches the search boundary")
    # Subpixel maximum of the vertical edge response around the path.
    columns = np.arange(len(XS))
    lo, mid, hi = (strength[path+i, columns] for i in (-1, 0, 1))
    curvature = lo - 2*mid + hi
    delta = np.divide(0.5*(lo-hi), curvature, out=np.zeros_like(mid), where=curvature < -0.01)
    return first + path + np.clip(delta, -0.5, 0.5)


def front_contours(grid):
    """Return one mean 3D front-edge contour per state, in tag-2 millimeters."""
    rows, _, _, abc = dic.geom("W")
    poses = dic.poses("W")
    a, b, c = abc
    X, _, xyz = dic.plane_grid(a, b, intercept=c)
    if X.shape != (grid["height_px"], grid["width_px"]) or not np.isclose(
        dic.SCALE, grid["mm_per_pixel"]
    ):
        raise ValueError("This edge detector requires the original rectified grid")
    x = grid["x_at_col1_mm"] + XS * dic.SCALE
    contours = {"unloaded": [], "loaded": []}
    for i, row in rows.iterrows():
        if row["view"] != "front":
            continue
        photo = PHOTOS / row["filename"]
        gray = dic.gray(photo)
        if gray is None or gray.shape != (6144, 8192):
            raise ValueError(f"Expected an 8K image at {photo}")
        rectified = dic.remap(gray, xyz, poses[i], dic.K, dic.dist, X.shape)
        y = grid["y_at_row1_mm"] + lower_edge(rectified) * dic.SCALE
        contours[row["state"]].append(np.column_stack((x, y, a*x + b*y + c)))
    if any(len(frames) != 4 for frames in contours.values()):
        raise ValueError("Expected four frontal frames per state")
    return {state: np.mean(frames, axis=0) for state, frames in contours.items()}


def midpoint_gaps(contours, plane, tag_mm):
    """Return [unloaded, loaded] distances to the base at the same column."""
    normal = np.array(plane["unit_down_normal_xyz"])
    # The old plane was fitted on a 30 mm tag. Only its offset needs rescaling.
    offset = plane["offset_mm"] * tag_mm / plane["source_tag_edge_mm"]
    i = np.flatnonzero(FRACTION == 0.5).item()
    states = ("unloaded", "loaded")
    return np.array([offset - contours[s][i] @ normal for s in states])


def main():
    grid = dic.read(dic.inputs / "W_grid.json")
    hand = dic.read(RECORDS / "caliper.json")
    plane = dic.read(RECORDS / "base_plane.json")
    if hand["tag_outer_edge_mm"] != grid["tag_edge_mm"]:
        raise ValueError("Grid and caliper metadata disagree on the tag scale")
    gaps = midpoint_gaps(front_contours(grid), plane, grid["tag_edge_mm"])
    measured = hand["unloaded_mm"] - hand["loaded_mm"]
    optical = gaps[0] - gaps[1]
    difference = optical - measured
    print("Center clearance in mm, unloaded to loaded")
    print(f"Caliper {hand['unloaded_mm']:.2f} to {hand['loaded_mm']:.2f}, loss {measured:.2f}")
    print(f"Optical {gaps[0]:.3f} to {gaps[1]:.3f}, loss {optical:.3f}")
    print(f"Optical minus caliper {difference:+.3f} mm ({100*difference/measured:.2f}%)")
    ref = dic.read(RECORDS / "gap_reference.json")
    np.testing.assert_allclose(
        [*gaps, measured, optical],
        [ref["image_mm"]["unloaded"], ref["image_mm"]["loaded"],
         ref["manual_decrease_mm"], ref["image_decrease_mm"]],
        rtol=0, atol=1e-4,
    )


if __name__ == "__main__":
    main()
