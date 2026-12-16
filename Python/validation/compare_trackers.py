"""Slides 11 and 12. Read archived Sandia DICe fields and compare trackers.

Reduced from DICe_results_28p7/compare.py and verify_fields.py (847ecd80).
Use the same strain window as Python/analysis/dic.py on both displacements.
No solver is launched. The MATLAB comparison uses its historical table.
"""

import argparse
import csv
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RECORDS = HERE / "records"
sys.path.insert(0, str(HERE.parent / "analysis"))
import dic

LOADED = {"water_front": 2, "water_left": 3, "water_right": 4}


def custom_field(case):
    """Read the exact custom-DIC displacement field used for each comparison."""
    if case in LOADED:
        fields = dic.readcsv(dic.fields / "W_original.csv")
        rows = fields[fields["group"] == LOADED[case]].sort_values("node")
    else:
        # The historical zero controls differ slightly from the later replay.
        rows = dic.readcsv(RECORDS / f"{case}_custom.csv").rename(columns={"fraction": "frac"})
    if not np.array_equal(rows["layer"], np.tile([1, 2, 3], 85)):
        raise ValueError(f"{case}: expected three layers per column")
    xy = rows[["x", "y"]].to_numpy(dtype=int)
    uv = rows[["u_mm", "v_mm"]].to_numpy(dtype=float)
    return xy, rows["frac"].to_numpy(), uv


def dice_field(case, xy):
    """Match DICe records by reference (x,y) in pixels and convert (u,v) to mm."""
    lines = (RECORDS / f"{case}_DICe.txt").read_text(encoding="utf-8-sig").splitlines()
    if not any("Subset size: 53" in s for s in lines):
        raise ValueError(f"{case}: wrong DICe subset size")
    header = next(i for i, s in enumerate(lines) if "COORDINATE_X" in s)
    fields = np.genfromtxt(lines[header:], names=True, ndmin=1)
    pairs = {}
    for pt in fields:
        key = (pt["COORDINATE_X"], pt["COORDINATE_Y"])
        if key in pairs or not np.isfinite(pt["SIGMA"]) or pt["SIGMA"] < 0:
            raise ValueError(f"{case}: repeated or failed match at {key}")
        pairs[key] = (pt["DISPLACEMENT_X"], pt["DISPLACEMENT_Y"])
    if set(pairs) != set(map(tuple, xy)) or len(pairs) != 255:
        raise ValueError(f"{case}: DICe and custom patch grids differ")
    return np.array([pairs[tuple(point)] for point in xy]) * dic.SCALE


def metrics(xy, frac, uv):
    """Return the bend curve, central bend, upper-center strain, and face RMS."""
    if not np.isfinite(uv).all():
        raise ValueError("These five archived cases should have 255 valid patches")
    u, v = uv.T
    pos = frac[::3]
    height = np.median(v.reshape(85, 3), axis=1)
    left = (pos >= 0.05) & (pos <= 0.15)
    right = (pos >= 0.85) & (pos <= 0.95)
    center = (pos >= 0.45) & (pos <= 0.55)
    xl, xr = np.median(pos[left]), np.median(pos[right])
    vl, vr = np.median(height[left]), np.median(height[right])
    bend = height - (vl + (vr - vl) * (pos - xl) / (xr - xl))

    strain = dic.axial_strain(u, xy, np.ones(len(xy), bool))
    valid = np.isfinite(strain)
    if valid.sum() != 243:
        raise ValueError("Expected 243 supported strain positions")
    return bend, np.median(bend[center]), np.median(strain[::3][center]), dic.rms(strain[valid])


def check_rectifiers(loaded_bends):
    """Compare archived MATLAB and OpenCV results for the same three image pairs."""
    table = dic.readcsv(RECORDS / "rectifier_reference.csv").set_index("comparison")
    differences = []
    for case, bend in loaded_bends.items():
        view = case.removeprefix("water_")
        row = table.loc[f"{view}_loaded_minus_front_unloaded"]
        np.testing.assert_allclose(bend, row.python_center_bend_mm, rtol=0, atol=1e-8)
        delta = row.matlab_center_bend_mm - bend
        np.testing.assert_allclose(delta, row.delta_center_bend_mm, rtol=0, atol=1e-8)
        differences.append(abs(delta))
    print(f"Maximum absolute MATLAB/OpenCV center bend difference {max(differences):.10f} mm")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profiles", type=Path, help="Optional new CSV for the slide 11 curves")
    args = parser.parse_args()
    ref = dic.readcsv(RECORDS / "tracker_reference.csv").set_index("case")
    loaded_bends, curves = {}, []
    print("Loaded views: center bend (custom vs DICe), profile RMSE, upper-center strain")
    for case in [*LOADED, "zero_g1", "zero_g3"]:
        xy, frac, uv = custom_field(case)
        first = metrics(xy, frac, uv)
        second = metrics(xy, frac, dice_field(case, xy))
        rmse = dic.rms(second[0] - first[0])
        row = ref.loc[case]
        np.testing.assert_allclose(
            [first[1], second[1], first[2], second[2], first[3], second[3], rmse],
            [row.custom_bend_mm, row.dice_bend_mm, row.custom_top_exx_pct,
             row.dice_top_exx_pct, row.custom_exx_rms_pct, row.dice_exx_rms_pct,
             row.bend_profile_rmse_mm], rtol=0, atol=1e-8,
        )
        if case in LOADED:
            loaded_bends[case] = first[1]
            print(f"{case}: {first[1]:.6f} vs {second[1]:.6f} mm, RMSE {rmse:.6f} mm, "
                  f"{first[2]:+.4f}% vs {second[2]:+.4f}%")
            for x, a, b in zip(frac[::3], first[0], second[0]):
                curves.append((case, 100*x, a, b, b-a))
        else:
            print(f"{case}: unloaded face RMS {first[3]:.6f}% vs {second[3]:.6f}%")
    delta = max(abs(ref.loc[c].dice_bend_mm - b) for c, b in loaded_bends.items())
    print(f"Maximum absolute DICe/custom center bend difference {delta:.9f} mm")
    check_rectifiers(loaded_bends)
    if args.profiles:
        with args.profiles.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["case", "position_pct", "custom_bend_mm", "dice_bend_mm", "delta_mm"])
            writer.writerows(curves)


if __name__ == "__main__":
    main()

