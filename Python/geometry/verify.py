"""Read the tables behind slides 3–6, 18 and 23. This review script does no fitting."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def read_rows(file, count):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != count:
        raise ValueError(f"{file}: expected {count} rows, found {len(rows)}")
    return rows


def rms(rows, column):
    # Each entry summarizes an equal number of corners, so its square has equal weight.
    return np.sqrt(np.mean([float(r[column]) ** 2 for r in rows]))


def camera_groups(rows):
    # Reconstruct the camera center in tag 2 coordinates for each exposure.
    poses = []
    for r in rows:
        rotation = np.array([[float(r[f"R{i}{j}"]) for j in (1, 2, 3)] for i in (1, 2, 3)])
        translation = np.array([float(r[c]) for c in ("tx", "ty", "tz")])
        center = -rotation.T @ translation
        np.testing.assert_allclose(center, [float(r[c]) for c in ("Cx", "Cy", "Cz")], atol=1e-6)
        yaw = np.degrees(np.arctan2(rotation[2, 0], rotation[2, 2]))
        poses.append([*center, yaw])
    # Each group comprises four consecutive photos of the same view.
    np.testing.assert_array_equal([int(r["group"]) for r in rows], np.arange(len(rows)) // 4 + 1)
    return np.array(poses).reshape(-1, 4, 4).mean(axis=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuilt", type=Path, help="Use a complete rerun in this folder.")
    folder = parser.parse_args().rebuilt
    saved = HERE.parent / "analysis/inputs"
    checker = folder / "checker" if folder else saved
    z = folder / "zero" if folder else saved
    w = folder / "water/pose" if folder else saved
    ref = HERE / "reference"
    cal = json.loads((checker / "calibration.json").read_text(encoding="utf-8"))
    corners = read_rows(checker / "corners.csv", 1296)
    held = cal["validation"]["models"][cal["model"]]["rms_px"]
    print(f"3   {cal['model']}, fit {rms(corners, 'error_px'):.3f} px, held out {held:.3f} px")
    cad = read_rows(ref / "camera_poses_cad_28p70mm.csv", 7)
    print("4   CAD tags in G1 through G7", [r["used_tags"] for r in cad])
    poses = read_rows(z / ("camera_poses.csv" if folder else "Z_camera_poses.csv"), 28)
    withheld = read_rows(z / "heldout_tag_rms.csv" if folder else ref / "Z_heldout_tag_rms.csv", 112)
    print(f"5   Fit {rms(poses, 'reprojection_rms_px'):.2f} px, fourth tag {rms(withheld, 'rms_px'):.2f} px")
    zero = camera_groups(poses)
    print(f"6   Distance G1 to G3 {np.linalg.norm(zero[2, :3] - zero[0, :3]):.1f} mm")
    bottle = read_rows(w / ("camera_poses.csv" if folder else "W_camera_poses.csv"), 16)
    print("18  X, Y, Z (mm), yaw (degrees), in group order")
    print(np.array2string(camera_groups(bottle), formatter={"float_kind": lambda x: f"{x:8.2f}"}))
    plane = json.loads((w / ("plane.json" if folder else "W_plane.json")).read_text(encoding="utf-8"))
    print(f"    Left {plane['front_left_tracks']}, right {plane['front_right_tracks']}, "
          f"depth RMS {plane['depth_residual_rms_mm']:.3f} mm")
    old = json.loads((HERE / "inputs/4k/calibration.json").read_text(encoding="utf-8"))
    print(f"23  Corner coverage {old['corner_hull_area_fraction']:.2%} and {cal['corner_hull_area_fraction']:.2%}")
    tests = read_rows(w / "intrinsics_comparison.csv" if folder else ref / "W_intrinsics_comparison.csv", 10)
    for r in tests:
        if r["view"] == "all":
            print(f"    {r['calibration']} held-out tag {float(r['heldout_group_tag_rms_px']):.2f} px")


if __name__ == "__main__":
    main()
