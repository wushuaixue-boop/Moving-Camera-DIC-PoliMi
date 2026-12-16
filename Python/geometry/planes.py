"""Re-estimate both foam planes from photos with the original camera poses held fixed."""
import argparse
import csv
import json
from pathlib import Path

import cv2 as cv
import numpy as np

import estimate_geometry as zero
import rectify as water


def read_poses(series, photo_folder):
    """Read each archived rotation R and translation t. Plane solvers expect Rodrigues vectors."""
    files, poses = [], []
    with (water.INPUTS / f"{series}_camera_poses.csv").open(encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            rotation = np.array([[float(row[f"R{i}{j}"]) for j in (1, 2, 3)] for i in (1, 2, 3)])
            rvec = cv.Rodrigues(rotation)[0].ravel()
            translation = [float(row[key]) for key in ("tx", "ty", "tz")]
            files.append(water.PHOTOS / photo_folder / row["filename"])
            poses.append(np.r_[rvec, translation])
    return files, np.array(poses)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=water.HERE / "work/fixed_poses")
    folder = parser.parse_args().out
    for series in ("W", "Z"):
        (folder / series).mkdir(parents=True, exist_ok=True)
    cv.setNumThreads(3)
    cv.setRNGSeed(0)
    cal = json.loads((water.INPUTS / "calibration.json").read_text(encoding="utf-8"))
    K, distortion = np.array(cal["K"]), np.array(cal["distortion"])
    files, poses = read_poses("W", "photo_water")
    coefficients, stats = water.estimate_plane(files, poses, K, distortion, folder / "W")
    water.save_json(folder / "W/plane.json", {"a_b_c": coefficients.tolist(), **stats})
    print("Water left and right matches", stats["front_left_tracks"], stats["front_right_tracks"])
    print("Water depth RMS (mm)", stats["depth_residual_rms_mm"])
    files, poses = read_poses("Z", "photo_zero")
    zero.describe_groups(files)
    zero.estimate_plane(files, poses, K, distortion, folder / "Z")


if __name__ == "__main__":
    main()
