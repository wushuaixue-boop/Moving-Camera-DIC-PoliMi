"""Score the MATLAB rasters with the common Python DIC estimator.

Replay of the pose control (slides 6 and 12) and water comparison (slide 11).
Run MATLAB/run_rectification.m before this script. No images are downloaded.
"""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "Python" / "analysis"))
import dic


def track(folder, series, frozen=False):
    """Match MATLAB filenames, poses and grid to the DIC inputs before tracking."""
    meta = dic.read(folder / "grid.json")
    if (meta["width_px"], meta["height_px"]) != (2361, 601):
        raise ValueError(f"{folder} has the wrong grid size")
    if abs(meta["mm_per_pixel"] - dic.SCALE) > 1e-10:
        raise ValueError(f"{folder} has the wrong scale")

    expected = dic.geom(series)[0]
    manifest = dic.readcsv(folder / "manifest.csv").sort_values("filename")
    names = list(expected.filename)
    poses = [names[0]] * len(names) if frozen else names
    if list(manifest.filename) != names or list(manifest.pose_file) != poses:
        raise ValueError(f"{folder} has the wrong photographs or camera poses")

    # Match the order of the four-frame groups used by the original experiment.
    images = []
    for group in sorted(expected.group.unique()):
        frames = []
        for filename in expected.loc[expected.group == group, "filename"]:
            path = folder / Path(filename).with_suffix(".png")
            image = dic.gray(path)
            if image is None or image.shape != (601, 2361):
                raise ValueError(f"Missing or incomplete image: {path}")
            frames.append(image)
        if len(frames) != 4:
            raise ValueError(f"Group {group} must contain four photos")
        images.append(frames)
    return dic.pairs(series, np.asarray(images))


def unloaded(work):
    """Count surviving patches and estimate axial strain at valid gauges."""
    records = []
    for mode in ("Z", "Z_frozen"):
        points = track(work / mode, "Z", frozen=(mode == "Z_frozen"))
        for group, block in points.groupby("group"):
            strain = block.apparent_exx_pct.dropna().to_numpy()
            records.append(dict(
                pose="updated" if mode == "Z" else "frozen",
                group=group, accepted=int(block.accepted.sum()), total=len(block),
                gauges=len(strain), strain_rms_pct=dic.rms(strain),
            ))
    result = pd.DataFrame(records)
    # G1 is a repeatability check, so only G2 to G7 count as camera moves.
    totals = result[result.group > 1].groupby("pose").accepted.sum()
    print("G2 to G7, accepted patches out of 1530:", totals.to_dict())
    return result


def loaded(work, reference):
    """Compare the same three loaded views on matched material points."""
    matlab = track(work / "W", "W")
    opencv = dic.readcsv(reference)
    records = []
    for group, view in [(2, "front"), (3, "left"), (4, "right")]:
        a, b = [df[df.group == group].sort_values("node") for df in (opencv, matlab)]
        if len(a) != 255 or len(b) != 255 or not a.accepted.all() or not b.accepted.all():
            raise ValueError(f"{view} needs a new common mask before comparison")
        np.testing.assert_array_equal(a[["node", "x", "y"]], b[["node", "x", "y"]])
        np.testing.assert_allclose(a.frac, b.frac, rtol=0, atol=1e-12)
        # Both routes use the same end-band baseline and median at midspan.
        ca, cb = [dic.bend_metrics(df.v_mm.to_numpy(), df.frac.to_numpy())["center_bend_mm"]
                  for df in (a, b)]
        records.append(dict(view=view, matched=len(a), opencv_bend_mm=ca,
                            matlab_bend_mm=cb, matlab_minus_opencv_mm=cb-ca))
    result = pd.DataFrame(records)
    print(result.to_string(index=False))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=ROOT / "MATLAB" / "work",
                        help="Folder written by run_rectification")
    parser.add_argument("--reference", type=Path, default=dic.fields / "W_original.csv",
                        help="Original OpenCV water field, as stored or recomputed")
    args = parser.parse_args()
    unloaded(args.work).to_csv(args.work / "zero_control.csv", index=False)
    loaded(args.work, args.reference).to_csv(args.work / "water_comparison.csv", index=False)


if __name__ == "__main__":
    main()
