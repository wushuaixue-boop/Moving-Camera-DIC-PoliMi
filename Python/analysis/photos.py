"""Resolve, hash-check and optionally fetch only the 44 required JPEGs."""

import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen


def resolve():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source", type=Path, help="Checkout containing photo_zero/ and photo_water/"
    )
    parser.add_argument(
        "--fetch",
        action="store_true",
        help="Download missing files from the pinned GitHub commit",
    )
    args = parser.parse_args()
    base = Path(__file__).resolve().parent
    remote = "https://raw.githubusercontent.com/Mengduo-Z/vision-3d-camera-calibration/847ecd80cf21a98f2e7f59adf0527b0d315c6650/"
    src = (
        args.source
        if args.source
        else next(
            (
                p
                for p in (base.parents[1] / "data", base / "images", *base.parents)
                if (p / "photo_zero").is_dir() and (p / "photo_water").is_dir()
            ),
            base / "images",
        )
    )
    manifest = json.loads((base / "inputs/photos.json").read_text(encoding="utf-8"))
    for name, info in manifest.items():
        path = src / name
        if not path.is_file():
            if not args.fetch:
                raise FileNotFoundError(
                    f"{name} missing. Pass --source PATH or --fetch."
                )
            if src.resolve() != (base / "images").resolve():
                raise RuntimeError(
                    "Will not add files to an existing checkout. Use --source images --fetch."
                )
            with urlopen(remote + name, timeout=120) as response:
                data = response.read()
        else:
            data = path.read_bytes()
        oid = hashlib.sha1(f"blob {len(data)}".encode() + bytes([0]) + data).hexdigest()
        if oid != info["sha"] or len(data) != info["size"]:
            raise ValueError(
                f"{name} differs from pinned input. Use --source images --fetch in a fresh copy."
            )
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as file:
                file.write(data)
    print("Verified", len(manifest), "photographs")
    return src
