"""Reconstruct selected slide numbers from the experiment tables.

No raw photos are required for these checks. Use replay.py to remeasure the images.
"""

import argparse
from itertools import combinations, product

import numpy as np
import pandas as pd
import dic
import projection
import rational
import replay

MODELS = ("original", "checker", "plus")
SOURCE = dic.fields


def field(series, method):
    """Keep (group,node) ordering explicit so two cameras compare the same points."""
    df = dic.readcsv(SOURCE / f"{series}_{method}.csv").sort_values(["group", "node"])
    assert df.accepted.all() and (df.groupby("group").size() == 255).all()
    return df


def comparison(method, keep=None):
    """Pool three pairs of views after removing windows with no estimate."""
    at_rest = field("Z", method).query("group >= 6").apparent_exx_pct.dropna()
    assert len(at_rest) == 486
    loaded = field("W", method).query("group >= 2")
    strain = loaded.apparent_exx_pct.to_numpy().reshape(3, 255)
    valid = np.isfinite(strain).all(axis=0)
    if keep is not None:
        valid &= keep
    differences = [a[valid] - b[valid] for a, b in combinations(strain, 2)]
    return int(valid.sum()), dic.rms(at_rest), dic.rms(differences)


def midspan():
    """Slides 9–10. Subtract the interpolated end motion before taking the median."""
    for group, df in field("W", "original").query("group > 1").groupby("group"):
        x = df.frac.to_numpy()
        v = df.v_mm.to_numpy()
        y = np.median(v.reshape(85, 3), axis=1)
        ends = [np.median(y[band]) for band in (projection.L, projection.R)]
        bend = dic.bend_metrics(v, x)["center_bend_mm"]
        print(
            "W",
            group,
            "ends, total centre, relative bend (mm)",
            np.round([*ends, np.median(y[projection.MID]), bend], 6),
        )


def radial_bins():
    """Slide 13. Project pixel residuals onto the same outward radial direction."""
    table = dic.readcsv(dic.inputs / "corners.csv")
    obs = table[["u_px_0", "v_px_0"]].to_numpy()
    ray = obs - dic.K[:2, 2]
    radius = np.linalg.norm(ray, axis=1)
    direction = ray / radius[:, None]
    error = table[
        ["projected_minus_observed_u_px", "projected_minus_observed_v_px"]
    ].to_numpy()
    blocks = rational.blocks()
    assert list(table.file.unique()) == list(blocks)
    M, d, poses, _ = rational.basefit(list(blocks.values()), True)
    fitted = np.vstack(
        [
            rational.points(b[0], p, M, d, "rational")
            for b, p in zip(blocks.values(), poses)
        ]
    )
    data = pd.DataFrame(
        dict(
            radius=radius,
            original=np.sum(error * direction, axis=1),
            rational=np.sum((fitted - obs) * direction, axis=1),
        )
    )
    data.to_csv(dic.out / "corner_residuals.csv", index=False)
    for low in (600, 1800):
        group = data[(radius >= low) & (radius < low + 300)]
        print(
            "Radial band (px)",
            low,
            low + 300,
            "mean baseline (px)",
            group.original.mean(),
        )


def model_table():
    """Slides 12–14, 16 and 17. Separate optical fit from unloaded and loaded tests."""
    alt = dic.read(dic.inputs / "candidate_models.json")
    scores = {
        "original": dic.conf["validation"]["models"]["radial3"]["rms_px"],
        "checker": replay.lens["cv_rms_px"],
        "poly": alt["poly"]["cv_rms_px"],
        "spline": alt["spline"]["cv_rms_px"],
    }
    tags = dic.readcsv(dic.inputs / "W_rational_poses.csv")
    print(
        "Water tag RMS (px)",
        dic.rms(tags.original_rms_px),
        dic.rms(tags.refitpose_rms_px),
    )
    for model in ("original", "poly", "checker", "spline", "plus"):
        count, rest, pairs = comparison(model)
        assert count == 243
        right = field("W", model).query(
            "group == 4 and layer == 1 and 0.45 <= frac <= 0.55"
        )
        print(
            model,
            "corner RMS px, unloaded RMS %, pair RMS pp, right upper %",
            scores.get(model, "n/a"),
            rest,
            pairs,
            right.apparent_exx_pct.median(),
        )
    before = comparison("original")[2]
    print("Reduction in pair RMS (%)", 100 * (1 - comparison("plus")[2] / before))


def patch_radii(series):
    """Slide 20. Evaluate each 53-pixel square's corners at all four camera poses."""
    poses, points, _, abc = replay.setup(series)
    base = dic.xyz(points, abc)[:, :2]
    maxima = []
    for group, records in field(series, "plus").groupby("group"):
        xy = base.copy()
        # Z is the nominal unloaded grid. For W include the observed loaded shift.
        if series == "W" and group > 1:
            xy += records[["u_mm", "v_mm"]].to_numpy()
        peak = np.zeros(255)
        for dx, dy in product((-dic.RADIUS, dic.RADIUS), repeat=2):
            pos = xy + dic.SCALE * np.array([dx, dy])
            xyz = np.c_[pos, pos @ abc[:2] + abc[2]]
            for _, row in poses[poses.group == group].iterrows():
                R, t = dic.Rt(row)
                q = xyz @ R.T + t
                peak = np.maximum(peak, np.linalg.norm(q[:, :2] / q[:, 2:], axis=1))
        maxima.append(peak)
    return np.stack(maxima)


def tail_check():
    """Exclude the whole strain window if any input patch crosses the cutoff."""
    training = patch_radii("Z")[:5].max()
    loaded = patch_radii("W")
    worst = loaded.max(axis=0)
    print("Maximum radius, Z1–5 and W4", training, loaded[3].max())
    points = dic.geom("W")[1]
    same_layer = np.equal.outer(np.arange(255) % 3, np.arange(255) % 3)
    neighbours = same_layer & (
        np.abs(np.subtract.outer(points[:, 0], points[:, 0])) <= 80
    )
    for cutoff, expected in ((0.49, 234), (0.48, 231)):
        keep = ~neighbours[:, worst > cutoff].any(axis=1)
        values = [comparison(m, keep) for m in MODELS]
        assert all(v[0] == expected for v in values)
        rates = [v[2] for v in values]
        print(
            "r limit, patches removed, gauges kept, RMS (pp), reduction (%)",
            cutoff,
            (worst > cutoff).sum(),
            values[0][0],
            rates,
            100 * (1 - rates[2] / rates[0]),
        )


def projected_bend(name, E=7.0):
    """Approximate the linear stiffness sweep using the saved 7 MPa solution."""
    shift, _, _, _ = projection.fit(dic.inputs / name, fac=7.0 / E)
    u, w, depth = shift(projection.px, projection.py)
    _, dv = projection.parallax(projection.X + u, projection.Y + w, depth, 1)
    return projection.bend(w + dv)


def mechanical_checks():
    """Slides 15, 16, 21 and 22. Use the same end-band definition for both fields."""
    for method in MODELS:
        w = field("W", method)
        bend = [
            dic.bend_metrics(df.v_mm.to_numpy(), df.frac.to_numpy())["center_bend_mm"]
            for _, df in w.query("group >= 2").groupby("group")
        ]
        print(method, "loaded (mm)", bend, "spread (mm)", np.ptp(bend))
        z = field("Z", method)
        for group, df in z.query("group >= 6").groupby("group"):
            b = dic.bend_metrics(df.v_mm.to_numpy(), df.frac.to_numpy())[
                "center_bend_mm"
            ]
            print(method, "unloaded G", group, "bend (mm)", b)
    nominal = projected_bend("main_base.npz")
    fine = projected_bend("fine_base.npz")
    print("Front FEM nominal / fine / difference (mm)", nominal, fine, fine - nominal)
    print(
        "Predicted bend (mm) at 6, 7, 8 MPa",
        [projected_bend("main_base.npz", E) for E in (6, 7, 8)],
    )
    print(
        "Equivalent E, simple inverse estimate (MPa)",
        7 * nominal / np.array([max(bend), min(bend)]),
    )
    print(
        "Apparent strain for an illustrative 0.5 mm depth increase at 330 mm (%)",
        100 * (330 / 330.5 - 1),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--replay",
        action="store_true",
        help="Check all regenerated fields including the two candidate lens models",
    )
    if parser.parse_args().replay:
        SOURCE = dic.out
        for model in (*MODELS, "poly", "spline"):
            for series in "ZW":
                a = field(series, model)
                b = dic.readcsv(dic.fields / f"{series}_{model}.csv")
                cols = ["u_mm", "v_mm", "apparent_exx_pct"]
                np.testing.assert_array_equal(
                    a[["group", "node"]], b[["group", "node"]]
                )
                np.testing.assert_allclose(
                    a[cols], b[cols], atol=0.002, rtol=0, equal_nan=True
                )
        print("Checked all ten displacement and strain tables against the saved runs.")
    midspan()
    radial_bins()
    model_table()
    tail_check()
    mechanical_checks()
