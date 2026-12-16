"""Check the nominal FEM and compare every measured and projected strain gauge."""

import argparse
import json
from pathlib import Path

import cv2
import numpy as np
import pandas as pd

import projection as fe

here = Path(__file__).resolve().parent
M = here / "inputs/main_base.npz"
pub = here / "results"
check = here / "recomputed"
check.mkdir(exist_ok=True)
data = here / "fields"
models = ["original", "checker", "plus"]
v = np.load(M, allow_pickle=False)
p = json.loads(str(v["params"]))
assert (
    p["nodes"] == 18207
    and p["nelem"] == 15000
    and p["E"] == 7.0
    and p["load_N"] == 9.52
)
assert abs((v["R"] - v["R0"]).sum() - p["load_N"]) < 1.0e-6
cams = (
    pd.read_csv(here / "inputs/W_rational_poses.csv")
    .query("model=='rational'")
    .reset_index(drop=True)
)
assert np.array_equal(fe.poses.filename.values, cams.filename.values)
C_orig = fe.C.copy()
C_rat = np.array(
    [
        -cv2.Rodrigues(rt[:3])[0].T @ rt[3:]
        for rt in cams[["rx", "ry", "rz", "tx", "ty", "tz"]].to_numpy()
    ]
).reshape(4, 4, 3)


def pred(factor, C):
    fe.C = C
    try:
        shift, pars, plane, raw = fe.fit(M, fac=factor)
        u, w, d = shift(fe.px, fe.py)
        pairs = []
        for i in [1, 2, 3]:
            du, dv = fe.parallax(fe.X + u, fe.Y + w, d, i)
            pairs.append((fe.gauge(u + du), fe.profile(w + dv)))
        return pairs
    finally:
        fe.C = C_orig


def rms(x):
    return np.sqrt(np.nanmean(np.square(x)))


def corr(a, b):
    v = np.isfinite(a + b)
    return np.corrcoef(a[v], b[v])[0, 1]


def collect():
    ref = pred(1.0, C_orig)
    revised = pred(1.0, C_rat)
    rows = []
    curves = []
    pooled = []
    for key in models:
        sim = ref if key == "original" else revised
        df = pd.read_csv(data / ("W_" + key + ".csv"))
        errors = []
        dy = []
        diff = []
        ae = []
        be = []
        for g, (view, (e, y)) in enumerate(zip(fe.views, sim), 2):
            t = df[df.group == g].sort_values("node")
            assert len(t) == 255 and t.accepted.all()
            assert np.array_equal(t.x, fe.px.ravel()) and np.array_equal(
                t.y, fe.py.ravel()
            )
            assert np.allclose(t.frac.values.reshape(85, 3), fe.frac[:, None])
            assert np.array_equal(np.tile([1, 2, 3], 85), t.layer)
            obs = fe.mat(t.apparent_exx_pct)
            assert np.allclose(
                obs, fe.gauge(fe.mat(t.u_mm)), equal_nan=True, atol=1.0e-9
            )
            assert np.isfinite(e).sum() == 243 and np.array_equal(
                np.isnan(e), np.isnan(obs)
            )
            h = fe.profile(fe.mat(t.v_mm))
            u = np.median(h[fe.MID])
            v = np.median(y[fe.MID])
            e0 = np.median(e[fe.MID], axis=0)
            e1 = np.median(obs[fe.MID], axis=0)

            info = dict(
                model=key,
                view=view,
                fem_bend_mm=v,
                dic_bend_mm=u,
                diff_mm=u - v,
                diff_vs_fem_pct=100 * (u - v) / v,
                bend_profile_rms_mm=rms(h - y),
                field_rms_pp=rms(obs - e),
                field_corr=corr(obs, e),
                field_bias_pp=np.nanmean(obs - e),
            )
            for i, label in enumerate(["upper", "middle", "lower"]):
                info.update(
                    {
                        label + "_fem_pct": e0[i],
                        label + "_dic_pct": e1[i],
                        label + "_diff_pp": e1[i] - e0[i],
                        label + "_field_rms_pp": rms(obs[:, i] - e[:, i]),
                    }
                )

            def thickness(t):
                return np.median((t[:, 2] - t[:, 0])[fe.MID])

            info.update(
                fem_bottom_minus_top_pp=thickness(e),
                dic_bottom_minus_top_pp=thickness(obs),
                gap_change_pct=100 * (thickness(obs) / thickness(e) - 1),
            )
            rows.append(info)
            curves.append(
                pd.DataFrame(
                    dict(
                        model=key,
                        view=view,
                        frac=t.frac.values,
                        node=t.node.values,
                        layer=t.layer.values,
                        fem_pct=e.ravel(),
                        dic_pct=obs.ravel(),
                        diff_pp=(obs - e).ravel(),
                        fem_bend_mm=np.repeat(y, 3),
                        dic_bend_mm=np.repeat(h, 3),
                    )
                )
            )
            errors.append(obs - e)
            dy.append(h - y)
            diff.append(u - v)
            ae.append(obs)
            be.append(e)
        assert np.isfinite(errors).sum() == 729
        pooled.append(
            dict(
                model=key,
                rmse_pp=rms(errors),
                mae_pp=np.nanmean(np.abs(errors)),
                bias_pp=np.nanmean(errors),
                corr=corr(np.asarray(ae), np.asarray(be)),
                bend_mean_abs_mm=np.mean(abs(np.array(diff))),
                profile_rms_mm=rms(dy),
                middle_bias_pp=np.median(
                    np.mean(np.asarray(errors)[:, fe.MID, :], axis=2)
                ),
            )
        )
    return {
        "fem_by_view": pd.DataFrame(rows),
        "fem_pooled": pd.DataFrame(pooled),
        "profiles": pd.concat(curves, ignore_index=True),
    }


def metrics():
    rows = []
    for model in models:
        f = (
            pd.read_csv(data / f"W_{model}.csv")
            .query("group>=2")
            .sort_values(["group", "node"])
        )
        z = (
            pd.read_csv(data / f"Z_{model}.csv")
            .query("group>=6")
            .sort_values(["group", "node"])
        )
        assert len(f) == 3 * 255 and len(z) == 2 * 255
        assert np.isfinite(z.apparent_exx_pct).sum() == 486
        e = f.apparent_exx_pct.to_numpy().reshape(3, 85, 3)
        uv = f[["u_mm", "v_mm"]].to_numpy().reshape(3, 255, 2)
        de = np.stack([e[1] - e[0], e[2] - e[0], e[2] - e[1]])
        duv = np.stack([uv[1] - uv[0], uv[2] - uv[0], uv[2] - uv[1]])
        valid = de[np.isfinite(de)]
        assert valid.size == 729 and np.isfinite(duv).all()
        row = {"model": model, "unloaded_g67_pct": rms(z.apparent_exx_pct)}
        for j, k in enumerate(["left_front", "right_front", "right_left"]):
            row[k + "_pp"] = rms(de[j])
            row[k + "_mm"] = rms(np.linalg.norm(duv[j], axis=-1))
        row.update(
            all_pairs_pp=rms(valid),
            all_pairs_mm=rms(np.linalg.norm(duv, axis=-1)),
            upper_all_pp=rms(de[:, :, 0]),
            middle_all_pp=rms(de[:, :, 1]),
            lower_all_pp=rms(de[:, :, 2]),
            p95_abs_pp=np.percentile(abs(valid), 95),
            max_abs_pp=np.max(abs(valid)),
            within_02pp=int((abs(valid) <= 0.2).sum()),
        )
        rows.append(row)
    summary = pd.DataFrame(rows)
    x, y = [summary.iloc[i] for i in [1, 2]]
    keys = [
        "left_front_pp",
        "right_front_pp",
        "right_left_pp",
        "all_pairs_pp",
        "upper_all_pp",
        "middle_all_pp",
        "lower_all_pp",
        "unloaded_g67_pct",
        "p95_abs_pp",
        "max_abs_pp",
    ]
    paired = pd.DataFrame(
        [
            dict(
                metric=k,
                checker=x[k],
                checker_plus_speckle=y[k],
                reduction_pct=100 * (1 - y[k] / x[k]),
            )
            for k in keys
        ]
    )
    return {"cross_view": summary, "paired_change": paired}


def check_tables(tables, replay=False):
    for k, t in tables.items():
        t.to_csv(check / (k + ".csv"), index=False)
        old = pd.read_csv(pub / (k + ".csv"))
        pd.testing.assert_frame_equal(
            t, old, rtol=0.001 if replay else 1.0e-7, atol=0.005 if replay else 1.0e-8
        )
    print(
        tables["cross_view"][
            ["model", "unloaded_g67_pct", "all_pairs_pp", "all_pairs_mm"]
        ]
        .round(6)
        .to_string(index=False)
    )
    print(
        tables["fem_pooled"][["model", "rmse_pp", "profile_rms_mm"]]
        .round(6)
        .to_string(index=False)
    )
    print("Verified all five tables.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--replay", action="store_true", help="Use regenerated JPEG measurements"
    )
    args = parser.parse_args()
    if args.replay:
        data = check
    check_tables({**metrics(), **collect()}, args.replay)
