"""Plot measured data behind slides 13 and 14, without PowerPoint formatting."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.interpolate import CubicSpline
import numpy as np
import pandas as pd
import dic
import slide_checks as checks


def diagnostics():
    """Compare corner residuals, the additional correction and reserved views."""
    checks.radial_bins()
    errors = dic.readcsv(dic.out / "corner_residuals.csv")
    intervals = np.arange(0, 4801, 300)
    means = errors.groupby(
        pd.cut(errors.radius, intervals, right=False), observed=True
    ).mean()
    fig, ax = plt.subplots(1, 3, figsize=(14, 4), layout="constrained")
    for key, label in (("original", "8K"), ("rational", "Method A")):
        ax[0].plot(means.radius, means[key], ".-", label=label)
    ax[0].set(
        xlabel="Radius from 8K principal point (px)", ylabel="Mean radial residual (px)"
    )
    ax[0].legend()
    cfg = dic.read(dic.inputs / "rational_spline.json")
    r = np.linspace(0, 0.6, 400)
    ax[1].plot(r, CubicSpline(cfg["knots"], cfg["coeff"], bc_type="natural")(r))
    ax[1].axvspan(0.4911, 0.6, alpha=0.1, color="gray")
    ax[1].set(xlabel="Normalised radius", ylabel="Correction (equivalent px)")
    for i, method in enumerate(checks.MODELS):
        z = checks.field("Z", method)
        values = [
            dic.rms(z.loc[z.group == k, "apparent_exx_pct"].dropna()) for k in (6, 7)
        ]
        ax[2].bar(
            np.arange(2) + 0.25 * (i - 1), values, width=0.23, label=("8K", "A", "B")[i]
        )
    ax[2].set_xticks([0, 1], ["G6", "G7"])
    ax[2].set_ylabel("Apparent axial strain RMS (%)")
    ax[2].legend()
    fig.savefig(dic.out / "slide13.png", dpi=150)
    plt.close(fig)


def maps():
    """Compare each view with the model projected at the matching gauge positions."""
    table = dic.readcsv(dic.root / "results/profiles.csv")
    colors = [
        "#093b75",
        "#3978ac",
        "#a3ccdd",
        "#f8f8f3",
        "#f4bd97",
        "#cb573e",
        "#862344",
    ]
    cmap = LinearSegmentedColormap.from_list("strain", colors)
    cmap.set_bad("#cad2db")
    fig, axs = plt.subplots(3, 4, figsize=(13, 4.6), layout="constrained")
    for i, view in enumerate(("front", "left", "right")):
        for j, key in enumerate(("original", "checker", "plus", "plus")):
            ax = axs[i, j]
            df = table[(table.model == key) & (table.view == view)].sort_values("node")
            centres = 100 * df.frac.values[::3]
            edges = np.r_[
                centres[0] - (centres[1] - centres[0]) / 2,
                (centres[:-1] + centres[1:]) / 2,
                centres[-1] + (centres[-1] - centres[-2]) / 2,
            ]
            field = df["fem_pct" if j == 3 else "dic_pct"].to_numpy().reshape(85, 3).T
            assert np.isfinite(field).sum() == 243
            graphic = ax.pcolormesh(
                edges, np.arange(4), field, cmap=cmap, vmin=-1.8, vmax=1.8
            )
            ax.set(
                ylim=(3, 0),
                xlim=(0, 100),
                yticks=[],
                xticks=[0, 50, 100] if i == 2 else [],
            )
            if j == 0:
                ax.set_ylabel(view.capitalize())
            if i == 0:
                ax.set_title(("8K", "Method A", "Method B", "FEM prediction")[j])
    fig.colorbar(
        graphic, ax=axs, location="bottom", fraction=0.08, label="Axial strain (%)"
    )
    fig.supxlabel("Position along the board (%)")
    fig.savefig(dic.out / "slide14.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    diagnostics()
    maps()
