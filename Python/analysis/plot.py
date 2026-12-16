"""Draw the comparative field figure from the release tables."""

from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

root = Path(__file__).resolve().parent
f = pd.read_csv(root / "results/profiles.csv")
scores = pd.read_csv(root / "results/cross_view.csv").set_index("model")
navy = "#16324b"
colors = ["#24569e", "#00786b", "#d25c15"]
labels = ["Front", "Left", "Right"]
styles = ["solid", "dashed", "dashdot"]
plt.rcParams.update(
    {
        "font.size": 11,
        "axes.edgecolor": "#c3d4db",
        "text.color": navy,
        "xtick.color": navy,
        "ytick.color": navy,
        "axes.labelcolor": navy,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)
fig = plt.figure(figsize=(14, 7.8))
fig.text(
    0.06,
    0.945,
    "Apparent axial strain under the same bottle load",
    weight="bold",
    fontsize=20,
)
fig.text(
    0.06,
    0.897,
    "Each line tracks the same row of speckles along the visible face. The shaded band marks the central 10%.",
    fontsize=12,
)
legend = [
    Line2D([0], [0], label=l, color=c, linestyle=s, lw=2)
    for l, c, s in zip(labels, colors, styles)
]
legend.append(
    Line2D(
        [0], [0], label="FEM (front projection)", color=navy, lw=1.6, linestyle="dotted"
    )
)
fig.legend(
    handles=legend,
    loc="upper right",
    bbox_to_anchor=(0.98, 0.988),
    frameon=False,
    ncol=2,
    fontsize=10,
)
gs = fig.add_gridspec(
    3, 3, left=0.088, right=0.975, bottom=0.158, top=0.778, hspace=0.17, wspace=0.115
)
for j, (key, title) in enumerate(
    zip(
        ["original", "checker", "plus"],
        [
            "Original calibration",
            "Rational calibration",
            "Rational + speckle correction",
        ],
    )
):
    for i, label in enumerate(["Upper", "Middle", "Lower"]):
        ax = fig.add_subplot(gs[i, j])
        a = f[(f.model == key) & (f.layer == i + 1)]
        ax.axvspan(45, 55, color="#657c9b", alpha=0.1)
        ax.axhline(0, color="#9fb1bf", lw=0.8)
        for k, v in enumerate(["front", "left", "right"]):
            z = a[a.view == v]
            ax.plot(100 * z.frac, z.dic_pct, color=colors[k], ls=styles[k], lw=1.8)
            if k == 0:
                ax.plot(100 * z.frac, z.fem_pct, color=navy, ls="dotted", lw=1.7)
            assert z.dic_pct.dropna().between(-1.85, 0.99).all()
        ax.set(
            xlim=(0, 100),
            ylim=(-1.85, 1.0),
            xticks=[0, 25, 50, 75, 100],
            yticks=[-1.5, -1, -0.5, 0, 0.5, 1.0],
        )
        ax.grid(axis="y", color="#d8e2eb", lw=0.7)
        ax.set_axisbelow(True)
        if i < 2:
            ax.tick_params(labelbottom=False)
        if j:
            ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel(label + " strain (%)")
        if not i:
            ax.set_title(title, fontsize=13.5, color=navy, fontweight="bold", pad=10)
        if i == 2:
            ax.set_xlabel("Position along face (%)")
        if i == 0:
            ax.text(
                2.2,
                -1.72,
                f"Three-pair RMS  {scores.loc[key, 'all_pairs_pp']:.3f} pp",
                ha="left",
                size=10,
                color=navy,
            )
fig.text(
    0.065,
    0.037,
    "The three-pair RMS pools 243 strain gauges per view pair across all three rows. One pp is one percentage point of strain.",
    fontsize=11,
)
(root / "recomputed").mkdir(exist_ok=True)
fig.savefig(root / "recomputed/loaded_fields.png", dpi=150)
