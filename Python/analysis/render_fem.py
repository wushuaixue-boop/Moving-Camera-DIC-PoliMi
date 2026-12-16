"""Render the signed vertical displacement of the nominal 3D experiment.

Usage: python render_fem.py [inputs/main_base.npz] [-o fem3d.png]
Requires NumPy, SciPy and Matplotlib. The default input is inputs/main_base.npz. No file other than the requested figure is written.
The finite element solver uses x along the span, d rearward and h downward.
"""

import argparse
import json
from pathlib import Path

import matplotlib
import numpy as np
from scipy.interpolate import RegularGridInterpolator

matplotlib.use("Agg")
import matplotlib.collections as collections
import matplotlib.colors as colors
import matplotlib.font_manager as fonts
import matplotlib.pyplot as plt
import matplotlib.tri as tri

HERE = Path(__file__).resolve().parent


def find_default():
    return HERE / "inputs/main_base.npz"


def render(path, output):
    z = np.load(path, allow_pickle=False)
    par = json.loads(str(z["params"]))
    x, d, h = [z[n] for n in ("x", "d", "h")]
    delta = np.moveaxis(z["displ"], 0, -1)
    w = delta[..., 2]
    assert par["mesh"] == "main" and par["load"] == "base"
    assert w.shape == (51, 51, 7) and par["nelem"] == 15000 and par["nodes"] == 18207
    assert np.all(np.isfinite(delta)) and np.isclose(par["E"], 7.0)
    assert abs((z["R"] - z["R0"]).sum() - par["load_N"]) < 1.0e-6
    xyz = np.stack(np.meshgrid(x, d, h, indexing="ij"), axis=-1)
    magnification = 8
    warped = xyz + magnification * delta
    imin = np.unravel_index(w.argmin(), w.shape)
    imax = np.unravel_index(w.argmax(), w.shape)
    for name, i in [("minimum", imin), ("maximum", imax)]:
        print(name, "w (mm)", w[i], "reference point (x,d,h) mm:", xyz[i])
    assert np.allclose(
        [w[imin], w[imax]], [-0.5773854237661502, 4.4399470200803135], atol=1.0e-8
    )
    font = (
        "Arial"
        if "Arial" in {f.name for f in fonts.fontManager.ttflist}
        else "DejaVu Sans"
    )
    ink = "#123550"
    muted = "#3d5a70"
    plt.rcParams.update(
        {
            "font.family": font,
            "font.size": 15,
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": ink,
            "ytick.color": ink,
        }
    )
    # Orthographic camera at the front-right of the plate. Projection of the
    # (x,d,h) axes respects positive downward h. Only the visible front,
    # top and right mesh faces have outward normals facing the camera.
    az, el = np.deg2rad([22, 30])
    ca, sa, ce, se = np.cos(az), np.sin(az), np.cos(el), np.sin(el)
    P = np.array([[ca, sa, 0], [-sa * se, ca * se, -ce]])
    scr = warped @ P.T
    low = scr.reshape(-1, 2).min(0)
    high = scr.reshape(-1, 2).max(0)
    scr = scr - low
    span = high - low
    fig = plt.figure(figsize=(12.8, 8), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_aspect("equal")
    ax.set_xlim(-4, span[0] + 4)
    ax.set_ylim(-6, -6 + (span[0] + 8) / 1.6)
    ax.axis("off")
    norm = colors.Normalize(w.min(), w.max())
    cmap = matplotlib.colormaps["viridis"]

    # Preserve the true FE grid edges for the wire overlay. Split the quads
    # into triangles only for interpolating color between adjacent nodes.
    def face(uv, scalar, sign):
        ids = np.arange(scalar.size).reshape(scalar.shape)
        a, b, c, g = [
            q.ravel() for q in (ids[:-1, :-1], ids[1:, :-1], ids[1:, 1:], ids[:-1, 1:])
        ]
        ijk = np.vstack([np.c_[a, b, c], np.c_[c, g, a]])
        q = uv.reshape(-1, 2)
        u = q[ijk[:, 1]] - q[ijk[:, 0]]
        v = q[ijk[:, 2]] - q[ijk[:, 0]]
        assert (sign * (u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]) > 0).all()
        if sign < 0:
            ijk = ijk[:, ::-1]
        faces = tri.Triangulation(*q.T, ijk)
        ax.tripcolor(
            faces, scalar.ravel(), shading="gouraud", norm=norm, cmap=cmap, zorder=1
        )
        lines = [*uv, *uv.swapaxes(0, 1)]
        grid = collections.LineCollection(
            lines, linewidths=0.34, colors=[(0.04, 0.12, 0.19, 0.38)], zorder=2
        )
        ax.add_collection(grid)
        for seg in (uv[:, 0], uv[:, -1], uv[0], uv[-1]):
            ax.plot(*seg.T, lw=0.82, c=ink, zorder=3)

    face(scr[:, :, 0], w[:, :, 0], 1)
    face(scr[-1], w[-1], -1)
    face(scr[:, 0], w[:, 0], -1)
    # The superposed circle is the actual load patch, mapped through the
    # bilinear top-element shape functions. It is not displacement data.
    xy0 = np.array([par["xc"], par["dc"]])
    phi = np.linspace(0, 2 * np.pi, 361)
    border = xy0 + par["r"] * np.c_[np.cos(phi), np.sin(phi)]
    surf = RegularGridInterpolator((x, d), scr[:, :, 0])
    line = surf(border)
    pt = surf([xy0])[0]
    ax.plot(*line.T, lw=2.6, c="white", zorder=4)
    ax.plot(*line.T, lw=1.35, c=ink, ls=(0, (4, 2)), zorder=5)
    ax.annotate(
        "",
        xy=pt,
        xytext=[pt[0], 192],
        arrowprops=dict(
            arrowstyle="-|>",
            mutation_scale=22,
            lw=5.0,
            color="white",
            shrinkA=0,
            shrinkB=0,
        ),
        zorder=5,
    )
    ax.annotate(
        "",
        xy=pt,
        xytext=[pt[0], 192],
        arrowprops=dict(
            arrowstyle="-|>",
            mutation_scale=21,
            lw=2.45,
            color=ink,
            shrinkA=0,
            shrinkB=0,
        ),
        zorder=6,
    )
    ax.text(
        *np.array([pt[0], 199]),
        f"{par['load_N']:.2f} N",
        ha="center",
        va="center",
        color=ink,
        weight="bold",
        size=18,
        zorder=7,
    )
    ax.text(4, 199, "Downward motion (mm)", weight="bold", size=17, va="top")

    cax = fig.add_axes([0.033, 0.883, 0.172, 0.034])
    cb = fig.colorbar(
        matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap),
        cax=cax,
        orientation="horizontal",
    )
    cb.outline.set_visible(False)
    cb.set_ticks(
        [w.min(), 2, w.max()], labels=[f"−{abs(w.min()):.2f}", "2", f"{w.max():.2f}"]
    )
    cb.ax.tick_params(length=3, pad=3, labelsize=15)
    ax.text(327, 9, "Deformation ×8", ha="right", va="bottom", size=17, weight="bold")
    fig.savefig(output, dpi=240, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path, default=find_default())
    parser.add_argument("-o", "--output", type=Path, default=HERE / "fem3d.png")
    args = parser.parse_args()
    render(args.input, args.output)
