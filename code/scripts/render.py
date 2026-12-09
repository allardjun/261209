"""Snapshots and movies of the anchored chain, drawn from saved trajectories (no new simulation).

The view looks down the cylinder axis, so the cylinder appears as a disc and its surface as an arc.
Beads are drawn to scale (diameter = CALVADOS sigma) and coloured by charge.
Beads nearer the viewer are drawn on top.

  snapshots  reports/figures/snapshots.png: three frames each for an uncharged and a strongly charged cylinder.
  movie      <output root>/movies/anchored_hst5.mp4: the same two runs side by side.
  gif        reports/figures/anchored_hst5.gif: a small, coarser version for the report and README.

Usage: uv run python scripts/render.py [part ...]   (default: all)
"""

import sys

import numpy as np
from matplotlib import animation
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Wedge

from anchored_idp import plotting as pl
from anchored_idp.io import REPORT_FIGURES, output_root
from anchored_idp.run import load

RUNS = output_root() / "runs"
PAIR = [("sweep_s+0.00", "Uncharged, σ = 0"), ("sweep_s-0.75", "Charged, σ = −0.75 e/nm²")]
POS, NEG, NEUTRAL = "#257de0", "#ec4647", "#d4d4d4"
CYL_UNCHARGED, CYL_CHARGED = "#ececec", "#f8dada"
BOND = "#666666"


class Scene:
    """One panel: the cylinder, the anchor, and a chain whose artists are updated in place."""

    def __init__(self, ax, tag: str, title: str, window: tuple):
        self.params, data = load(RUNS / tag)
        self.pos = data["positions"]
        xc, yc = self.params.cylinder_axis_xy
        self.xy = self.pos[..., :2] - np.array([xc, yc])  # Coordinates relative to the cylinder axis.
        self.z = self.pos[..., 2]
        self.time_ns = data["time_ps"] / 1000
        q, sig = data["charges"], data["sigmas"]
        colors = [POS if c > 0.5 else NEG if c < -0.5 else NEUTRAL for c in q]
        R = self.params.cylinder.radius
        charged = self.params.cylinder.sigma != 0
        ax.add_patch(Wedge((0, 0), R, -90, 90, facecolor=CYL_CHARGED if charged else CYL_UNCHARGED, edgecolor=pl.TEXT2, lw=0.8))
        anchor = self.params.anchor_point[:2] - np.array([xc, yc])
        ax.plot(*anchor, marker="x", color=pl.TEXT, ms=6, mew=1.5, zorder=100)
        (self.bonds,) = ax.plot([], [], color=BOND, lw=1.0, zorder=1)
        self.beads = [Circle((0, 0), s / 2, facecolor=c, edgecolor="white", lw=0.5) for s, c in zip(sig, colors)]
        for b in self.beads:
            ax.add_patch(b)
        ax.set_xlim(*window[0])
        ax.set_ylim(*window[1])
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=9, loc="left")
        ax.set_xlabel("x (nm, from cylinder axis)")
        self.label = ax.text(0.98, 0.03, "", transform=ax.transAxes, ha="right", va="bottom", fontsize=8, color=pl.TEXT2)

    def draw(self, k: int):
        xy, z = self.xy[k], self.z[k]
        self.bonds.set_data(xy[:, 0], xy[:, 1])
        for b, p, depth in zip(self.beads, xy, np.argsort(np.argsort(z))):
            b.center = (p[0], p[1])
            b.set_zorder(2 + depth)
        self.label.set_text(f"t = {self.time_ns[k]:.1f} ns")
        return [self.bonds, self.label, *self.beads]


def window_for(tags) -> tuple:
    """A fixed view that holds 99.5% of bead positions in the given runs; rare excursions run off the edge."""
    pts = []
    for tag in tags:
        p, d = load(RUNS / tag)
        pts.append(d["positions"][..., :2].reshape(-1, 2) - p.cylinder_axis_xy)
    pts = np.concatenate(pts)
    R = load(RUNS / tags[0])[0].cylinder.radius
    xmin, xmax = R - 1.2, np.percentile(pts[:, 0], 99.5) + 0.5
    ymax = np.percentile(np.abs(pts[:, 1]), 99.5) + 0.5
    return (xmin, xmax), (-ymax, ymax)


def legend(fig, y=0.0, ncol=4):
    handles = [
        Line2D([], [], marker="o", ls="", mfc=POS, mec="white", ms=8, label="Positive residue (K, R)"),
        Line2D([], [], marker="o", ls="", mfc=NEG, mec="white", ms=8, label="Negative residue (D, E, C-terminus)"),
        Line2D([], [], marker="o", ls="", mfc=NEUTRAL, mec="white", ms=8, label="Neutral residue"),
        Line2D([], [], marker="x", ls="", color=pl.TEXT, ms=6, mew=1.5, label="Anchor point"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=ncol, fontsize=7, bbox_to_anchor=(0.5, y))


def part_snapshots():
    pl.setup()
    window = window_for([t for t, _ in PAIR])
    times_ns = [50, 100, 150]
    fig, axes = pl.plt.subplots(2, 3, figsize=(7.2, 6.8), sharex=True, sharey=True)
    for row, (tag, title) in enumerate(PAIR):
        for col, t in enumerate(times_ns):
            ax = axes[row, col]
            sc = Scene(ax, tag, title if col == 0 else "", window)
            k = int(np.argmin(np.abs(sc.time_ns - t)))
            sc.draw(k)
            ax.grid(False)
            if row == 0:
                ax.set_xlabel("")
            if col == 0:
                ax.set_ylabel("y (nm)")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    legend(fig)
    fig.savefig(REPORT_FIGURES / "snapshots.png")
    print(f"wrote {REPORT_FIGURES / 'snapshots.png'}")


def _animate(path, stride: int, figsize, dpi: int, writer, legend_cols: int = 4, legend_space: float = 0.08):
    pl.setup()
    window = window_for([t for t, _ in PAIR])
    fig, axes = pl.plt.subplots(1, 2, figsize=figsize, sharey=True)
    scenes = [Scene(ax, tag, title, window) for ax, (tag, title) in zip(axes, PAIR)]
    for ax in axes:
        ax.grid(False)
    axes[0].set_ylabel("y (nm)")
    fig.tight_layout(rect=(0, legend_space, 1, 1))
    legend(fig, ncol=legend_cols)
    frames = range(0, len(scenes[0].time_ns), stride)

    def update(k):
        return [a for sc in scenes for a in sc.draw(k)]

    anim = animation.FuncAnimation(fig, update, frames=frames, blit=False)
    anim.save(path, writer=writer, dpi=dpi)
    pl.plt.close(fig)
    print(f"wrote {path} ({len(frames)} frames, {path.stat().st_size / 1e6:.1f} MB)")


def part_movie():
    out = output_root() / "movies"
    out.mkdir(exist_ok=True)
    writer = animation.FFMpegWriter(fps=25, codec="libx264", extra_args=["-pix_fmt", "yuv420p", "-crf", "20"])
    # Every 10th saved frame: 0.2 ns of simulation per movie frame, 5 ns per second of video.
    _animate(out / "anchored_hst5.mp4", stride=10, figsize=(7.0, 5.0), dpi=160, writer=writer)


def part_gif():
    # Every 50th saved frame: 1 ns per GIF frame, 12 ns per second.
    writer = animation.PillowWriter(fps=12)
    _animate(
        REPORT_FIGURES / "anchored_hst5.gif", stride=50, figsize=(5.2, 4.4), dpi=100, writer=writer,
        legend_cols=2, legend_space=0.14,
    )


PARTS = {"snapshots": part_snapshots, "movie": part_movie, "gif": part_gif}

if __name__ == "__main__":
    for name in sys.argv[1:] or list(PARTS):
        PARTS[name]()
