"""A movie of 100 simulated futures of the Milky Way and M31 (a labelled simulation).

    python movie.py        # writes figures/andromeda_futures.mp4 (~2 min; needs ffmpeg)

Each pair of dots is one Monte Carlo realisation of the J7 inputs (Gaia DR4 proper motions of
M31 and M33, the Cepheid distance to M33, Sawala et al.'s masses), integrated for a true 10 Gyr with
Sawala et al.'s model: four rigid NFW haloes, Chandrasekhar dynamical friction, and a merger
when two centres come within 20 kpc. Every realisation is drawn in its own MW-M31 orbital plane
at the start, centred on the centre of mass, as in figure 8. The right panel adds up the
mergers among all 50,000 realisations of the same inputs.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.animation import FFMpegWriter  # noqa: E402

import analysis  # noqa: E402
import config as cfg  # noqa: E402
import figures  # noqa: E402
import inputs  # noqa: E402
import montecarlo as mc  # noqa: E402
from plotstyle import AQUA, BLUE, INK, INK_SECONDARY, MUTED, ORANGE, SURFACE, use_style  # noqa: E402

OUT = cfg.FIGURE_DIR / "andromeda_futures.mp4"
FPS = 30
FRAME_STRIDE = 2          # every 2nd saved state: 2 x 10 steps = 19.6 Myr per frame
TRAIL = 30                # frames of trail behind each galaxy (~0.6 Gyr)


def frames_in_plane(run):
    """Positions of every realisation in its own orbital frame: (S, F, N, 3)."""
    tr = run["traj"]
    out = np.empty_like(tr)
    for s in range(tr.shape[0]):
        R, com = figures._orbit_frame(run, s)
        out[s] = (tr[s] - com) @ R.T
    return out


def main(argv=None) -> Path:
    use_style()
    gal = analysis.GALAXY_SETS["MW-M31-M33-LMC"]
    run = figures._traj_run(inputs.J7_INPUTS, gal)
    bodies = list(run["bodies"])
    q = frames_in_plane(run)
    S, F = q.shape[:2]
    dt_frame = 10 * float(run["dt"]) * cfg.CODE_TIME_GYR            # Gyr between saved states
    frames = np.arange(0, F, FRAME_STRIDE)
    t_mw_m31 = mc.merger_times_gyr(run, "MW", "M31")         # Gyr, NaN if never
    res = json.loads(analysis.OUT_PATH.read_text())
    with np.load(analysis.CURVES_PATH, allow_pickle=False) as z:
        curve_j7 = 100 * z["j7__MW-M31-M33-LMC__true_time"]
        curve_saw = 100 * z["sawala__MW-M31-M33-LMC__true_time"]
    t_grid = np.asarray(res["t_grid"])
    p_end = res["grid"]["j7|MW-M31-M33-LMC|true_time"]["p"]
    n_all = res["grid"]["j7|MW-M31-M33-LMC|true_time"]["n"]

    fig = plt.figure(figsize=(9.6, 5.4), dpi=100)
    fig.patch.set_facecolor(SURFACE)
    ax = fig.add_axes([0.04, 0.09, 0.52, 0.80])
    bx = fig.add_axes([0.66, 0.20, 0.31, 0.50])
    ax.set_aspect("equal")
    ax.set_xlim(-720, 470)
    ax.set_ylim(-520, 520)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    # a 200 kpc scale bar
    ax.plot([-690, -490], [-480, -480], color=INK_SECONDARY, lw=1.2)
    ax.text(-590, -465, "200 kpc", ha="center", va="bottom", fontsize=8, color=INK_SECONDARY)
    style = {"MW": (BLUE, 5.0), "M31": (ORANGE, 5.5), "M33": (AQUA, 2.4), "LMC": (AQUA, 1.8)}
    dots, trails = {}, {}
    for b, g in enumerate(bodies):
        col, ms = style[g]
        trails[g] = [ax.plot([], [], color=col, lw=0.5, alpha=0.30)[0] for _ in range(S)]
        dots[g] = ax.plot([], [], "o", color=col, ms=ms, mec="none", alpha=0.9, zorder=4)[0]
    merged_dot = ax.plot([], [], "o", color=INK, ms=6.0, mec="none", alpha=0.85, zorder=5)[0]
    fig.text(0.04, 0.95, "SIMULATION", fontsize=9, fontweight="bold", color=SURFACE,
             bbox=dict(boxstyle="round,pad=0.3", fc=INK, ec="none"))
    fig.text(0.155, 0.95, "100 possible futures of the Milky Way and Andromeda (M31)", fontsize=11.5,
             color=INK, va="center")
    fig.text(0.04, 0.035, "Measured starting points (Gaia DR4 motions, Cepheid distance to M33), modelled physics: rigid "
             "dark-matter haloes with dynamical friction. Each drawn in its own orbital plane.",
             fontsize=7.2, color=MUTED)
    lab_y = 0.84
    for g, txt in (("MW", "Milky Way"), ("M31", "M31"), ("M33", "M33, LMC")):
        fig.text(0.07 if g == "MW" else (0.19 if g == "M31" else 0.26), lab_y, txt, color=style[g][0],
                 fontsize=9, fontweight="bold")
    fig.text(0.37, lab_y, "merged pair", color=INK, fontsize=9, fontweight="bold")
    clock = fig.text(0.66, 0.88, "", fontsize=15, color=INK, fontweight="bold")
    count = fig.text(0.66, 0.83, "", fontsize=9, color=INK_SECONDARY)

    bx.plot(t_grid, curve_saw, color=MUTED, lw=1.0, ls="--")
    bx.text(9.9, curve_saw[-1] - 7, "Sawala et al.\ninputs", ha="right", va="top", fontsize=7.5, color=MUTED)
    line, = bx.plot([], [], color=BLUE, lw=2.0)
    head, = bx.plot([], [], "o", color=BLUE, ms=5)
    bx.set_xlim(0, 10)
    bx.set_ylim(0, 100)
    bx.set_xlabel("time from now (Gyr)", fontsize=8.5)
    bx.set_ylabel("merged so far (%)", fontsize=8.5)
    bx.tick_params(labelsize=8)
    bx.set_title(f"of {n_all:,} futures like these", fontsize=9, color=INK_SECONDARY, loc="left")

    def draw(fi):
        f = frames[fi]
        t = f * dt_frame
        alive_any = []
        mpos = []
        for b, g in enumerate(bodies):
            xs, ys = [], []
            lo = max(0, f - TRAIL * FRAME_STRIDE)
            for s in range(S):
                seg = q[s, lo:f + 1, b]
                trails[g][s].set_data(seg[:, 0], seg[:, 1])
                p = q[s, f, b]
                if np.isfinite(p[0]):
                    if g in ("MW", "M31") and np.isfinite(t_mw_m31[s]) and t_mw_m31[s] <= t + 1e-9:
                        mpos.append(p)                       # the merged remnant
                    else:
                        xs.append(p[0])
                        ys.append(p[1])
            dots[g].set_data(xs, ys)
            alive_any.append(len(xs))
        if mpos:
            mp = np.array(mpos)
            merged_dot.set_data(mp[:, 0], mp[:, 1])
        else:
            merged_dot.set_data([], [])
        n_merged = int(np.sum(np.isfinite(t_mw_m31) & (t_mw_m31 <= t + 1e-9)))
        clock.set_text(f"now + {t:4.1f} billion years")
        count.set_text(f"{n_merged} of these {S} pairs have merged")
        k = t_grid <= t + 1e-9
        line.set_data(t_grid[k], curve_j7[k])
        head.set_data(t_grid[k][-1:], curve_j7[k][-1:])

    writer = FFMpegWriter(fps=FPS, codec="libx264", bitrate=-1,
                          extra_args=["-pix_fmt", "yuv420p", "-crf", "25", "-preset", "slow",
                                      "-movflags", "+faststart"],
                          metadata=dict(title="100 possible futures of the Milky Way and M31 (simulation)",
                                        comment="J7, astrophysics atlas"))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with writer.saving(fig, str(OUT), dpi=100):
        for fi in range(len(frames)):
            draw(fi)
            writer.grab_frame()
        for _ in range(FPS * 2):            # hold the last frame for two seconds
            writer.grab_frame()
    plt.close(fig)
    print(f"  wrote {OUT} ({OUT.stat().st_size / 1e6:.1f} MB; {len(frames)} frames; "
          f"P(merge in 10 Gyr) for these inputs = {100 * p_end:.0f}%)")
    return OUT


if __name__ == "__main__":
    main()
