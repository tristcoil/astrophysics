"""The movie: thirty-one years of the ring, every frame on one brightness scale, its light curves running alongside.

    figures/ring_movie.mp4     smooth: between two visits the pictures are blended (needs ffmpeg)
    figures/ring_visits.gif    one frame per visit, nothing in between

    python movie.py
"""

from __future__ import annotations

import io
import shutil
import subprocess
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from PIL import Image, ImageDraw, ImageFont  # noqa: E402

import config as C  # noqa: E402
import figures as F  # noqa: E402
import mosaics  # noqa: E402
import pictures  # noqa: E402

W, H = 1280, 720                                     # pixels of a frame
PIC = 680                                            # side of the picture in it
PAGE, DIM = "#101010", 0.30                          # background; strength of the part of a curve that is still to come
RING, SOFT, DEBRIS, INK, GREY = "#e76624", "#9887ef", "#338ced", "#f2f1ec", "#a3a19a"        # validated steps for a dark page
FIRST, LAST = 2770.0, 14069.0
EVENTS = [(2770, 3900, "The ring still glows from the flash of 1987."), (3900, 5000, "The first hot spot: the blast wave is arriving."),
          (5000, 6700, "One spot after the other lights up, the east first."), (6700, 7800, "A full necklace. Its X-rays heat the debris inside."),
          (7800, 8900, "The ring is at its brightest."), (8900, 11300, "The blast wave leaves the ring; it begins to fade."),
          (11300, 12900, "New lights appear outside the ring."), (12900, 99999, "In the southwest, debris from inside the star reaches the ring.")]


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
    return ImageFont.truetype(font_manager.findfont(font_manager.FontProperties(family="DejaVu Sans", weight="bold" if bold else "normal")), size)


def picture(day: float, side: int) -> Image.Image:
    a = (np.clip(pictures.on(day), 0, 1)[::-1] * 255).round().astype(np.uint8)
    return Image.fromarray(np.ascontiguousarray(a)).resize((side, side), Image.BICUBIC)


def month(day: float) -> str:
    from astropy.time import Time
    return Time(day + C.MJD0, format="mjd").strftime("%B %Y")


def curves() -> tuple[Image.Image, Image.Image, list[dict]]:
    """The two panels with the light curves, once in full strength and once dimmed; and where to put the moving dots."""
    import debris
    V = F.ring_curves()
    s = debris.light("R")
    t = np.arange(FIRST, LAST + 1, 10.0)
    deb = np.exp(s["predict"](t)[0])
    top = deb.max()
    dpi = 100
    out, tracks = [], []
    for strength in (1.0, DIM):
        fig = plt.figure(figsize=((W - PIC - 40) / dpi, H / dpi), dpi=dpi, facecolor=PAGE)
        panels = [("The ring", 0.545, [("red light", V["red"], RING), ("soft X-rays", V["soft"], SOFT)]), ("The debris", 0.115, [("red light", dict(day=s["day"], y=s["flux"] / (top * s["red"]), t=t, curve=deb / top), DEBRIS)])]
        for name, y0, series in panels:
            ax = fig.add_axes([0.105, y0, 0.865, 0.335], facecolor=PAGE)
            for lab, v, colour in series:
                ax.plot(v["t"], 100 * v["curve"], "-", color=colour, lw=2.4, alpha=strength)
                ax.plot(v["day"], 100 * v["y"], "o", color=colour, ms=5.5, mec=PAGE, mew=0.8, alpha=strength)
                if strength == 1.0:
                    tracks.append(dict(t=np.asarray(v["t"], float), y=100 * np.asarray(v["curve"]), colour=colour, ax=ax, fig=fig))
            ax.set_xlim(2500, 14300)
            ax.set_ylim(0, 112)
            ax.set_yticks([0, 50, 100], ["0", "50", "100%"])
            years = np.arange(1995, 2026, 5)
            ax.set_xticks((years - 2000.0) * 365.25 + 51544.5 - C.MJD0, [str(y) for y in years])
            ax.tick_params(colors=GREY, labelsize=11, length=0)
            ax.grid(True, color="#2c2c2a", lw=0.8)
            for sp in ax.spines.values():
                sp.set_visible(False)
            ax.set_title(name, loc="left", color=INK, fontsize=14, fontweight="bold", pad=8)
            for k, (lab, v, colour) in enumerate(series):
                ax.plot(0.44 + 0.27 * k, 1.075, "o", color=colour, ms=8, transform=ax.transAxes, clip_on=False)
                ax.text(0.465 + 0.27 * k, 1.07, lab, transform=ax.transAxes, color=GREY, fontsize=11, va="center")
        fig.canvas.draw()
        b = io.BytesIO()
        fig.savefig(b, format="png", dpi=dpi, facecolor=PAGE)
        out.append(Image.open(b).convert("RGB"))
        if strength == 1.0:
            for q in tracks:
                xy = q["ax"].transData.transform(np.c_[q["t"], q["y"]])
                q["px"], q["py"] = xy[:, 0], H - xy[:, 1]
                q["x0"], q["x1"] = q["ax"].transData.transform([(0, 0), (1, 0)])[:, 0]
        plt.close(fig)
    return out[0], out[1], [{k: v for k, v in q.items() if k not in ("ax", "fig")} for q in tracks]


def frame(day: float, bright: Image.Image, dim: Image.Image, tracks: list[dict], visits: np.ndarray) -> Image.Image:
    im = Image.new("RGB", (W, H), PAGE)
    pic = picture(day, PIC)
    top = (H - PIC) // 2
    im.paste(pic, (20, top))
    left = PIC + 40
    im.paste(dim, (left, 0))
    x = tracks[0]["x0"] + day * (tracks[0]["x1"] - tracks[0]["x0"])
    im.paste(bright.crop((0, 0, int(round(x)), H)), (left, 0))
    d = ImageDraw.Draw(im)
    for q in tracks:
        if q["t"][0] - 5 <= day:
            y = float(np.interp(day, q["t"], q["py"]))
            d.ellipse([left + x - 8, y - 8, left + x + 8, y + 8], fill=q["colour"], outline=INK, width=2)
    d.text((38, top + 16), month(day), font=font(30, True), fill=INK, stroke_width=3, stroke_fill="black")
    d.text((38, top + 56), f"day {day:,.0f} after the explosion", font=font(17), fill=INK, stroke_width=3, stroke_fill="black")
    text = next(e for a, b, e in EVENTS if a <= day < b)
    d.text((38, top + PIC - 40), text, font=font(19), fill=INK, stroke_width=3, stroke_fill="black")
    near = np.abs(visits - day).min() < 12
    d.text((left + 4, H - 26), "Hubble visit" if near else "between two visits the pictures are blended", font=font(14, near), fill=INK if near else GREY)
    return im


def movie(seconds: float = 27.0, fps: int = 30) -> bool:
    if not shutil.which("ffmpeg"):
        return False
    bright, dim, tracks = curves()
    visits = np.array([mosaics.info()[k]["day"] for k in pictures.keys("R")])
    ff = subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{W}x{H}", "-r", str(fps), "-i", "-",
                           "-c:v", "libx264", "-preset", "slow", "-crf", "21", "-pix_fmt", "yuv420p", "-movflags", "+faststart", "-fflags", "+bitexact", "-flags:v", "+bitexact",
                           str(C.FIGURES / "ring_movie.mp4")], stdin=subprocess.PIPE)
    n = int(seconds * fps)
    days = np.r_[np.full(int(1.2 * fps), FIRST), np.linspace(FIRST, LAST, n), np.full(int(2.5 * fps), LAST)]
    for day in days:
        ff.stdin.write(frame(float(day), bright, dim, tracks, visits).tobytes())
    ff.stdin.close()
    return ff.wait() == 0


def gif(side: int = 400) -> None:
    """One frame per visit on which both colours were taken."""
    blue = np.array([mosaics.info()[k]["day"] for k in pictures.keys("B")])
    frames = []
    for k in pictures.keys("R"):
        day = mosaics.info()[k]["day"]
        if np.abs(blue - day).min() > 5:
            continue
        im = picture(day, side)
        d = ImageDraw.Draw(im)
        d.text((12, 9), month(day), font=font(19, True), fill="white", stroke_width=2, stroke_fill="black")
        d.text((12, 34), f"day {day:,.0f}", font=font(13), fill="white", stroke_width=2, stroke_fill="black")
        frames.append(im)
    pal = frames[len(frames) // 2].quantize(160, method=Image.Quantize.MEDIANCUT)               # one palette for all: no flicker
    out = [f.quantize(palette=pal, dither=Image.Dither.NONE) for f in frames]
    out[0].save(C.FIGURES / "ring_visits.gif", save_all=True, append_images=out[1:], duration=[700] + [330] * (len(out) - 2) + [2200], loop=0, optimize=False, disposal=1)


def run(log=print) -> None:
    C.FIGURES.mkdir(parents=True, exist_ok=True)
    gif()
    ok = movie()
    for n in ("ring_visits.gif", "ring_movie.mp4"):
        p = C.FIGURES / n
        if p.exists():
            log(f"{n}: {p.stat().st_size / 1e6:.1f} MB")
    if not ok:
        log("ffmpeg is missing: no movie")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    run(lambda s: print(s, flush=True))
