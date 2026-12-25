"""Blink animations and the swipe movie.

    figures/blink_three_epochs.gif   1995 -> 2014 -> 2022, the whole field in the released pictures' colours
    figures/blink_moving_gas.gif     1995 <-> 2014 in sulfur light at the three places where gas moved
    figures/pillar_head_swipe.mp4    Hubble gives way to Webb over the head of the middle pillar (needs ffmpeg)

    python movie.py
"""

from __future__ import annotations

import shutil
import subprocess
import warnings

import numpy as np
from matplotlib import font_manager
from PIL import Image, ImageDraw, ImageFont

import changes as H
import colour as K
import combine as M
import config as C
import explorer as X


def _font(size: int) -> ImageFont.FreeTypeFont:
    return ImageFont.truetype(font_manager.findfont("DejaVu Sans"), size)


def _picture(rgb: np.ndarray, size: int) -> Image.Image:
    a = (np.clip(np.nan_to_num(rgb, nan=0.14), 0, 1)[::-1] * 255).round().astype(np.uint8)
    im = Image.fromarray(a)
    return (im if im.mode == "RGB" else im.convert("RGB")).resize((size, size), Image.LANCZOS)


def _label(im: Image.Image, text: str, size: int, xy=(12, 10)) -> None:
    ImageDraw.Draw(im).text(xy, text, font=_font(size), fill="white", stroke_width=3, stroke_fill="black")


def _gif(frames: list[Image.Image], ms: list[int], name: str) -> None:
    pal = [f.quantize(256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.FLOYDSTEINBERG) for f in frames]
    pal[0].save(C.FIGURES / name, save_all=True, append_images=pal[1:], duration=ms, loop=0, optimize=False, disposal=1)


def epochs(size: int = 700) -> None:
    out = []
    for release, text in (("1995", "Hubble, 1995"), ("2014", "Hubble, 2014"), ("2022 NIRCam", "Webb, 2022")):
        im = _picture(K.release(release, 4), size)
        _label(im, text, 24)
        out.append(im)
    _gif(out, [1500, 1500, 1500], "blink_three_epochs.gif")


def moving(size: int = 330, gap: int = 8) -> None:
    d, m = H.load("F673N"), H.load("F673N", "MODEL")
    boxes = [((850, 1130, 2860, 3140), "jet"), ((1060, 1420, 2205, 2565), "counter-shock, second flow"), ((2290, 2510, 2145, 2365), "ring")]
    frames = []
    for i, year in enumerate(("1995", "2014")):
        im = Image.new("RGB", (3 * size + 2 * gap, size), "white")
        for k, (b, t) in enumerate(boxes):
            model = m[b[2]:b[3], b[0]:b[1]]
            v = model if i else model + d[b[2]:b[3], b[0]:b[1]]
            lo, hi = np.nanpercentile(model, [3, 99.7])
            p = _picture(K.level(M.fill_gaps(v, 6), float(lo), float(hi), 0.4), size)
            _label(p, f"{year}  {t}", 15, (8, 6))
            im.paste(p, (k * (size + gap), 0))
        frames.append(im)
    _gif(frames, [700, 700], "blink_moving_gas.gif")


def swipe(size: int = 1000, fps: int = 30) -> bool:
    """Hubble -> Webb near infrared -> Webb mid infrared, a vertical line sweeping across."""
    if not shutil.which("ffmpeg"):
        return False
    box = X.PLACES["head"]
    pics = [np.asarray(_picture(X.colour_crops(r, {"head": box})["head"], size)) for r in ("2014", "2022 NIRCam", "2022 MIRI")]
    names = ["Hubble 2014, visible light", "Webb 2022, near infrared", "Webb 2022, mid infrared"]
    ff = subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{size}x{size}", "-r", str(fps), "-i", "-",
                           "-c:v", "libx264", "-preset", "slow", "-crf", "24", "-pix_fmt", "yuv420p", "-movflags", "+faststart", "-fflags", "+bitexact", "-flags:v", "+bitexact",
                           str(C.FIGURES / "pillar_head_swipe.mp4")], stdin=subprocess.PIPE)
    order = [0, 1, 2, 0]
    for a, b in zip(order[:-1], order[1:]):
        for i in range(int(1.3 * fps)):                          # rest on one picture
            im = Image.fromarray(pics[a])
            _label(im, names[a], 30, (24, 20))
            ff.stdin.write(im.tobytes())
        n = int(2.4 * fps)
        for i in range(n):                                       # the new one comes in from the left
            x = int(size * (0.5 - 0.5 * np.cos(np.pi * (i + 1) / n)))
            f = pics[a].copy()
            f[:, :x] = pics[b][:, :x]
            f[:, max(0, x - 1):x + 2] = 255
            im = Image.fromarray(f)
            if x > size / 2:
                _label(im, names[b], 30, (24, 20))
            ff.stdin.write(im.tobytes())
    ff.stdin.close()
    return ff.wait() == 0


def run(log=print) -> None:
    C.FIGURES.mkdir(parents=True, exist_ok=True)
    epochs()
    moving()
    ok = swipe()
    for n in ("blink_three_epochs.gif", "blink_moving_gas.gif", "pillar_head_swipe.mp4"):
        p = C.FIGURES / n
        if p.exists():
            log(f"{n}: {p.stat().st_size / 1e6:.1f} MB")
    if not ok:
        log("ffmpeg is missing: no swipe movie")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    run(lambda s: print(s, flush=True))
