"""One light curve out of three cameras.

Three cameras photographed the ring in "red" and in "blue", through filters that are not quite the same. The ring
shines in a handful of narrow lines, so a slightly wider filter that takes in one more line sees a brighter ring. The
light curve itself tells how much: it has to run smoothly through the dates on which the cameras changed. We fit a
smooth curve (a Gaussian process: "nearby dates have similar brightness", nothing else assumed) and one factor per
camera together. The four stretches of data are

    WFPC2 1994-2001, ACS/HRC 2003-2006, WFPC2 again 2007-2009, WFC3/UVIS since 2009.

WFPC2 needs one more thing. Radiation damaged its detector, and over the years more and more charge got stuck on the way
to the read-out. Stars that do not vary show how much (`ageing`): about 10% in red by 2008. With that, one factor
serves both of its stretches, and the dark year 2002, when the ring was brightening fast, needs no guesswork.
"""

from __future__ import annotations

import json

import numpy as np
from scipy.optimize import least_squares, minimize

import combine as M
import config as C
import mosaics
import photometry as P

OUT = C.WORK / "photometry.json"
SHARE = (0.8, 0.3)               # the ring is brighter than most stars and loses a smaller share of its charge


def stretch(camera: str, day: float) -> str:
    return "WFPC2 late" if camera == "WFPC2" and day > 7000 else camera


def table(log=print, force: bool = False) -> dict:
    """Aperture photometry of every mosaic -> work/photometry.json."""
    done = json.loads(OUT.read_text()) if OUT.exists() and not force else {}
    for k, v in mosaics.info().items():
        if k in done:
            continue
        e, b = k.split("_")
        img = M.load(e, b)
        done[k] = dict(day=v["day"], year=v["year"], camera=v["camera"], filter=v["filter"], band=b, stretch=stretch(v["camera"], v["day"]),
                       **P.measure(img, v["day"]))
        log(f"{k}: ring {done[k]['ring']:.3e}, debris {done[k]['debris']:.3e}, centre {done[k]['centre']:.2e}")
    OUT.write_text(json.dumps(dict(sorted(done.items())), indent=1))
    return done


def kernel(a: np.ndarray, b: np.ndarray, amp: float, length: float) -> np.ndarray:
    r = np.abs(a[:, None] - b[None, :]) / length * np.sqrt(5)
    return amp**2 * (1 + r + r * r / 3) * np.exp(-r)                    # Matern 5/2: smooth, but free to bend


def ageing(band: str) -> dict:
    """How WFPC2's stars faded: ln(flux) against day, a straight line from the first visit on."""
    keys = [k for k, v in mosaics.info().items() if k.endswith("_" + band) and v["camera"] == "WFPC2"]
    seen = []
    for k in keys:
        z = np.load(mosaics.STARS / f"{k}.npz")
        d: dict[int, list] = {}
        for (i, _), f in zip(z["star"], z["fit"]):
            if f[5] and f[1] / f[0] < 0.05 and f[4] < 0.25:
                d.setdefault(int(i), []).append(f[0])
        seen.append({i: float(np.median(v)) for i, v in d.items()})
    ids = sorted({i for s in seen for i in s})
    A = np.array([[np.log(s.get(i, np.nan)) for i in ids] for s in seen])
    A = A[:, np.isfinite(A).mean(0) > 0.6]
    day = np.array([mosaics.info()[k]["day"] for k in keys])
    z = np.zeros(len(keys))
    for _ in range(50):
        s = np.nanmedian(A - z[:, None], 0)
        z = np.nanmedian(A - s, 1)
        z -= np.median(z[:3])
    err = np.hypot(1.4826 * np.nanmedian(np.abs(A - s - z[:, None]), 1) / np.sqrt(np.isfinite(A).sum(1)), 0.012)
    c, cov = np.polyfit(day - day[0], z, 1, w=1 / err, cov=True)
    return dict(day=day.tolist(), change=z.tolist(), err=err.tolist(), stars=int(A.shape[1]), per_1000_days=float(c[0] * 1e3), e_per_1000_days=float(np.sqrt(cov[0, 0]) * 1e3), start=float(day[0]))


def smooth(day: np.ndarray, y: np.ndarray, group: np.ndarray, loss: np.ndarray, reference: str = "UVIS", floor: float = 0.004, known: dict | None = None) -> dict:
    """y = ln(flux): a smooth curve, one offset per camera (reference: 0) and WFPC2's ageing (`loss`, from stars, times
    a share). Everything is Gaussian, so it is solved exactly; the smoothness (amplitude, time scale) and the scatter
    are those that make the data most probable. known: {camera: (expected offset, uncertainty)}; without it, free."""
    cam = np.array([s.split()[0] for s in group])
    names = [s for s in dict.fromkeys(cam.tolist()) if s != reference]
    guess = np.array([(known or {}).get(s, (0.0, 0.5)) for s in names]).reshape(len(names), 2)
    base = sum((cam == s) * g for s, g in zip(names, guess[:, 0])) if names else np.zeros(len(day))
    y = y - SHARE[0] * loss - base
    H = np.stack([(cam == s).astype(float) for s in names] + [loss, np.ones(len(day))], 1)
    V = np.diag([*guess[:, 1] ** 2, SHARE[1] ** 2, 100.0])                    # mean level: free

    def cov(p):
        amp, length, noise = np.exp(p)
        return kernel(day, day, amp, length) + H @ V @ H.T + (noise**2 + floor**2) * np.eye(len(day))

    def cost(p):
        try:
            L = np.linalg.cholesky(cov(p))
        except np.linalg.LinAlgError:
            return 1e9
        z = np.linalg.solve(L, y - y.mean())
        return 0.5 * z @ z + np.log(np.diag(L)).sum() + 0.5 * ((p[1] - np.log(2500)) / 0.7) ** 2 + 0.5 * ((p[2] - np.log(0.01)) / 1.0) ** 2

    best = min((minimize(cost, [np.log(0.6), np.log(q), np.log(0.01)], method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-4, maxiter=2000)) for q in (1200, 3000)), key=lambda r: r.fun)
    K = cov(best.x)
    Ki = np.linalg.inv(K)
    a = Ki @ (y - y.mean())
    off = V @ H.T @ a
    ov = V - V @ H.T @ Ki @ H @ V
    amp, length, noise = np.exp(best.x)
    own = {s: float(off[i]) for i, s in enumerate(names)} | {reference: 0.0}              # correction to the expected offset
    offsets = {s: (float(off[i] + guess[i, 0]), float(np.sqrt(ov[i, i]))) for i, s in enumerate(names)} | {reference: (0.0, 0.0)}
    k = len(names)

    def predict(t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        h = np.zeros((len(np.atleast_1d(t)), H.shape[1]))
        h[:, -1] = 1.0
        ks = kernel(np.atleast_1d(t).astype(float), day, amp, length) + h @ V @ H.T
        mean = ks @ a + y.mean()
        var = amp**2 + V[-1, -1] - np.einsum("ij,jk,ik->i", ks, Ki, ks)
        return mean, np.sqrt(np.clip(var, 0, None))

    corrected = y - np.array([own[c] for c in cam]) - loss * off[k]
    fit = predict(day)[0]
    return dict(offsets=offsets, share=(float(SHARE[0] + off[k]), float(np.sqrt(ov[k, k]))), amp=float(amp), length=float(length), noise=float(np.hypot(noise, floor)),
                corrected=corrected, residual=corrected - fit, predict=predict)


def series(band: str, what: str = "ring", minus: dict | None = None, known: dict | None = None) -> dict:
    """The light curve of one aperture in one band, brought to the UVIS camera's scale and freed of dust dimming.
    minus: {visit: flux to subtract first}, e.g. the scattered light of the ring."""
    t = sorted(((k, v) for k, v in json.loads(OUT.read_text()).items() if v["band"] == band), key=lambda kv: kv[1]["day"])
    lose = np.array([(minus or {}).get(k, 0.0) for k, _ in t])
    keys, t = [k for k, _ in t], [v for _, v in t]
    day = np.array([v["day"] for v in t])
    y = np.log(np.array([v[what] for v in t]) - lose)
    g = np.array([v["stretch"] for v in t])
    old = ageing(band)
    loss = np.where([c.startswith("WFPC2") for c in g], old["per_1000_days"] * (day - old["start"]) / 1e3, 0.0)
    s = smooth(day, y, g, loss, known=known)
    red = P.deredden("F438W" if band == "B" else "F625W" if band == "R" else t[-1]["filter"])
    return s | dict(keys=keys, day=day, group=g, loss=loss, ageing=old, flux=np.exp(s["corrected"]) * red, raw=np.exp(y) * red, red=red)


def peak(s: dict, lo: float, hi: float) -> dict:
    """Day of maximum of the smooth curve, with an error from the days that lie within its uncertainty."""
    t = np.arange(lo, hi, 5.0)
    m, e = s["predict"](t)
    i = int(np.argmax(m))
    ok = m > m[i] - s["noise"] / np.sqrt(2)                              # days whose level is not distinguishable from the top
    return dict(day=float(t[i]), low=float(t[ok][0]), high=float(t[ok][-1]), flux=float(np.exp(m[i]) * s["red"]))


def lopsided(day: np.ndarray, peak: float, up: float, down: float, base: float, top: float) -> np.ndarray:
    """ln(flux) of a curve that climbs and falls at different speeds: two halves of different bell curves."""
    return top + np.log(base + (1 - base) * np.exp(-0.5 * ((day - peak) / np.where(day < peak, up, down)) ** 2))


def rehearsal(log=print, copies: int = 16) -> dict:
    """How well does all this find the day of greatest light? Made-up light curves with our dates, cameras, losses and
    scatter, but a known peak: once shaped like our own smooth curve, once with a lopsided top fitted to the same data."""
    out = {}
    for band in "RBO":
        s = series(band)
        day, y, t = s["day"], s["corrected"], np.arange(5000.0, 14100.0, 5.0)
        m = day > 4800
        f = least_squares(lambda p: lopsided(day[m], *p) - y[m], [8000, 1100, 3500, 0.2, y.max()], x_scale=[300, 200, 500, 0.05, 0.1])
        own = s["predict"](day)[0]
        shapes = {"our own": (own, t[np.argmax(s["predict"](t)[0])]), "lopsided": (np.where(m, lopsided(day, *f.x), own), t[np.argmax(lopsided(t, *f.x))])}
        out[band] = dict(misfit_of_lopsided=float(np.std(lopsided(day[m], *f.x) - y[m])))
        for name, (truth, peak_day) in shapes.items():
            d, good = [], 0
            for i in range(copies):
                fake = truth + np.array([s["offsets"][g.split()[0]][0] for g in s["group"]]) + s["share"][0] * s["loss"] + np.random.default_rng(i).normal(0, s["noise"], len(day))
                q = peak(smooth(day, fake, s["group"], s["loss"]) | dict(red=1.0), 6000, 11000)
                d.append(q["day"] - peak_day)
                good += q["low"] <= peak_day <= q["high"]
            out[band][name] = dict(peak=float(peak_day), late_by=float(np.mean(d)), scatter=float(np.std(d, ddof=1)), inside=int(good), copies=copies)
            log(f"{band}, made-up curves, {name} shape, brightest on day {peak_day:.0f}: found {np.mean(d):+.0f} days late, scatter {np.std(d, ddof=1):.0f}; the stated range holds the truth {good} times in {copies}")
    OUT.with_name("rehearsal.json").write_text(json.dumps(out, indent=1))
    return out
