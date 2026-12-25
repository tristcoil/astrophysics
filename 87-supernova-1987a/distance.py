"""How far away is the supernova? The ring as a clock and as a ruler.

The clock: in 1987 the explosion's flash lit the ring, and because the ring is tilted we saw its near side light up first
and its far side last (lighttravel.py). The delays give its true radius in light-days. The ruler: Hubble shows how large the
ring looks. True size over apparent size is the distance; no other step is needed.

The weak point is the clock's second hand. The gas need not shine at once when the flash hits it. If it takes a month
to reach full brightness, both ends of the light curve come late, and the ring is smaller than it seems. The fit
below leaves that delay free, along with the tilt (known from Hubble's pictures to about a degree), the brightness
of the near side relative to the far side, the fading time of each line and the noise; and it asks which radii are
compatible with 0.9 years of ultraviolet spectra.
"""

from __future__ import annotations

import json
import logging

import emcee
import numpy as np
from scipy.signal import lfilter

import combine as M
import config as C
import lighttravel as LT
import literature as T
import necklace as N
import photometry as P
import uvlines as U

OUT = C.WORK / "distance.json"
logging.getLogger("emcee").setLevel(logging.ERROR)          # its autocorrelation time is reported in the log; the chains are 50 or more of them long
THREE = ("N III] 1750", "C III] 1909", "O III] 1666")       # strong lines without a bright neighbour or P Cygni trouble
STEP = 0.5                                                    # days
GRID = np.arange(0.0, 860.0, STEP)
NEAR = N.GEOMETRY["pa"] - 90.0                                # the ring's near side: north, on the short axis
TILT = (43.3, 1.3)                                            # degrees: from the axis ratios 0.71-0.74 of our ring images
WIDTH = 0.14                                                  # the ring's full width at half maximum over its radius, from the images
NODES, WEIGHTS = np.polynomial.hermite_e.hermegauss(9)
TMAX = 800.0
NAMES = ("R", "tilt", "rise", "mix", "lt1", "lt2", "lt3", "la1", "la2", "la3", "ls1", "ls2", "ls3")


def image_weights(epoch: str = "1994-02-03", band: str = "H") -> np.ndarray:
    """Brightness of the ring against azimuth from its near side (mean 1), from Hubble's first sharp H-alpha image."""
    img = M.load(epoch, band)
    w = N.per_degree(N.unroll(img, P.background(img)[0]))
    a = np.abs((N.PHI - NEAR + 180) % 360 - 180)
    k = np.clip(a.astype(int), 0, 179)
    f = np.bincount(k, w, 180) / np.maximum(np.bincount(k, minlength=180), 1)
    return f / f.mean()


def delays(R: float, tilt: float, w: np.ndarray, width: float = WIDTH) -> np.ndarray:
    """Share of the ring that lights up in each half-day step."""
    r = R * (1 + width * LT.FWHM_TO_SIGMA * NODES)
    d = (r[:, None] * (1 - np.sin(np.radians(tilt)) * np.cos(LT.PHI)[None])).ravel() / STEP
    g = (WEIGHTS[:, None] / WEIGHTS.sum() * w[None] / w.sum()).ravel()
    i = np.floor(d).astype(int)
    f = d - i
    n = len(GRID)
    return np.bincount(i, g * (1 - f), n)[:n] + np.bincount(i + 1, g * f, n)[:n]


def light(share: np.ndarray, tau: float, rise: float) -> np.ndarray:
    """Light curve on GRID when each point brightens with time scale `rise` and fades with `tau` (days)."""
    a = lfilter([1.0], [1.0, -np.exp(-STEP / tau)], share)
    return a if rise < 0.05 else a - lfilter([1.0], [1.0, -np.exp(-STEP * (1 / tau + 1 / rise))], share)


def lines(source: str = "ours") -> list[tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """Day, flux, error (1e-15 erg/s/cm^2) of the three lines: from our reduction of IUE's spectra, or as published."""
    out = []
    if source == "ours":
        lc = U.light_curves()
        for n in THREE:
            f, e = lc["lines"][n]["flux"] * 1e15, lc["lines"][n]["err"] * 1e15
            m = np.isfinite(f) & np.isfinite(e) & (lc["day"] < TMAX)
            out.append((lc["day"][m], f[m], e[m]))
    else:
        for n in THREE:
            a = np.array(list(U.published()[n].values()))
            m = a[:, 0] < TMAX
            out.append((a[m, 0], a[m, 1], np.full(m.sum(), 20.0)))
    return out


def log_posterior(p, data, image: np.ndarray, rise_max: float, tilt=TILT, known=None):
    R, inc, rise, mix = p[:4]
    if not (150 < R < 340 and 20 < inc < 70 and 0 <= rise <= rise_max and 0 <= mix <= 1.3):
        return -np.inf
    if np.any((p[4:7] < 3.5) | (p[4:7] > 8)) or np.any(np.abs(p[10:13]) > 3):
        return -np.inf
    share = delays(R, inc, 1 + mix * (image - 1))
    lp = -0.5 * ((inc - tilt[0]) / tilt[1]) ** 2 if tilt else 0.0
    lp -= 0.5 * ((R - known[0]) / known[1]) ** 2 if known else 0.0
    for k, (t, f, e) in enumerate(data):
        m = np.exp(p[7 + k]) * np.interp(t, GRID, light(share, np.exp(p[4 + k]), rise))
        s = e * np.exp(p[10 + k])
        z = (f - m) / s
        lp += float((-np.log(s) - 2.5 * np.log1p(z * z / 4)).sum())        # Student's t with 4 degrees of freedom: forgives outliers
    return lp


def sample(data, image: np.ndarray, rise_max: float = 120.0, tilt=TILT, steps: int = 5000, walkers: int = 52, seed: int = 1987, log=None, known=None) -> dict:
    """Markov chain over the ring's radius, tilt, brightening time, ... `known`: the radius (light-days, error) if it is known already."""
    rng = np.random.default_rng(seed)
    top = [np.log(max(np.percentile(f, 95), 1) * 3) for _, f, _ in data]
    x0 = np.stack([np.r_[rng.uniform(205, 255), rng.normal(*(tilt or (41, 3))), rng.uniform(0, min(rise_max, 60)), rng.uniform(0, 1),
                         rng.normal(5.6, 0.1, 3), rng.normal(top, 0.1), rng.normal(0.3, 0.1, 3)] for _ in range(walkers)])
    s = emcee.EnsembleSampler(walkers, len(NAMES), log_posterior, args=(data, image, rise_max, tilt, known), moves=[(emcee.moves.DEMove(), 0.7), (emcee.moves.StretchMove(), 0.3)])
    s.random_state = np.random.RandomState(seed).get_state()
    s.run_mcmc(x0, steps)
    chain = s.get_chain(discard=steps // 3, thin=5, flat=True)
    lp = s.get_log_prob(discard=steps // 3, thin=5, flat=True)
    try:
        act = float(s.get_autocorr_time(discard=steps // 3, quiet=True)[0])
    except Exception:                                                  # noqa: BLE001
        act = float("nan")
    q = np.percentile(chain, [16, 50, 84], axis=0)
    if log:
        log(f"   R {q[1, 0]:.1f} (+{q[2, 0] - q[1, 0]:.1f} -{q[1, 0] - q[0, 0]:.1f}) light-days, tilt {q[1, 1]:.1f}, brightening time {q[1, 2]:.0f} d, near/far weight {q[1, 3]:.2f}; best ln p {lp.max():.1f}; autocorrelation {act:.0f} steps")
    return dict(chain=chain, lnp=lp, best=chain[int(np.argmax(lp))], median=q[1], low=q[0], high=q[2], act=act)


def ruler() -> dict:
    """Apparent size of the ring, from the images taken before the blast wave arrived, light by light."""
    r = json.loads((C.WORK / "ringsize.json").read_text())
    early = [v for v in r.values() if v["day"] < 4400]
    out = {}
    for line in ("H-beta", "H-alpha", "[N II]", "[O III]"):
        v = [q for q in early if q["line"] == line]
        a, e = np.array([q["mean_radius"] for q in v]) * 1e3, np.array([q["e_a"] for q in v]) * 1e3
        w = 1 / e**2
        out[line] = dict(size=float((a * w).sum() / w.sum()), err=float(max(w.sum() ** -0.5, a.std(ddof=1) / np.sqrt(len(a)) if len(a) > 1 else 0)), images=len(v), days=[min(q["day"] for q in v), max(q["day"] for q in v)])
    dense = [out[k]["size"] for k in ("H-beta", "H-alpha", "[N II]")]
    out["adopted"] = dict(size=float(np.mean(dense)), err=15.0)
    return out


def run(log=print, steps: int = 5000) -> dict:
    image = image_weights()
    size = ruler()
    for k, v in size.items():
        log(f"ring in {k}: {v['size']:.0f} +- {v['err']:.0f} mas")
    rng = np.random.default_rng(5)
    res = dict(ruler=size, fits={}, near_far=[float(image[:45].mean()), float(image[135:].mean())])
    cases = {"free": dict(rise_max=120.0), "instant": dict(rise_max=0.04, tilt=None), "instant, tilt from images": dict(rise_max=0.04)}
    for source in ("ours", "published"):
        data = lines(source)
        for name, kw in cases.items():
            log(f"{source} fluxes, {name}:")
            s = sample(data, image, steps=steps, log=log, **kw)
            theta = rng.normal(size["adopted"]["size"], size["adopted"]["err"], len(s["chain"]))
            d = np.array([LT.distance_kpc(1.0, 1.0)]) * s["chain"][:, 0] / (theta / 1e3)
            q = np.percentile(d, [2.5, 16, 50, 84, 97.5])
            res["fits"][f"{source}, {name}"] = dict(names=NAMES, median=s["median"].tolist(), low=s["low"].tolist(), high=s["high"].tolist(), best=s["best"].tolist(), lnp=float(s["lnp"].max()), act=s["act"],
                                                    distance=q.tolist(), draws=s["chain"][:: max(len(s["chain"]) // 60, 1)][:60].tolist(), R_hist=np.histogram(s["chain"][:, 0], np.arange(190, 281, 2.0), density=True)[0].tolist(),
                                                    d_hist=np.histogram(d, np.arange(38, 60.1, 0.5), density=True)[0].tolist())
            log(f"   distance {q[2]:.1f} (+{q[3] - q[2]:.1f} -{q[2] - q[1]:.1f}) kpc")
            OUT.write_text(json.dumps(res, indent=1))
    # Turned round: the distance of the eclipsing binaries fixes the ring's true radius. How long did the gas take, then?
    d, e = T.ANSWERS["distance_eclipsing_binaries"]
    R = d / LT.distance_kpc(1.0, size["adopted"]["size"] / 1e3)
    known = (R, R * float(np.hypot(e / d, size["adopted"]["err"] / size["adopted"]["size"])))
    res["known"] = dict(radius=known)
    for source in ("ours", "published"):
        log(f"{source} fluxes, ring's radius known: {known[0]:.0f}+-{known[1]:.0f} light-days")
        s = sample(lines(source), image, steps=steps, log=log, known=known)
        res["known"][source] = dict(delay=np.percentile(s["chain"][:, 2], [16, 50, 84, 95]).tolist(), radius=np.percentile(s["chain"][:, 0], [16, 50, 84]).tolist(), tilt=float(s["median"][1]), lnp=float(s["lnp"].max()))
        log(f"   the gas needed {res['known'][source]['delay'][1]:.0f} days, less than {res['known'][source]['delay'][3]:.0f} (95%)")
    data = lines("ours")
    res["data"] = {n: dict(day=t.tolist(), flux=f.tolist(), err=e.tolist()) for n, (t, f, e) in zip(THREE, data)}
    OUT.write_text(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    run()
