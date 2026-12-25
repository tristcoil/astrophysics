"""AI Phoenicis, step 1: the light curves of eight TESS sectors.

Every eclipse is cut out of the light curve together with the hours around it. All of them
share one shape (radii, tilt, light ratio, limb darkening); each has its own middle time and
its own slow trend. The fit returns

* r1 + r2, k = r2/r1 and the inclination, i.e. the radii in units of the orbit's size;
* the middle of every eclipse, which ``triple.py`` turns into the story of the third star;
* the inclination seen in each sector, a test of whether the orbital plane is tipping.

How far to trust the error bars: the eight sectors are eight independent measurements, so
their scatter shows the real error. The analysis choices (trend shape, limb-darkening law,
which of SPOC's two light curves...) are varied one at a time.
"""

from __future__ import annotations

import sys
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numpy as np

import eclipse as ec
import fitting as F
import limb
import literature as lit
import tess

NAME = "AI Phe"
P = lit.MAXTED26["period"][0]
T0 = lit.MAXTED26["t0"][0]                   # BJD_TDB, 2020-09-07: cycle 0
INTERVAL = 11.25983                          # d, primary -> next secondary, only to place windows
CONTACT_H = (7.6, 10.5)                      # half the duration of each eclipse, hours
WINDOW_H = (16.0, 19.0)                      # half-width of the data window, hours
#: Light-travel phase: the K1, K2 and shape of the published orbit are ample (4.5 s effect).
LTT = ec.light_time_angle(51.164, 49.110, 0.1873, np.radians(88.358))

#: Priors on the orbit's shape. e cos w cannot come from one eclipse's shape, so it is held near
#: the value the eclipse spacing gives; e sin w comes from the velocities (see triple.py).
ECOSW = (-0.06517, 0.0003)
ESINW = (0.17555, 0.00030)
#: Light that is not eclipsed: SPOC's estimate for the neighbours, plus 0.2 +- 0.2% for the
#: third star, an M dwarf of 0.41 solar masses (triple.py).
THIRD_STAR_LIGHT, ADDED_ERR = 0.002, 0.003

THETA0 = dict(rsum=0.0989, k=1.629, cosi=0.02866, ecosw=ECOSW[0], esinw=ESINW[0], light2=0.569)
SCALE = dict(rsum=1e-4, k=2e-3, cosi=1e-4, ecosw=1e-4, esinw=5e-4, light2=1e-3)

T_EFF, LOGG, FEH = (6199.0, 5094.0), (4.002, 3.598), -0.12


def ld_setup(law: int, width: float = 1.0) -> tuple[dict, dict, dict]:
    """Priors, starting values and step sizes of the limb-darkening numbers."""
    fn = limb.power2 if law == ec.POWER2 else limb.quadratic
    a1, b1 = fn(T_EFF[0], LOGG[0], FEH)
    a2, b2 = fn(T_EFF[1], LOGG[1], FEH)
    sa, sb = (0.02, 0.05) if law == ec.POWER2 else (0.05, 0.05)
    pri = dict(ld1a=(a1, sa * width), ld1b=(b1, sb * width), ld2a=(a2, sa * width),
               ld2b=(b2, sb * width))
    return pri, {k: v[0] for k, v in pri.items()}, dict(ld1a=.01, ld1b=.02, ld2a=.01, ld2b=.02)


#: One analysis choice changed at a time.
VARIANTS: dict[str, dict] = {
    "adopted": {},
    "no third star's light": dict(third=0.0),
    "stray light free (0-3%)": dict(added_err=0.02),
    "limb darkening nearly free": dict(ld_width=5.0),
    "quadratic limb darkening": dict(law=ec.QUADRATIC),
    "straight-line trends": dict(degree=(1, 1)),
    "quadratic trends": dict(degree=(2, 2)),
    "quartic trends": dict(degree=(4, 4)),
    "sky background fitted too": dict(use_bkg=True),
    "narrow windows": dict(half=(11.0, 14.0)),
    "wide windows": dict(half=(22.0, 25.0)),
    "SPOC's detrended light curve": dict(flux="pdc"),
    "no velocity prior on e sin w": dict(esinw=(0.1755, 0.02)),
    "light travel time ignored": dict(ltt=0.0),
}

#: Independent subsets: every one holds at least one good primary and one good secondary.
SUBSETS: dict[str, tuple[int, ...]] = {
    "all": (2, 29, 69, 96, 103, 104, 105, 106),
    "2": (2,), "29+69": (29, 69), "96+103": (96, 103), "104": (104,), "105": (105,), "106": (106,),
}


def build(sel: tuple[int, ...], half=WINDOW_H, flux="sap", degree=(3, 3), law=ec.POWER2, ld_width=1.0,
          third=THIRD_STAR_LIGHT, added_err=ADDED_ERR, use_bkg=False, esinw=ESINW, ltt=LTT,
          secs=None) -> tuple[F.EclipseFit, np.ndarray, np.ndarray]:
    """Windows + set-up + starting point for one fit."""
    secs = [s for s in (secs or tess.load(NAME)) if s.sector in sel]
    win = tess.windows(NAME, secs, P, T0, INTERVAL, half, CONTACT_H, flux=flux)
    crowd = {s.sector: 1.0 - s.header["CROWDSAP"] + third for s in secs}
    if flux == "pdc":                       # PDCSAP has the neighbours' light removed already
        crowd = {s.sector: third for s in secs}
    pri, ld0, lds = ld_setup(law, ld_width)
    su = F.Setup(period=P, degree=degree, law=law, ltt=ltt, use_bkg=use_bkg,
                 c_prior=(0.0073, added_err), priors=dict(ecosw=ECOSW, esinw=esinw, **pri))
    fit = F.EclipseFit(win, su, crowd=crowd)
    th, sc = {**THETA0, **ld0}, {**SCALE, **lds}
    return fit, np.array([th[n] for n in fit.names]), np.array([sc[n] for n in fit.names])


def red_noise_factor(res: np.ndarray, keep: np.ndarray, block: int = 30) -> float:
    """How much larger the scatter of ``block``-point means is than for pure white noise.
    30 cadences = 1 hour, about the length of an eclipse's steep flanks."""
    r = np.where(keep, res, np.nan)
    n = r.size // block
    if n < 6:
        return 1.0
    b = np.nanmean(r[:n * block].reshape(n, block), axis=1)
    return float(max(1.0, np.nanstd(b) * np.sqrt(block) / np.nanstd(r)))


def pack(fit: F.EclipseFit, th: np.ndarray, cov: np.ndarray) -> dict:
    """Everything worth keeping from one fit, as plain numbers."""
    s = fit.summary(th)
    g = F.unpack(s["params"])
    names, err = fit.names, np.sqrt(np.diag(cov))
    # errors of derived radii from the covariance
    rs, k = s["params"]["rsum"], s["params"]["k"]
    i, j = names.index("rsum"), names.index("k")
    J1 = np.array([1 / (1 + k), -rs / (1 + k) ** 2])
    J2 = np.array([k / (1 + k), rs / (1 + k) ** 2])
    c2 = cov[np.ix_([i, j], [i, j])]
    ci, sc = names.index("cosi"), np.sin(g["inc"])
    ecl = []
    for q, (w, m) in enumerate(zip(fit.win, s["solve"]["win"])):
        res = w.f - m["model"]
        beta = red_noise_factor(res, w.keep)
        ecl.append(dict(label=w.label, sector=int(w.sector), which=int(w.which), cycle=int(w.cycle),
                        t=float(fit.tmid[q] + m["shift"]), err=float(m["shift_err"] * beta), beta=beta,
                        frac=float(w.n_in / w.n_exp), rms_ppm=float(1e6 * np.std(res[w.keep]))))
    return dict(names=names, theta=[float(v) for v in th], err=[float(v) for v in err],
                cov=cov.tolist(), r1=float(g["r1"]), r2=float(g["r2"]),
                r1_err=float(np.sqrt(J1 @ c2 @ J1)), r2_err=float(np.sqrt(J2 @ c2 @ J2)),
                inc=float(np.degrees(g["inc"])), inc_err=float(np.degrees(err[ci] / sc)),
                e=float(g["e"]), omega=float(np.degrees(g["omega"])), chi2=float(s["chi2"]),
                n=int(sum(w.keep.sum() for w in fit.win)), eclipses=ecl,
                added={str(k): [float(v["c"][0]), float(v["c_err"][0])]
                       for k, v in s["solve"]["sector"].items()},
                rms_ppm=float(np.median([e["rms_ppm"] for e in ecl])))


def run_one(job: tuple[str, str, tuple[int, ...], dict]) -> tuple[str, str, dict]:
    kind, name, sel, kw = job
    fit, th, sc = build(sel, **kw)
    th, cov = fit.optimise(th, sc)
    out = pack(fit, th, cov)
    if name == "all":
        out["stack"] = F.stacked(fit, fit.summary(th), WINDOW_H, 0.25)
    return kind, name, out


def model_curve(best: dict, which: int, half_h: float, step_s: float = 60.0) -> tuple[np.ndarray, np.ndarray]:
    """The fitted eclipse on a fine grid: hours from the middle, flux (1 outside)."""
    su = F.Setup(period=P, ltt=LTT, grid_step=step_s)
    x, m = F.shape_grid(dict(zip(best["names"], best["theta"])), su, which, half_h / 24)
    return 24 * x, m


def totality_margin(r: dict) -> dict:
    """How narrowly star 1 vanishes completely at primary eclipse: (r2 - r1 - closest approach of
    the centres) / (2 r1), and how many minutes the total phase lasts."""
    th = np.array(r["theta"])
    vel = lambda q, e2: 2 * np.pi / (P * 24) * (1 + q["esinw"]) / np.sqrt(1 - e2)

    def f(t):
        q = dict(zip(r["names"], t))
        r1 = q["rsum"] / (1 + q["k"])
        r2 = q["rsum"] - r1
        e2 = q["ecosw"] ** 2 + q["esinw"] ** 2
        b = q["cosi"] * (1 - e2) / (1 + q["esinw"])
        return (r2 - r1 - b) / (2 * r1), 120 * np.sqrt(max((r2 - r1) ** 2 - b ** 2, 0)) / vel(q, e2)

    J = np.array([(f(th + d)[0] - f(th - d)[0]) / 2e-6 for d in np.eye(th.size) * 1e-6])
    m, minutes = f(th)
    return dict(margin=float(m), err=float(np.sqrt(J @ np.array(r["cov"]) @ J)), minutes=float(minutes))


def inclinations(best: dict, secs=None) -> list[dict]:
    """Tilt of the orbit, sector by sector: everything about the stars held at the adopted
    solution, only cos i (and each eclipse's trend, time and stray light) free."""
    fixed = {n: v for n, v in zip(best["names"], best["theta"]) if n != "cosi"}
    out = []
    for sel in ((2,), (29,), (69,), (96,), (103,), (104,), (105,), (106,)):
        fit, th, sc = build(sel, secs=secs)
        fit.su.fixed, fit.su.priors = fixed, {}
        fit.names = ["cosi"]
        x, cov = fit.optimise([best["theta"][best["names"].index("cosi")]], [1e-4])
        p = pack_inclination(fit, x, cov)
        out.append(dict(sectors=list(sel), **p))
    return out


def pack_inclination(fit, x, cov) -> dict:
    s = fit.summary(x)
    beta = max(red_noise_factor(w.f - m["model"], w.keep) for w, m in zip(fit.win, s["solve"]["win"]))
    inc = float(np.degrees(np.arccos(x[0])))
    err = float(np.degrees(np.sqrt(cov[0, 0]) / np.sqrt(1 - x[0] ** 2)) * beta)
    return dict(t=float(np.mean([w.tc for w in fit.win])), inc=inc, err=err, beta=float(beta),
                labels=[w.label for w in fit.win])


def light_curve_fits(verbose: bool = True) -> dict:
    """All subsets and all variants, in parallel."""
    jobs = [("subset", n, s, {}) for n, s in SUBSETS.items()]
    jobs += [("variant", n, SUBSETS["all"], kw) for n, kw in VARIANTS.items() if kw]
    out: dict = {"subset": {}, "variant": {}}
    with ProcessPoolExecutor(cfg.N_WORKERS, mp_context=get_context("fork")) as pool:
        for kind, name, r in pool.map(run_one, jobs):
            out[kind][name] = r
    out["variant"]["adopted"] = out["subset"]["all"]
    out["inclination"] = inclinations(out["subset"]["all"])
    if verbose:
        for kind in ("subset", "variant"):
            for name, r in out[kind].items():
                th = dict(zip(r["names"], r["theta"]))
                print(f"  {kind:8s}{name:32s} r1 {r['r1']:.6f}({1e6 * r['r1_err']:.0f}) r2 {r['r2']:.6f}"
                      f"({1e6 * r['r2_err']:.0f}) k {th['k']:.4f} i {r['inc']:.4f} e sin w "
                      f"{th['esinw']:.4f}  rms {r['rms_ppm']:.0f} ppm")
        for r in out["inclination"]:
            print(f"  sector {r['sectors'][0]:3d}: i = {r['inc']:.4f} +- {r['err']:.4f}  {r['labels']}")
    return out


if __name__ == "__main__":
    import json
    import time
    t0 = time.time()
    res = light_curve_fits()
    (cfg.DERIVED_DIR / "aiphe_lightcurves.json").write_text(json.dumps(res))
    print(f"{time.time() - t0:.0f} s")
