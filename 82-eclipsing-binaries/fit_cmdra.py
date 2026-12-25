"""CM Draconis: two red dwarfs of 0.23 and 0.21 solar masses that eclipse every 1.27 days.

The fit is the same as AI Phe's, on 25 TESS sectors (2019-2024) with 768 eclipses. What differs:

* Both stars have spots and flares. A spot changes the shape of single eclipses, so the
  sector-to-sector scatter, not the photon noise, sets the error.
* Only the sum of the radii and the tilt are fixed by the light curves alone. The radius ratio and
  e sin w trade against each star's limb darkening: with two independent laws, e sin w = -0.005
  and +0.005 fit equally well. The stars are near-twins (20 K apart, same gravity), so we give them
  one common law; fits with separate laws are kept as variants and set the errors.
* The velocities are old (1980s) and were analysed twice in the literature with masses 2.6%
  apart. ``orbit_fit`` with different weights shows where the difference comes from.
"""

from __future__ import annotations

import json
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
import velocities as vel

NAME = "CM Dra"
P = lit.MORALES09["period"][0]
#: A primary eclipse in 2019: Morales' ephemeris carried forward 8,433 orbits. It arrives
#: 0.0203 h later than predicted by then (their period is 0.009 s per orbit too short).
T0 = lit.MORALES09["t0"][0] + 8433 * P + 0.0203 / 24
INTERVAL = P / 2 - 120.5 / 86400                      # secondaries come 2 min early (e cos w < 0)
CONTACT_H, WINDOW_H = (0.66, 0.66), (2.4, 2.4)
E_W = (0.0053, np.radians(107.9))                     # e, omega: only for priors and small terms
LTT = ec.light_time_angle(72.23, 77.95, E_W[0], np.radians(89.6))
THETA0 = dict(rsum=0.1300, k=0.952, cosi=0.0088, ecosw=E_W[0] * np.cos(E_W[1]),
              esinw=E_W[0] * np.sin(E_W[1]), light2=0.466)
SCALE = dict(rsum=1e-4, k=5e-3, cosi=1e-3, ecosw=1e-5, esinw=1e-3, light2=3e-3, ld1a=.02, ld1b=.05,
             ld2a=.02, ld2b=.05)
TWINS = dict(ld2a="ld1a", ld2b="ld1b")                # both stars share one limb-darkening law

#: The light of neighbouring stars inside TESS's large pixels is held at SPOC's estimate (2.6-3.1%).
#: Left free, the fit would push it far below what the known neighbours give, because it uses
#: this number to imitate starspots. Our own estimate from Gaia's star list is 18% lower.
VARIANTS: dict[str, dict] = {
    "adopted": {},
    "neighbours' light 18% lower": dict(crowd_factor=0.82),
    "neighbours' light +-0.6%": dict(added_err=0.006),
    "straight-line trends": dict(degree=(1, 1)),
    "quartic trends": dict(degree=(4, 4)),
    "limb darkening nearly free": dict(ld_width=5.0),
    "a law for each star": dict(twins=False, ld_width=5.0),
    "a law for each star, e sin w = 0.005": dict(twins=False, ld_width=5.0, esinw=(0.0050, 1e-6)),
    "SPOC's detrended light curve": dict(flux="pdc"),
    "narrow windows": dict(half=(1.6, 1.6)),
}


def build(sel=None, degree=(2, 2), ld_width=1.0, added_err=0.0005, flux="sap", half=WINDOW_H,
          crowd_factor=1.0, twins=True, esinw=(0.0, 0.02)):
    secs = [s for s in tess.load(NAME) if sel is None or s.sector in sel]
    win = tess.windows(NAME, secs, P, T0, INTERVAL, half, CONTACT_H, flux=flux, min_in=30)
    win = [w for w in win if w.n_in >= 36 and w.t.size > 0.8 * 2 * half[0] * 30]
    crowd = {s.sector: crowd_factor * (1.0 - s.header["CROWDSAP"]) if flux == "sap" else 0.0
             for s in secs}
    pri = dict(ecosw=(THETA0["ecosw"], 1e-4), esinw=esinw)
    th = {**THETA0, "k": 0.958, "esinw": 0.001 if esinw[0] == 0 else esinw[0]}
    u1, u2 = limb.quadratic(3125.0, 5.0)
    for s in ((1,) if twins else (1, 2)):
        pri[f"ld{s}a"], pri[f"ld{s}b"] = (u1, 0.08 * ld_width), (u2, 0.08 * ld_width)
        th[f"ld{s}a"], th[f"ld{s}b"] = 0.14, 0.65
    su = F.Setup(period=P, degree=degree, law=ec.QUADRATIC, ltt=LTT, exptime=120.0, grid_step=20.0,
                 c_prior=(0.03, added_err), priors=pri, tied=TWINS if twins else {})
    fit = F.EclipseFit(win, su, crowd=crowd)
    return fit, np.array([th[n] for n in fit.names]), np.array([SCALE[n] for n in fit.names])


def pack(fit: F.EclipseFit, th: np.ndarray, cov: np.ndarray, light: bool = False) -> dict:
    s = fit.summary(th)
    g = F.unpack(s["params"])
    res = [w.f - m["model"] for w, m in zip(fit.win, s["solve"]["win"])]
    out = dict(names=fit.names, theta=th.tolist(), err=np.sqrt(np.diag(cov)).tolist(),
               r1=float(g["r1"]), r2=float(g["r2"]), inc=float(np.degrees(g["inc"])),
               esinw=float(s["params"]["esinw"]), ld=[float(s["params"][k]) for k in ("ld1a", "ld1b", "ld2a", "ld2b")],
               light2=float(s["params"]["light2"]), n=int(sum(w.keep.sum() for w in fit.win)),
               n_ecl=len(fit.win), rms_ppm=float(1e6 * np.median(s["rms"])),
               added={str(k): float(v["c"][0]) for k, v in s["solve"]["sector"].items()})
    if not light:
        out["stack"] = F.stacked(fit, s, (2.0, 2.0), 0.04)
        out["eclipses"] = [dict(which=int(w.which), cycle=int(w.cycle), sector=int(w.sector),
                                t=float(fit.tmid[j] + m["shift"]), err=float(m["shift_err"]),
                                rms=float(1e6 * np.std(r[w.keep])))
                           for j, (w, m, r) in enumerate(zip(fit.win, s["solve"]["win"], res))]
    return out


def _job(job):
    kind, name, sel, kw = job
    fit, th, sc = build(sel, **kw)
    th, cov = fit.optimise(th, sc, one_sided=3.5, clip=5, iterations=3 if kind == "variant" else 4)
    return kind, name, pack(fit, th, cov, light=kind != "variant" or name != "adopted")


def light_curve_fits(verbose: bool = True) -> dict:
    sectors = [int(o.split("-")[1][1:]) for o in cfg.TESS_OBS[NAME]]
    jobs = [("variant", n, None, kw) for n, kw in VARIANTS.items()]
    jobs += [("sector", str(s), (s,), {}) for s in sectors]
    out: dict = {"variant": {}, "sector": {}}
    with ProcessPoolExecutor(cfg.N_WORKERS, mp_context=get_context("fork")) as pool:
        for kind, name, r in pool.map(_job, jobs):
            out[kind][name] = r
            if verbose:
                print(f"  {kind:8s}{name:38s} r1 {r['r1']:.5f} r2 {r['r2']:.5f} i {r['inc']:.3f} light2 "
                      f"{r['light2']:.4f} e sin w {r['esinw']:+.4f}  {r['n_ecl']} eclipses, rms {r['rms_ppm']:.0f} ppm",
                      flush=True)
    out["forced"] = forced_fits()
    return out


#: Same data, same weights, one condition changed: (common law?, e sin w held at).
FORCED = {"common law": (True, None), "common law, e sin w = 0.005": (True, 0.005),
          "separate laws": (False, None), "separate laws, e sin w = 0.005": (False, 0.005),
          "separate laws, e sin w = 0": (False, 0.0), "separate laws, e sin w = -0.005": (False, -0.005)}
_REF = None


def _reference():
    """Noise levels, eclipse times and kept points of the adopted fit, shared by all forced fits."""
    fit, th, sc = build(None, ld_width=5.0)
    th, _ = fit.optimise(th, sc, one_sided=3.5, clip=5, iterations=3)
    return dict(sigma=fit.sigma, tmid=fit.tmid, keep=[w.keep for w in fit.win], theta=fit.params(th))


def _forced_job(name: str) -> tuple[str, dict]:
    from scipy.optimize import least_squares

    twins, es = FORCED[name]
    fit, th, sc = build(None, ld_width=5.0, twins=twins)
    fit.sigma, fit.tmid = _REF["sigma"], _REF["tmid"].copy()
    for w, k in zip(fit.win, _REF["keep"]):
        w.keep = k
    start = dict(_REF["theta"])
    if es is not None:
        fit.su.fixed = {**fit.su.fixed, "esinw": es}
        sc = np.array([v for n, v in zip(fit.names, sc) if n != "esinw"])
        fit.names = [n for n in fit.names if n != "esinw"]
        fit.su.priors.pop("esinw")
    sol = least_squares(fit.residual_vector, [start[n] for n in fit.names], x_scale=sc, diff_step=1e-6 + 0 * sc,
                        ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=80)
    q = fit.summary(sol.x)
    p = q["params"]
    return name, dict(chi2=float(2 * sol.cost), r1=float(q["r1"]), r2=float(q["r2"]), esinw=float(p["esinw"]),
                      ld=[float(p[k]) for k in ("ld1a", "ld1b", "ld2a", "ld2b")],
                      n=int(sum(w.keep.sum() for w in fit.win)))


def forced_fits() -> dict:
    """How badly must the fit suffer, and what must the stars' limb darkening do, to allow other
    values of e sin w? chi2 values share one set of weights and points."""
    global _REF
    _REF = _reference()
    with ProcessPoolExecutor(min(cfg.N_WORKERS, len(FORCED)), mp_context=get_context("fork")) as pool:
        return dict(pool.map(_forced_job, FORCED))


# --- Times ------------------------------------------------------------------------------------

def ephemeris(ecl: list[dict]) -> dict:
    """Period, epoch and the secondary's lag from the TESS eclipse times (robust linear fit)."""
    c = np.array([e["cycle"] for e in ecl], float)
    w2 = np.array([e["which"] == 2 for e in ecl], float)
    t, s = np.array([e["t"] for e in ecl]), np.array([e["err"] for e in ecl])
    A = np.column_stack([np.ones(c.size), c, w2])
    keep = np.ones(c.size, bool)
    for _ in range(6):
        extra = 0.0
        x = np.linalg.lstsq(A[keep] / s[keep, None], t[keep] / s[keep], rcond=None)[0]
        r = t - A @ x
        extra = np.sqrt(max(0.0, np.var(r[keep]) - np.mean(s[keep] ** 2)))
        keep = np.abs(r) < 4 * np.hypot(s, extra)
    e = np.hypot(s, extra)
    cov = np.linalg.inv((A[keep] / e[keep, None]).T @ (A[keep] / e[keep, None]))
    # lag of the secondary -> e cos w: (t2 - t1)/P - 1/2 = (2/pi) e cos w, minus light travel
    lag = x[2] / x[1] - 0.5
    ltt = 2 * LTT / (2 * np.pi)
    return dict(t0=float(x[0] + cfg.BTJD0), period=float(x[1]), period_err=float(cov[1, 1] ** 0.5),
                t0_err=float(cov[0, 0] ** 0.5), lag_s=float((x[2] - x[1] / 2) * 86400),
                lag_err_s=float(cov[2, 2] ** 0.5 * 86400), ecosw=float(np.pi / 2 * (lag - ltt)),
                scatter_s=float(np.std(r[keep]) * 86400), n=int(keep.sum()), n_all=int(keep.size),
                extra_s=float(extra * 86400), res=[float(v * 86400) for v in r], keep=keep.tolist())


#: Error floor (s) of a season's mean time: spots shift all eclipses of a season together.
SEASON_FLOOR = 2.0
SEASONS = [(1973, 1976.4), (1976.4, 1980), (1990, 1996), (1996, 1997), (1997, 1998.5), (1998.5, 2000),
           (2000, 2001.5), (2001.5, 2004), (2004, 2006), (2006, 2009), (2019, 2020), (2020, 2020.6),
           (2022, 2022.55), (2022.55, 2023), (2024, 2024.5), (2024.5, 2025)]
WHITE_DWARF = dict(mass=0.63, sep_arcsec=26.0)        # WD 1633+572; Morales et al. 2009, sect. 3


def old_minima() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """200 eclipse times of 1973-2007 (Morales et al. 2009, table 7): BJD_TDB, error (d), kind."""
    from astropy import units as u
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    iers.conf.auto_max_age = None
    rows = vel._tsv(cfg.RAW_DIR / "vizier" / "morales2009_table7_minima.tsv")
    hj = np.array([float(r["HJED"]) for r in rows])
    err = np.array([float(r["e_(O-C)"]) for r in rows]) / 86400
    kind = np.array([2 if r["Type"] == "II" else 1 for r in rows])
    s = cfg.SYSTEMS[NAME]
    star = SkyCoord(s["ra"] * u.deg, s["dec"] * u.deg)
    t = Time(hj, format="jd", scale="tt", location=EarthLocation.from_geocentric(0, 0, 0, unit=u.m))
    d = t.light_travel_time(star, "barycentric") - t.light_travel_time(star, "heliocentric")
    return hj + d.to_value(u.day), err, kind


def moving_star_slowdown() -> tuple[float, float]:
    """Apparent lengthening of any period of a star that crosses the sky, dP/dt/P per year
    (Shklovskii 1970): mu^2 d / c. As the star moves sideways its distance grows faster and
    faster, so each eclipse has a little more extra way to go. Returns also mu (arcsec/yr)."""
    import csv

    with open(cfg.RAW_DIR / "gaia" / "targets_source_dr3.csv") as f:
        r = next(q for q in csv.DictReader(f) if q["source_id"] == str(cfg.SYSTEMS[NAME]["gaia"]))
    mu = np.hypot(float(r["pmra"]), float(r["pmdec"])) / 1e3
    d_au = 206264.806 ** 2 / (float(r["parallax"]) / 1e3) / 206264.806
    light_au_yr = cfg.C_LIGHT * cfg.YEAR / cfg.AU
    return float((mu / 206264.806) ** 2 * d_au / light_au_yr), float(mu)


def white_dwarf_limit(distance_pc: float = 14.86) -> float:
    """Largest dP/dt/P per year the white dwarf's pull can cause at its projected separation s:
    G M cos^2 q sin q / s^2 along the line of sight, greatest (0.385 G M / s^2) at q = 35 deg."""
    s = WHITE_DWARF["sep_arcsec"] * distance_pc
    return float(0.3849 * 4 * np.pi ** 2 * WHITE_DWARF["mass"] / s ** 2 / (cfg.C_LIGHT * cfg.YEAR / cfg.AU))


def clock(ecl: list[dict], floor: float = SEASON_FLOOR) -> dict:
    """Fifty years of eclipse times: is the period changing, does the ellipse turn?"""
    eph = ephemeris(ecl)
    k = np.array(eph["keep"])
    t_old, e_old, w_old = old_minima()
    t = np.concatenate([t_old, np.array([q["t"] for q in ecl])[k] + cfg.BTJD0])
    e = np.concatenate([np.hypot(e_old, 4 / 86400),
                        np.hypot(np.array([q["err"] for q in ecl])[k], eph["extra_s"] / 86400)])
    w = np.concatenate([w_old, np.array([q["which"] for q in ecl])[k]])
    P0 = eph["period"]
    base = eph["t0"] + np.where(w == 2, P0 / 2 + eph["lag_s"] / 86400, 0.0)
    cyc = np.round((t - base) / P0)
    oc = (t - base - cyc * P0) * 86400
    yr = 2000 + (t - 2451545.0) / 365.25
    rows = []
    for lo, hi in SEASONS:
        for which in (1, 2):
            m = (yr >= lo) & (yr < hi) & (w == which)
            if not m.any():
                continue
            s = e[m] * 86400
            good = np.abs(oc[m] - np.median(oc[m])) < 5 * s + 5
            q = 1 / s[good] ** 2
            rows.append(((q * yr[m][good]).sum() / q.sum(), which, (q * oc[m][good]).sum() / q.sum(),
                         np.hypot(q.sum() ** -0.5, floor), good.sum()))
    B = np.array(rows)
    y, sec, sg = B[:, 0] - 2010.0, (B[:, 1] == 2) * 1.0, B[:, 3]
    A = np.column_stack([np.ones(len(B)), y, sec, sec * y, 0.5 * y ** 2]) / sg[:, None]
    cov = np.linalg.inv(A.T @ A)
    x = cov @ (A.T @ (B[:, 2] / sg))
    err = np.sqrt(np.diag(cov))
    r = B[:, 2] / sg - A @ x
    sec_yr = cfg.YEAR
    # d(lag)/dt = -(2 P / pi) e sin w dw/dt: only the product of e sin w and the turning rate is seen
    to_product = np.degrees(P0 / 365.25) / (2 * P0 * 86400 / np.pi)       # s/yr -> degrees per orbit
    return dict(seasons=B.tolist(), coeff=x.tolist(), slowdown=float(x[4] / sec_yr),
                slowdown_err=float(err[4] / sec_yr), chi2=float(r @ r), n=len(B),
                lag_drift=float(x[3]), lag_drift_err=float(err[3]),
                product=(float(-x[3] * to_product), float(err[3] * to_product)), expected_slowdown=moving_star_slowdown()[0],
                proper_motion=moving_star_slowdown()[1], white_dwarf_limit=white_dwarf_limit(),
                einstein_deg_cycle=float(np.degrees(ec.relativistic_precession(P0, 72.23, 77.95, 0.0053,
                                                                               np.radians(89.54)))))


#: Internal-structure constants log k2 of the two stars from Baraffe et al. 1998 models, as given by
#: Morales et al. 2009.
LOG_K2 = (-0.95, -0.96)


def theoretical_turn(M1: float, M2: float, r1: float, r2: float, K1: float, K2: float, e: float, inc: float) -> dict:
    """How fast the ellipse should turn (degrees per orbit): relativity + the stars' bulges (raised by
    each other and by their rotation, one turn per orbit)."""
    gr = ec.relativistic_precession(P, K1, K2, e, inc)
    c = [r1 ** 5 * (15 * M2 / M1 + 1 + M2 / M1), r2 ** 5 * (15 * M1 / M2 + 1 + M1 / M2)]
    tides = 2 * np.pi * sum(q * 10 ** k for q, k in zip(c, LOG_K2))
    return dict(einstein=float(np.degrees(gr)), bulges=float(np.degrees(tides)), total=float(np.degrees(gr + tides)))


# --- Velocities -----------------------------------------------------------------------------------

def velocity_esinw(rv: vel.RV, ecosw: float, inc: float, jitter: float = 1.0) -> tuple[float, float]:
    """e sin w from the shape of the velocity curves alone: the minimum of chi2 and its error, scaled to
    the actual scatter."""
    m = lit.MORALES09
    g = np.arange(-0.02, 0.0201, 0.001)
    c = np.array([orbit_fit(rv, m["t0"][0], m["period"][0], ecosw, x, inc, jitter=jitter)["chi2_red"] for x in g])
    a, b, _ = np.polyfit(g, c / c.min() * (2 * rv.n - 3), 2)
    return float(-b / (2 * a)), float(a ** -0.5)



def orbit_fit(rv: vel.RV, t0: float, period: float, ecosw: float, esinw: float, inc: float,
              jitter: float = 0.0, equal: bool = False, clip: float | None = None) -> dict:
    """K1, K2 and the systemic velocity by linear least squares; e, omega and timing are known
    from the eclipses. ``jitter`` is added to the printed errors in quadrature (km/s);
    ``equal`` ignores the printed errors."""
    e, w = np.hypot(ecosw, esinw), np.arctan2(esinw, ecosw)
    s1, s2 = np.hypot(rv.s1, jitter), np.hypot(rv.s2, jitter)
    if equal:
        s1, s2 = np.full(rv.n, 1.0), np.full(rv.n, 1.0)
    use = np.ones(rv.n, bool)
    for _ in range(5):
        d = F.VelocityData(rv.t[use], rv.v1[use], s1[use], rv.v2[use], s2[use], t0, fit_shift=False,
                           common_gamma=True, rho=rv.rho[use])
        q = d.solve(period, e, w, inc, want=True)
        if clip is None:
            break
        tp = ec.time_of_periastron(t0, period, e, w, inc)
        f, _ = ec.radial_velocity(rv.t, tp, period, e, w, 1., 1., 0., 0.)
        z = np.maximum(np.abs(rv.v1 - q["g1"] - q["K1"] * f) / s1, np.abs(rv.v2 - q["g1"] + q["K2"] * f) / s2)
        new = z < clip
        if np.array_equal(new, use):
            break
        use = new
    cov = q["cov"] * (q["chi2"] / (2 * use.sum() - 3))        # scaled to the actual scatter
    m = ec.masses_radii(period, q["K1"], q["K2"], e, inc)
    return dict(K1=q["K1"], K2=q["K2"], K1_err=float(cov[1, 1] ** 0.5), K2_err=float(cov[2, 2] ** 0.5),
                gamma=q["g1"], gamma_err=float(cov[0, 0] ** 0.5), rms1=float(np.std(q["r1"])),
                rms2=float(np.std(q["r2"])), chi2_red=float(q["chi2"] / (2 * use.sum() - 3)),
                n=int(use.sum()), M1=float(m["M1"]), M2=float(m["M2"]), a=float(m["a_rsun"]))


def gaia_orbit(t0: float, period: float, ecosw: float, esinw: float, inc: float) -> tuple[vel.RV, int]:
    """Gaia DR4 epochs with the right star attached to each velocity: the eclipse clock tells
    which star approaches."""
    g = vel.gaia_dr4(NAME)
    e, w = np.hypot(ecosw, esinw), np.arctan2(esinw, ecosw)
    tp = ec.time_of_periastron(t0, period, e, w, inc)
    f, _ = ec.radial_velocity(g.t, tp, period, e, w, 1., 1., 0., 0.)
    swap = np.sign(g.v1 - g.v2) != np.sign(f)
    v1, v2 = np.where(swap, g.v2, g.v1), np.where(swap, g.v1, g.v2)
    s1, s2 = np.where(swap, g.s2, g.s1), np.where(swap, g.s1, g.s2)
    return vel.RV(NAME, g.source, g.t, v1, s1, v2, s2, g.rho), int(swap.sum())


if __name__ == "__main__":
    import time

    t0 = time.time()
    r = light_curve_fits()
    (cfg.DERIVED_DIR / "cmdra_lightcurves.json").write_text(json.dumps(r))
    eph = ephemeris(r["variant"]["adopted"]["eclipses"])
    print({k: v for k, v in eph.items() if k not in ("res", "keep")}, f"{time.time() - t0:.0f} s")
    print({k: v for k, v in clock(r["variant"]["adopted"]["eclipses"]).items() if k not in ("seasons",)})
