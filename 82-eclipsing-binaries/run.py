"""Build the whole project with one command.

    python run.py            # fetch what is missing, every analysis step (cached steps
                             # reused), every figure, the explorer page,
                             # data/results.json and a summary
    python run.py --force    # recompute every analysis step
    python run.py --check    # also run the self-checks in test_physics.py

The first run downloads ~2.8 GB (TESS light curves, HARPS spectra, stellar models, SPHERE
images); after that everything runs offline. Computing everything takes 20 to 40 minutes with
six processes (B9_WORKERS) on a busy desktop machine; with the saved results in data/derived a
rerun takes about a minute.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as cfg  # before numpy: it sets one BLAS thread per process  # noqa: E402
import numpy as np  # noqa: E402

import literature as lit  # noqa: E402


def _default(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


class Steps:
    """Named steps with a cache file each."""

    def __init__(self, force: bool):
        self.force, self.t0 = force, time.time()

    def __call__(self, title: str, name: str, compute):
        path = cfg.DERIVED_DIR / f"{name}.json"
        print(f"== {title}", flush=True)
        if self.force or not path.exists():
            t = time.time()
            path.write_text(json.dumps(compute(), default=_default))
            print(f"   ({time.time() - t:.0f} s)", flush=True)
        return json.loads(path.read_text())


# --- AI Phoenicis: from fits to stars --------------------------------------------------------------

def spread(lc: dict, key: str) -> tuple[float, float]:
    """(largest shift among the analysis variants, scatter of the independent sector groups
    divided by the square root of their number)."""
    best = lc["subset"]["all"][key]
    skip = ("adopted", "SPOC's detrended light curve")
    var = max(abs(r[key] - best) for n, r in lc["variant"].items() if n not in skip)
    v = np.array([(r[key], r[key + "_err"]) for n, r in lc["subset"].items() if n != "all"])
    w = 1 / (v[:, 1] ** 2 + np.var(v[:, 0]))
    return float(var), float(w.sum() ** -0.5)


def ai_phe(lc: dict, var: dict) -> dict:
    """Masses, radii and everything derived, with statistical and systematic errors."""
    import eclipse as ec
    import fit_triple as ft
    import relations as rel

    names, chain, best, ps = ft.posterior()
    q = ft.summary(ps[::4])
    lcb = lc["subset"]["all"]
    out: dict = {"fit": q}
    vel = [r["derived"] for n, r in var.items() if n.startswith("velocities from") or n.startswith("without")
           or n in ("HARPS errors enlarged (+8 m/s)", "Gaia errors doubled")]
    sys_err = {k: max(abs(d[k] - var["adopted"]["derived"][k]) for d in vel)
               for k in ("M1", "M2", "m3", "K1", "K2", "a1_rsun", "P3", "e3", "mutual", "T3", "prec")}
    total = {k: float(np.hypot(q[k][1], sys_err[k])) for k in sys_err}
    out["systematic"], out["total"] = sys_err, total
    a, ea = q["a1_rsun"][0], total["a1_rsun"]
    for i in (1, 2):
        r = lcb[f"r{i}"]
        s_var, s_sec = spread(lc, f"r{i}")
        er = float(np.sqrt(lcb[f"r{i}_err"] ** 2 + s_var ** 2 + s_sec ** 2))
        out[f"r{i}"] = (r, er)
        out[f"R{i}"] = (a * r, a * r * float(np.hypot(er / r, ea / a)))
        M = q[f"M{i}"][0]
        R = out[f"R{i}"][0]
        out[f"M{i}"] = (M, total[f"M{i}"])
        out[f"logg{i}"] = (float(np.log10(cfg.GM_SUN * M / (R * cfg.R_SUN) ** 2 * 100)),
                           float(2 / np.log(10) * out[f"R{i}"][1] / R))
        T, eT = lit.MAXTED26[f"teff{i}"]
        L = R ** 2 * (T / cfg.TEFF_SUN) ** 4
        out[f"L{i}"] = (float(L), float(L * np.hypot(2 * out[f"R{i}"][1] / R, 4 * eT / T)))
    out["m3"] = (q["m3"][0], total["m3"])
    # ages of the two stars, each from its own mass and radius
    feh, efeh = -0.12, 0.05
    M, R = (out["M1"][0], out["M2"][0]), (out["R1"][0], out["R2"][0])
    base = rel.star_ages(M, R, feh)
    ages = {}
    for i in (1, 2):
        d = []
        for dm, dr, df in ((out[f"M{i}"][1], 0, 0), (0, out[f"R{i}"][1], 0), (0, 0, efeh)):
            m2 = tuple(x + (dm if j == i - 1 else 0) for j, x in enumerate(M))
            r2 = tuple(x + (dr if j == i - 1 else 0) for j, x in enumerate(R))
            d.append(rel.star_ages(m2, r2, feh + df)[f"star{i}"] - base[f"star{i}"])
        ages[f"star{i}"] = (base[f"star{i}"] / 1e9, float(np.sqrt(sum(x * x for x in d))) / 1e9)
    out["age_gyr"] = ages
    out["precession"] = precession_budget(out, lcb)
    # what the third star would look like
    import models
    tr = models.mist("solar").track(out["m3"][0], 0, models.TAMS)
    j = int(np.argmin(np.abs(tr["star_age"] - 4.4e9)))
    T3, R3 = 10 ** tr["log_Teff"][j], 10 ** tr["log_R"][j]
    ratio = {}
    for band, lam in (("TESS (0.79 um)", 0.79), ("H (1.63 um)", 1.63), ("K (2.18 um)", 2.18)):
        B = lambda T: 1 / np.expm1(14387.77 / (lam * T))
        pair = R[0] ** 2 * B(lit.MAXTED26["teff1"][0]) + R[1] ** 2 * B(lit.MAXTED26["teff2"][0])
        ratio[band] = float(R3 ** 2 * B(T3) / pair)
    out["third_star"] = dict(teff=float(T3), radius=float(R3), logL=float(tr["log_L"][j]), light_ratio=ratio)
    return out


def precession_budget(a: dict, lcb: dict) -> dict:
    """The slow turning of the 24.6-day ellipse: Einstein + the stars' bulges, against the value the
    three-star fit needs. Units: 1e-6 rad per orbit."""
    import eclipse as ec
    from velocities import _tsv

    q = a["fit"]
    e = q["e1"][0]
    gr = ec.relativistic_precession(q["P1"][0], q["K1"][0], q["K2"][0], e, np.radians(q["inc1"][0]))
    f = (1 + 1.5 * e ** 2 + e ** 4 / 8) / (1 - e ** 2) ** 5
    spin2 = ((1 + 7.5 * e ** 2 + 45 / 8 * e ** 4 + 5 / 16 * e ** 6)
             / ((1 + 3 * e ** 2 + 3 / 8 * e ** 4) * (1 - e ** 2) ** 1.5)) ** 2      # pseudo-synchronous
    coeff, k2 = [], []
    for i in (1, 2):
        ratio = a[f"M{3 - i}"][0] / a[f"M{i}"][0]
        coeff.append(2 * np.pi * a[f"r{i}"][0] ** 5 * (15 * ratio * f + spin2 * (1 + ratio) / (1 - e ** 2) ** 2))
        # Claret (2019): log k2 along tracks of 1.2 and 1.4 Msun, read where Teff and log g match
        T, g, M = np.log10(lit.MAXTED26[f"teff{i}"][0]), a[f"logg{i}"][0], a[f"M{i}"][0]
        val = {}
        for z in ("z0134", "z0042"):
            per_mass = []
            for m in ("1.20", "1.40"):
                rows = _tsv(cfg.RAW_DIR / "vizier" / f"claret2019_{z}_{m}.tsv")
                x = np.array([[float(r["log(Teff)"]), float(r["log(g)"]), float(r["logk2"])] for r in rows])
                j = int(np.argmin(((x[:, 0] - T) / 0.01) ** 2 + ((x[:, 1] - g) / 0.05) ** 2))
                per_mass.append(x[j, 2])
            val[z] = per_mass[0] + (M - 1.2) / 0.2 * (per_mass[1] - per_mass[0])
        w = (-0.12 - np.log10(0.0042 / 0.0134)) / (0 - np.log10(0.0042 / 0.0134))
        k2.append(w * val["z0134"] + (1 - w) * val["z0042"])
    bulges = [c * 10 ** k for c, k in zip(coeff, k2)]
    need = q["prec"][0] - gr * 1e6 - bulges[0] * 1e6
    return dict(einstein=gr * 1e6, bulge1=bulges[0] * 1e6, bulge2=bulges[1] * 1e6, logk2=k2,
                predicted=(gr + sum(bulges)) * 1e6, measured=(q["prec"][0], a["total"]["prec"]),
                logk2_star2_measured=(float(np.log10(need * 1e-6 / coeff[1])),
                                      float(a["total"]["prec"] / need / np.log(10))))


# --- CM Draconis --------------------------------------------------------------------------------------

def cm_dra(lc: dict) -> dict:
    import eclipse as ec
    import fit_cmdra as cm
    import velocities as vel

    ad, sec = lc["variant"]["adopted"], lc["sector"]
    eph, clock = cm.ephemeris(ad["eclipses"]), cm.clock(ad["eclipses"])
    inc, es = np.radians(ad["inc"]), ad["esinw"]
    mor = lit.MORALES09
    rv = vel.morales_cmdra()
    # e cos w at the time of the velocities, from the slow drift of the secondary's lag
    years = 2000 + (rv.t.mean() - 2451545.0) / 365.25 - np.mean([q[0] for q in clock["seasons"] if q[0] > 2015])
    lag = (eph["lag_s"] + clock["lag_drift"] * years) / (eph["period"] * 86400)
    ecosw_rv = float(np.pi / 2 * (lag - cm.LTT / np.pi))
    args = (mor["t0"][0], mor["period"][0], ecosw_rv, es, inc)
    fits = {f"errors + {j:g} km/s": cm.orbit_fit(rv, *args, jitter=j)
            for j in (0, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0)}
    fits["equal weights"] = cm.orbit_fit(rv, *args, equal=True)
    fits["errors + 1 km/s, e sin w = 0.005"] = cm.orbit_fit(rv, *args[:3], 0.005, inc, jitter=1.0)
    best = fits["errors + 1 km/s"]
    g, swapped = cm.gaia_orbit(eph["t0"], eph["period"], eph["ecosw"], es, inc)
    gaia = cm.orbit_fit(g, eph["t0"], eph["period"], eph["ecosw"], es, inc, jitter=2.0)
    out = dict(ephemeris={k: v for k, v in eph.items() if k not in ("res", "keep")}, inc=ad["inc"],
               velocity_fits=fits, gaia=gaia, gaia_swapped=swapped, gaia_epochs=g.n, clock=clock,
               velocity_year=float(2000 + (rv.t.mean() - 2451545.0) / 365.25), ecosw_velocities=ecosw_rv,
               forced=lc["forced"])
    # left free, the neighbours' light runs to a third of its known value, imitating spots: no error estimate
    skip = ("adopted", "neighbours' light +-0.6%")
    a = best["a"]
    ea = a * np.hypot(best["K1_err"], best["K2_err"]) / (best["K1"] + best["K2"])
    for i in (1, 2):
        s = np.array([r[f"r{i}"] for r in sec.values()])
        v = max(abs(r[f"r{i}"] - ad[f"r{i}"]) for n, r in lc["variant"].items() if n not in skip)
        er = float(np.hypot(v, s.std(ddof=1)))
        out[f"r{i}"] = (ad[f"r{i}"], er)
        out[f"R{i}"] = (a * ad[f"r{i}"], float(a * np.hypot(er, ad[f"r{i}"] * ea / a)))
        out[f"sector_scatter{i}"] = float(s.std(ddof=1))
    # errors of the masses: propagate K1 and K2 (M1 ~ K2 (K1 + K2)^2)
    K1, K2, e1, e2 = best["K1"], best["K2"], best["K1_err"], best["K2_err"]
    tot = K1 + K2
    out["M1"] = (best["M1"], best["M1"] * float(np.hypot(e1 * 2 / tot, e2 * (1 / K2 + 2 / tot))))
    out["M2"] = (best["M2"], best["M2"] * float(np.hypot(e2 * 2 / tot, e1 * (1 / K1 + 2 / tot))))
    rs = np.array([r["r1"] + r["r2"] for r in sec.values()])
    v = max(abs(r["r1"] + r["r2"] - ad["r1"] - ad["r2"]) for n, r in lc["variant"].items()
            if n not in skip)
    out["rsum"] = (ad["r1"] + ad["r2"], float(np.hypot(v, rs.std(ddof=1) / np.sqrt(rs.size))))
    out["mean_radius"] = (a * out["rsum"][0] / 2, float(a / 2 * np.hypot(out["rsum"][1], out["rsum"][0] * ea / a)))
    out["a"] = (a, float(ea))
    out["tilt_change"] = sin3i_test()
    # how fast does the ellipse turn? The clock gives (e sin w) x rate only
    x = np.array([r["esinw"] for r in sec.values()])
    e = float(np.hypot(eph["ecosw"], es))
    th = cm.theoretical_turn(out["M1"][0], out["M2"][0], ad["r1"], ad["r2"], K1, K2, e, inc)
    prod, dprod = clock["product"]
    lc_es = (float(x.mean()), float(x.std(ddof=1)))
    pub = lit.MARTIN24["e"][0] * np.sin(np.radians(lit.MARTIN24["omega"][0]))
    out["turning"] = dict(theory=th, product=(prod, dprod), esinw_light_curves=lc_es, esinw_joint=es,
                          esinw_velocities=cm.velocity_esinw(rv, ecosw_rv, inc),
                          esinw_needed=(prod / th["total"], dprod / th["total"]), esinw_published=float(pub),
                          rate_published=(prod / pub, dprod / pub),
                          rate_ours=(prod / lc_es[0], float(np.hypot(dprod / lc_es[0], prod * lc_es[1] / lc_es[0] ** 2))))
    return out


def sin3i_test() -> dict:
    """Could the different tilts of Morales (89.769) and Martin (89.5514) change the masses?"""
    f = lambda i: np.sin(np.radians(i)) ** -3
    return dict(percent=float(100 * (f(lit.MARTIN24["inc"][0]) / f(lit.MORALES09["inc"][0]) - 1)),
                needed_inc=float(np.degrees(np.arcsin((1 / 1.026) ** (1 / 3)))))


# --- The catalogue ----------------------------------------------------------------------------------------

def relations_step() -> dict:
    import relations as rel

    s = rel.debcat()
    tab = rel.mass_luminosity(s)
    life = rel.lifetimes()
    inf = rel.inflation(s)
    near = ~(inf["feh"] < rel.METAL_POOR)
    P, M = inf["period"][near], inf["mass"][near]
    out = dict(systems=s.n // 2, stars=s.n, main_sequence=int(rel.main_sequence(s).sum()),
               mass_error=float(np.nanmedian(s.logMe) * np.log(10)),
               radius_error=float(np.nanmedian(s.logRe) * np.log(10)),
               mass_range=[float(10 ** np.nanmin(s.logM)), float(10 ** np.nanmax(s.logM))],
               mass_luminosity=tab, metal_poor=rel.metal_poor_offset(s, tab))
    out["slopes"] = {f"{a}-{b}": rel.local_slope(life["mass"], life["life"], a, b)
                     for a, b in ((0.1, 0.6), (0.65, 1), (0.8, 1.3), (1, 2), (2, 5), (5, 10), (10, 30), (1, 10), (1, 30))}
    out["life"] = {f"{m:g}": dict(gyr=float(life["life"][i] / 1e9), burnt=float(life["burnt"][i]),
                                  fuel_clock=float(10 * life["mass"][i] / life["L_mean"][i]),
                                  brightening=float(life["L_tams"][i] / life["L_zams"][i]),
                                  until="exhausted" if life["exhausted"][i] else "1% left in the centre")
                   for m in (0.1, 0.2, 0.3, 0.5, 0.8, 1, 1.5, 2, 3, 5, 10, 20, 30)
                   for i in [int(np.argmin(np.abs(life["mass"] - m)))]}
    out["turnoff"] = {g: {f"{t:g}": rel.turnoff_mass(t, g) for t in (1.1e8, 6.5e8, 4e9, 7e9, 1.2e10)}
                      for g in ("solar", "metal-poor")}
    out["inflation"] = {}
    for w in ("mist", "bhac"):
        y = inf[w][near]
        k = np.isfinite(y)
        X = np.column_stack([np.ones(k.sum()), np.log10(P[k]), M[k]])
        rng = np.random.default_rng(3)
        sysn = inf["system"][near][k]
        idx = [np.flatnonzero(sysn == a) for a in np.unique(sysn)]
        boot = [np.linalg.lstsq(X[i], y[k][i], rcond=None)[0][1] for i in
                (np.concatenate([idx[j] for j in rng.integers(0, len(idx), len(idx))]) for _ in range(2000))]
        groups = {}
        for lo, hi in ((0.1, 0.45), (0.45, 0.65), (0.65, 0.8), (0.1, 0.8)):
            m = k & (M >= lo) & (M < hi)
            groups[f"{lo}-{hi}"] = dict(all=float(np.median(y[m])), n=int(m.sum()),
                                        close=float(np.median(y[m & (P < 3)])), n_close=int((m & (P < 3)).sum()),
                                        wide=float(np.median(y[m & (P >= 3)])), n_wide=int((m & (P >= 3)).sum()))
        out["inflation"][w] = dict(groups=groups, larger=float(np.mean(y[k] > 0)),
                                   rank=rel.spearman(P[k], y[k], sysn), systems=len(idx),
                                   per_dex=(float(np.linalg.lstsq(X, y[k], rcond=None)[0][1]), float(np.std(boot))))
    return out


def summary_lines(res: dict) -> list[str]:
    a, c, r = res["ai_phe"], res["cm_dra"], res["relations"]
    m20, m26 = lit.MAXTED20, lit.MARTIN24
    f = lambda v, d: f"{v[0]:.{d}f} +- {v[1]:.{d}f}"
    out = ["AI Phe                      this project         Maxted et al. 2020"]
    for k in ("M1", "M2", "R1", "R2"):
        out.append(f"  {k}                 {f(a[k], 4)}      {f(m20[k], 4)}")
    out += [f"  third star         {f(a['m3'], 3)} Msun, period {f(a['fit']['P3'], 1)} yr, tilt between the orbits "
            f"{f(a['fit']['mutual'], 1)} deg",
            f"  ages (Gyr)         star 1 {f(a['age_gyr']['star1'], 2)}, star 2 {f(a['age_gyr']['star2'], 2)} "
            f"(Kirkby-Kent 2016: 4.39 +- 0.32)",
            "CM Dra                      this project         Morales 2009         Martin 2024"]
    for k in ("M1", "M2", "R1", "R2"):
        out.append(f"  {k}                 {f(c[k], 4)}      {f(lit.MORALES09[k], 4)}      {f(m26[k], 5)}")
    out.append("Mass-luminosity slopes      this project         Eker et al. 2018")
    for q, e in zip(r["mass_luminosity"], lit.EKER18_MLR):
        out.append(f"  {q['lo']:5.2f}-{q['hi']:5.2f} Msun   {q['a']:.2f} +- {q['a_err']:.2f}         {e[2]:.2f} +- {e[3]:.2f}")
    return out


def analyse(force: bool = False) -> dict:
    """Every number of the project."""
    import fit_aiphe
    import fit_cmdra
    import fit_triple as ft
    import population
    import spectra
    import sphere

    step = Steps(force)
    res: dict = {}
    res["spectra"] = step("AI Phe: velocities from 36 HARPS spectra", "aiphe_harps_choices", spectra.run)
    lc = step("AI Phe: light curves of 8 TESS sectors", "aiphe_lightcurves", fit_aiphe.light_curve_fits)
    res["families"] = step("AI Phe: which way does the third star go round?", "aiphe_families", ft.families)
    start = ft.STARTS["backward A"]
    res["variants"] = step("AI Phe: one assumption changed at a time", "aiphe_variants", lambda: ft.variants(start))
    res["sampling"] = step("AI Phe: sampling the three-star model (7 to 20 min)", "aiphe_sampling",
                           lambda: ft.sample(start))
    res["ai_phe"] = step("AI Phe: masses, radii, age", "aiphe_final", lambda: ai_phe(lc, res["variants"]))
    res["future"] = step("AI Phe: the next 30,000 years", "aiphe_future", lambda: ft.future(res["ai_phe"]))
    res["image"] = step("AI Phe: is the third star in the images of 2018?", "aiphe_image", sphere.run)
    cm = step("CM Dra: light curves of 25 TESS sectors", "cmdra_lightcurves", fit_cmdra.light_curve_fits)
    res["cm_dra"] = step("CM Dra: masses, radii, clock", "cmdra_final", lambda: cm_dra(cm))
    res["relations"] = step("DEBCat: relations, lifetimes, swollen dwarfs", "relations", relations_step)
    res["population"] = step("Gaia: 2.4 million candidates", "population", population.summary)
    res["_lc"], res["_cm"] = lc, cm
    return res


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", action="store_true", help="recompute every analysis step")
    ap.add_argument("--check", action="store_true", help="also run test_physics.py")
    ap.add_argument("--no-fetch", action="store_true", help="do not look for missing downloads")
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    t0 = time.time()
    if not a.no_fetch:
        import fetch_data
        if fetch_data.main([]):
            return 1
    res = analyse(a.force)
    public = {k: v for k, v in res.items() if not k.startswith("_")}
    cfg.RESULTS_PATH.write_text(json.dumps(public, indent=1, default=_default))
    print("\n".join(summary_lines(res)))
    print("== Figures")
    import figures
    figures.make_all(res)
    print("== Explorer page")
    import explorer
    explorer.build(res)
    print(f"done in {(time.time() - t0) / 60:.1f} min")
    if a.check:
        import test_physics
        return test_physics.main()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
