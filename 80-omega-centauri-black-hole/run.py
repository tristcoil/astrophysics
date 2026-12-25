"""Build the whole project with one command.

    python run.py            # fetch what is missing, every analysis step (cached steps
                             # reused), every figure, the explorer page,
                             # data/results.json and a summary
    python run.py --force    # recompute the dispersion profiles, the Jeans models and the
                             # Kepler summary (the per-star Kepler grids are always reused)
    python run.py --check    # also run the self-checks in test_physics.py

The first run downloads ~1.3 GB (mostly the oMEGACat II astrometry and photometry
tables; Zenodo); after that everything runs offline. Cold, the Kepler grids take
2-3 hours on 10 cores (set I13_THREADS), the dispersion profiles ~5 minutes and the
Jeans models ~5 minutes; with the caches in data/cache a rerun takes about a minute.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as cfg  # noqa: E402
import literature as lit  # noqa: E402


def _step(name: str, t0: list) -> None:
    now = time.time()
    if t0:
        print(f"   ({now - t0[0]:.0f} s)", flush=True)
        t0[0] = now
    else:
        t0.append(now)
    if name:
        print(f"== {name}", flush=True)


def _default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.bool_,)):
        return bool(o)
    raise TypeError(type(o))


def _cached(path: Path, compute, force: bool):
    if path.exists() and not force:
        return json.loads(path.read_text())
    res = compute()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(res, default=_default))
    return json.loads(path.read_text())


def _kepler_variants():
    import kepler
    res = kepler.run_variants(verbose=True)
    return {k: {kk: vv for kk, vv in v.items() if kk != "pm"} for k, v in res.items()}


# --- omega Cen on the M-sigma relation (fits from I1) ---------------------------------------------

def msigma(disp: dict) -> dict | None:
    """sigma_e inside the half-light radius from our LOS RMS profile; I1's relations there."""
    if not cfg.MSIGMA_RESULTS.exists():
        return None
    import jeans as J
    r_e = lit.BAUMGARDT_FROZEN["rhl_pc"] / (cfg.DIST_KPC * 1e3) * 206264.80624709636
    los = disp["los"]
    lo, hi = np.asarray(los["r_lo"]), np.asarray(los["r_hi"])
    rms = np.array([r[0] for r in los["rms"]])
    use = hi <= r_e * 1.16                                # bins inside R_e (the last one straddles it)
    rmid = np.sqrt(np.maximum(lo, 0.5) * hi)
    sig_surf, _ = J.project(rmid, [], 0.0, J.nu(J.R_GRID))
    w = sig_surf * np.pi * (hi ** 2 - lo ** 2)
    sigma_e = float(np.sqrt(np.sum((w * rms ** 2)[use]) / np.sum(w[use])))
    fits = json.loads(cfg.MSIGMA_RESULTS.read_text())["fits"]
    out = dict(sigma_e=sigma_e, r_e_arcsec=r_e, n_bins=int(use.sum()), fits={}, predicted={})
    for key in ("kh13", "vdb16"):
        f = fits[key]
        out["fits"][key] = {k: f[k] for k in ("a", "b", "eps", "pivot", "n")}
        logm = f["a"] + f["b"] * math.log10(sigma_e / f["pivot"])
        out["predicted"][key] = dict(M=10 ** logm, eps=f["eps"])
    return out


# --- checks against the literature ---------------------------------------------------------------

def checks(res: dict) -> list:
    fs, mm, kv, jn = res["faststars"], res["minmass"], res["kepler"], res["jeans"]
    disp, alt = res["dispersion"], res["alternatives"]
    rows = []

    def row(item, ours, published, ref, agree, note=""):
        rows.append(dict(item=item, ours=ours, published=published, ref=ref, agree=agree, note=note))

    row("stars with PMs within 90\"", fs["n_with_pm_90"], lit.H24["n_all_within_90"], "H24",
        fs["n_with_pm_90"] == lit.H24["n_all_within_90"])
    row("high-quality main-sequence sample within 90\"", fs["n_hq_90"], lit.H24["n_hq_within_90"], "H24",
        abs(fs["n_hq_90"] / lit.H24["n_hq_within_90"] - 1) < 0.005, "0.1% fewer")
    row("fast stars within 3\"", fs["inner_names"], "ABCDEFG", "H24 ED Table 1", fs["inner_names"] == "ABCDEFG")
    row("... more than 3 sigma above the cut", fs["inner_robust_names"], "ACDEF", "H24",
        fs["inner_robust_names"] == "ACDEF")
    a = next(x for x in fs["inner_fast"] if x["name"] == "A")
    row("star A: speed on the sky (km/s)", f"{a['v']:.1f} +- {a['sv']:.1f}", "113.0 +- 1.1", "H24 ED Table 1",
        abs(a["v"] - 113.0) < 0.15)
    row("fast stars at 20-90\" (field)", fs["n_fast_20_90"], lit.H24["n_fast_20_90"], "H24",
        abs(fs["n_fast_20_90"] - lit.H24["n_fast_20_90"]) <= 2)
    row("field density (per arcsec^2)", round(fs["bg_density"], 5), 0.0026, "H24",
        abs(fs["bg_density"] - 0.0026) < 0.0003)
    row("chance of >= 5 robust field stars within 3\"", f"{fs['p_robust_by_chance']:.2e}", "1.7e-8", "H24",
        0.5 < fs["p_robust_by_chance"] / 1.7e-8 < 2)
    row("stars in the 3-10\" ring", fs["n_ring"], lit.H24["n_3_10"], "H24 ED Fig. 7",
        abs(fs["n_ring"] - lit.H24["n_3_10"]) <= 5)
    row("... of them fast (> 3 sigma)", fs["k_ring"], lit.H24["n_fast_3_10"], "H24 ED Fig. 7", False,
        "H24 report one (75.8 km/s at 9.5\"); the catalogue also has ID 474150, 63.8 +- 0.4 km/s at 6.3\"")
    h = mm["h24_condition"]
    row("least black-hole mass, H24 condition (Msun)", round(h["mass"]), lit.H24["mmin_5stars"], "H24 (corrected)",
        abs(h["mass"] / lit.H24["mmin_5stars"] - 1) < 0.03,
        f"position {mm['h24_minmass']['distance_from_ours']:.3f}\" from the corrected published one")
    row("... without the two most constraining stars", round(mm["drop_two_most_constraining"]["mass"]),
        lit.H24["mmin_drop2"], "H24", abs(mm["drop_two_most_constraining"]["mass"] / lit.H24["mmin_drop2"] - 1) < 0.03)
    hb = mm["centres"]["hb26"]
    row("floors at the HB26 position: star A, star F", f"{hb['floor_per_star']['A']:.0f}, {hb['floor_per_star']['F']:.0f}",
        "2.3e4, 3.0e4", "HB26 sec. 4.1",
        abs(hb["floor_per_star"]["A"] / 2.3e4 - 1) < 0.03 and abs(hb["floor_per_star"]["F"] / 3.0e4 - 1) < 0.03)
    mc = mm["centres"]["h24_mcmc"]
    row("at the H24 MCMC position: H24 condition, floor", f"{mc['mass_h24']:.0f}, {mc['mass_floor']:.0f}",
        "2.8e4, 4.0e4", "HB26", abs(mc["mass_h24"] / 2.8e4 - 1) < 0.03 and abs(mc["mass_floor"] / 4.0e4 - 1) < 0.03)
    b = kv["baseline"]
    row("Kepler posterior: median (1e4 Msun)", f"{b['m_med'] / 1e4:.2f} (+{(b['m_hi'] - b['m_med']) / 1e4:.2f} "
        f"-{(b['m_med'] - b['m_lo']) / 1e4:.2f})", "4.5 (+1.2 -0.7)", "HB26 Table 4",
        abs(b["m_med"] / 4.5e4 - 1) < 0.02)
    row("Kepler posterior: 99% lower bound (1e4 Msun)", round(b["m99"] / 1e4, 2), 3.2, "HB26", abs(b["m99"] / 3.2e4 - 1) < 0.03)
    n_var = sum(1 for k in lit.HB26_VARIANTS if k in kv)
    # to the printed digit: within half of it (0.05e4 Msun, 5 mas), plus a little for values
    # on a rounding edge -- 0.1% in mass (the grid's mass steps are 2.7%) and 1 mas in
    # position (the lattice is 50 mas); every such edge case is named in the note
    cols = (("median", "m_med", 0, 1e4, 0.05, lambda h: 0.05 + 1e-3 * h, "{:.4f}"),
            ("99%", "m99", 3, 1e4, 0.05, lambda h: 0.05 + 1e-3 * h, "{:.4f}"),
            ("east", "dx_med", 4, 1e-3, 5.0, lambda h: 6.0, "{:+.1f}"),
            ("north", "dy_med", 5, 1e-3, 5.0, lambda h: 6.0, "{:+.1f}"))
    pairs = [(k, q, kv[k][key] / unit, h_[i], half, tol, f)
             for k, h_ in lit.HB26_VARIANTS.items() if k in kv
             for q, key, i, unit, half, tol, f in cols]
    n_ok = sum(1 for k in lit.HB26_VARIANTS if k in kv
               and all(abs(o - h) <= tol(h) for kk, _, o, h, _, tol, _ in pairs if kk == k))
    edges = [f"{k} {q}: {f.format(o)} vs {h}" for k, q, o, h, half, tol, f in pairs
             if half < abs(o - h) <= tol(h)]
    misses = [f"{k} {q}: {f.format(o)} vs {h}" for k, q, o, h, half, tol, f in pairs if abs(o - h) > tol(h)]
    row("Kepler variants matching Table C1 (median, 99% bound, position; printed digits)",
        f"{n_ok} of {n_var}", f"{len(lit.HB26_VARIANTS)} variants", "HB26 Table C1",
        n_ok == n_var == len(lit.HB26_VARIANTS),
        "; ".join((["differ: " + "; ".join(misses)] if misses else [])
                  + (["on a rounding edge: " + "; ".join(edges)] if edges else [])))
    be = kv.get("_beta_eff")
    if be:
        row("anisotropy at the radii of the stars, input beta -0.3 and +0.5",
            f"{be['beta-0.3']['mean']:+.2f}, {be['beta+0.5']['mean']:+.2f}", "-0.3, +0.3",
            "HB26 sec. 5, app. B",
            abs(be["beta-0.3"]["mean"] + 0.3) < 0.05 and abs(be["beta+0.5"]["mean"] - 0.3) < 0.05,
            f"the cut e < 0.99 lowers it: input +0.3 gives {be['beta+0.3']['mean']:+.2f}, "
            f"the isotropic baseline {be['baseline']['mean']:+.2f}")
    if "no selection" in kv:
        ns = kv["no selection"]
        row("Kepler, no selection correction: median, 99% (1e4 Msun)",
            f"{ns['m_med'] / 1e4:.2f}, {ns['m99'] / 1e4:.2f}", "6.2, 3.5", "HB26 sec. 3",
            abs(ns["m_med"] / 6.2e4 - 1) < 0.02 and abs(ns["m99"] / 3.5e4 - 1) < 0.03)
    row("PM dispersion profile: ours / VI (median of 40 bins)", round(disp["pm_ratio_median"], 4), 1.0,
        "oMEGACat VI", abs(disp["pm_ratio_median"] - 1) < 0.005, "identical star counts in every bin")
    row("LOS dispersion profile: ours / VI (median)", round(disp["los_ratio_median"], 4), 1.0, "oMEGACat VI",
        abs(disp["los_ratio_median"] - 1) < 0.01)
    kd = disp["kin_dist"]
    row("kinematic distance, r < 100\" (pc)", f"{kd['d_inner']:.0f} +- {kd['e_inner']:.0f}", "5494 +- 61",
        "oMEGACat VI", abs(kd["d_inner"] - 5494) < 20,
        "VI's printed constant 210.51 should be 1000/4.74047 = 210.95 (0.2%)")
    e = alt["ejection"]
    row("ejection rate needed / stars it would put at 20-90\"", f"{e['rate_per_yr']:.4f} / {e['n_ring_expected']:.0f}",
        "0.004 / 117", "H24 Methods", abs(e["n_ring_expected"] - 117) < 2)
    fam = jn["families"]["constant beta + dark cluster"]
    row("Jeans + dark cluster: IMBH 3-sigma upper limit (Msun)", round(fam["limits"]["3sigma"]),
        "1.8e4 (vdMA10, 4.8 kpc); 6e3 (BH25)", "vdMA10; BH25", None,
        "newer, denser data; different tracer, distance and anisotropy treatment")
    row("central escape speed of the cluster (km/s)",
        f"{min(f['vesc0_inf'] for f in jn['families'].values()):.0f}-"
        f"{max(f['vesc0_inf'] for f in jn['families'].values()):.0f}", "62.2 (Baumgardt), ~68 (BH25)",
        "Baumgardt database; BH25", None, "our mass models are ~10% above 62, as BH25 found")
    nb = fam["no_bh"]
    row("extended dark cluster: mass, Plummer scale", f"{nb['m_dark']:.2g} Msun, {nb['a_dark_pc']:.2f} pc",
        "2-3e5 Msun, 1.5-2.2 pc (at 5.2 kpc)", "BH25", None, "same kind of component; ours smaller and lighter")
    return rows


def summary(res: dict) -> str:
    fs, mm, kv, jn, alt = res["faststars"], res["minmass"], res["kepler"], res["jeans"], res["alternatives"]
    b = kv["baseline"]
    fam = jn["families"]["constant beta + dark cluster"]
    lines = [
        "I13 -- an intermediate-mass black hole in omega Centauri?",
        f"  fast stars within 3\": {fs['inner_names']} (robust {fs['inner_robust_names']}); "
        f"chance coincidence {fs['p_robust_by_chance']:.1e}",
        f"  least mass (H24 condition) {mm['h24_condition']['mass']:,.0f} Msun; bound to the BH alone "
        f"{mm['floor_condition']['mass']:,.0f}",
        f"  Kepler posterior {b['m_med']:,.0f} (+{b['m_hi'] - b['m_med']:,.0f} -{b['m_med'] - b['m_lo']:,.0f}); "
        f"99% > {b['m99']:,.0f}",
        f"  Jeans + dark cluster: best {fam['limits']['best']:,.0f}, < {fam['limits']['3sigma']:,.0f} at 3 sigma; "
        f"HB26's 45,000 is Delta chi2 = {fam['marks']['HB26 median']['delta_chi2']:.1f} worse",
        f"  a dark cluster binding the stars must be smaller than "
        f"{alt['dark_cluster'].get('a_max_pc_3sigma', float('nan')):.3f} pc",
    ]
    if res.get("msigma"):
        ms = res["msigma"]
        lines.append(f"  sigma_e {ms['sigma_e']:.1f} km/s -> M-sigma (KH13) {ms['predicted']['kh13']['M']:,.0f} Msun")
    n_ok = sum(1 for c in res["checks"] if c["agree"])
    n_chk = sum(1 for c in res["checks"] if c["agree"] is not None)
    lines.append(f"  literature checks: {n_ok} of {n_chk} agree (see data/results.json)")
    for c in res["checks"]:
        if c["agree"] is False:
            lines.append(f"    differs: {c['item']}: ours {c['ours']} vs {c['published']} ({c['note']})")
    ex = res.get("explorer")
    if ex is not None:
        lines.append("  explorer page figures/omega_cen_explorer.html: "
                     + (f"arithmetic matches the Python over {ex['n_cases']} cases" if ex["verified"]
                        else "NOT verified (no node, or a mismatch)"))
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", action="store_true", help="recompute the cached analysis steps")
    ap.add_argument("--check", action="store_true", help="also run test_physics.py")
    args = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    force = args.force

    import alternatives
    import catalog
    import dispersion
    import explorer
    import faststars
    import fetch_data
    import figures
    import jeans
    import minmass

    t0: list = []
    _step("Data (cached files are not fetched again)", t0)
    fetch_data.main([])
    _step("Catalogue columns", t0)
    cat = catalog.load()
    _step("Fast stars", t0)
    fs = faststars.run(cat, verbose=False)
    _step("Least black-hole mass", t0)
    mm = minmass.run(cat, verbose=False)
    _step("Dispersion profiles", t0)
    disp = _cached(cfg.CACHE_DIR / "dispersion.json", lambda: dispersion.run(cat), force)
    _step("Jeans models", t0)
    jn = _cached(cfg.CACHE_DIR / "jeans.json", lambda: jeans.run(disp), force)
    _step("Kepler orbits (HB26 Table C1 variants)", t0)
    kv = _cached(cfg.CACHE_DIR / "kepler" / "variants.json", _kepler_variants, force)
    _step("Alternatives to one black hole", t0)
    alt = alternatives.run(cat, jn, verbose=False)
    _step("M-sigma", t0)
    res = dict(faststars=fs, minmass=mm, dispersion=disp, jeans=jn, kepler=kv, alternatives=alt,
               msigma=msigma(disp))
    res["checks"] = checks(res)
    cfg.RESULTS_PATH.write_text(json.dumps(res, default=_default))
    _step("Figures", t0)
    figures.main([])
    _step("Explorer page (its arithmetic checked against the Python under node)", t0)
    path = explorer.write()
    print(f"  wrote {path.relative_to(cfg.PROJECT_DIR)} ({path.stat().st_size / 1e3:.0f} kB)")
    res["explorer"] = explorer.verify()
    cfg.RESULTS_PATH.write_text(json.dumps(res, default=_default))
    _step("", t0)
    print()
    print(summary(res))
    if args.check:
        import test_physics
        return test_physics.main([])
    return 0


if __name__ == "__main__":
    sys.exit(main())
