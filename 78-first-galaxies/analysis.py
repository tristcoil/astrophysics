"""J8 results: every number the README quotes, recomputed from data/derived and set
beside the published value it should reproduce. Writes ``results.json``.

    python analysis.py

The checks, in the order of the README:

* survey: the area covered by all eight core filters and the 5-sigma depths,
  against the JADES DR5 papers (Johnson et al. 2026; Robertson et al. 2026);
* selection: our cut-flow against Whitler et al. (2025), who used the same cuts
  on the same catalogue, and the purity of the samples where spectra exist;
* recovery of the spectroscopically confirmed galaxies: how many of them the
  automated selection finds, against how many the completeness simulation
  expects it to find -- a test of the simulation with real galaxies;
* GS-z14-0, the record holder that our cuts miss, and why;
* photometric redshifts against spectroscopic ones;
* the prism break fits against emission-line redshifts, with the spectra that
  had to be set aside (wrong object or a blend);
* GN-z11's systemic redshift and line fluxes against Bunker et al. (2023);
* the UV luminosity function: our bins, the same bins as Whitler et al. (2025),
  and how far data and model sit apart at M_UV ~ -20;
* the redshift records on the D3 cosmology's clock.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402

RESULTS_JSON = C.PROJECT_DIR / "results.json"
LIT = C.PROJECT_DIR / "literature"
FIELD_NAME = {"goods-s": "GOODS-S", "goods-n": "GOODS-N"}
#: windows of the selection and the spectroscopic redshifts each is meant for
WINDOW_Z = {"F115W": (8.5, 12.0), "F150W": (12.0, 16.0), "F200W": (16.0, 22.5)}


def _derived(name: str):
    return json.loads((C.DERIVED_DIR / name).read_text())


def _csv(name: str):
    import pandas as pd
    return pd.read_csv(LIT / name)


# --- survey --------------------------------------------------------------------------------

def survey_checks() -> dict:
    s = _derived("survey.json")
    facts = _csv("jades_dr5_facts.csv")
    out = {}
    for field in C.FIELDS:
        f = s["fields"][field]
        row = facts[(facts.quantity == "area covered by all 8 core JADES filters")
                    & (facts.field == FIELD_NAME[field])]
        depth = {}
        for band in ("F090W", "F115W", "F150W", "F200W", "F277W", "F356W", "F444W"):
            q = facts[facts.quantity.str.startswith(f"5-sigma point-source depth {band} ")
                      & (facts.field == FIELD_NAME[field])]
            ours = f["median_depth_all_cells"].get(band)
            if q.empty or ours is None:
                continue
            pub = float(q.value.iloc[0])
            depth[band] = {"ours": round(ours, 3), "robertson2026": pub,
                           "difference": round(ours - pub, 3)}
        out[field] = {"area_core8_arcmin2": round(f["area_core8"], 1),
                      "area_core8_johnson2026": float(row.value.iloc[0]) if len(row) else None,
                      "depth_5sigma_ab": depth,
                      "max_abs_depth_difference": max(abs(d["difference"]) for d in depth.values())}
    return out


# --- selection ---------------------------------------------------------------------------

def selection_checks() -> dict:
    import selection as S
    sel = S.run()
    out = {}
    for kind in S.ORDER:
        tot = {k: sum(sel["fields"][f]["cutflow"][kind][k] for f in C.FIELDS)
               for k in ("neighbour", "pz", "not_lower_z")}
        w = S.WHITLER_COUNTS[kind]
        spec = [o["spec"] for f in C.FIELDS for o in sel["fields"][f]["objects"][kind] if "spec" in o]
        zs = np.array([x["z_spec"] for x in spec])
        out[kind] = {"after_colour_cuts": tot["neighbour"], "after_pz": tot["pz"],
                     "final": tot["not_lower_z"],
                     "whitler2025": {"after_colour_cuts": w[0], "after_pz_and_specz": w[1],
                                     "final_after_inspection": w[2]},
                     "n_with_dr4_specz": int(zs.size),
                     "n_specz_above_7": int((zs > 7).sum()),
                     "specz_range": [float(zs.min()), float(zs.max())] if zs.size else None}
    n_spec = sum(v["n_with_dr4_specz"] for v in out.values())
    n_hi = sum(v["n_specz_above_7"] for v in out.values())
    out["purity_where_spectra_exist"] = {"n": n_spec, "n_at_z_above_7": n_hi}
    return out


# --- does the selection find the confirmed galaxies? ----------------------------------------

def confirmed_recovery() -> dict:
    """Real galaxies with spectroscopic redshifts (DR4 flags A-C) inside the selection
    windows: how many the automated cuts select, against the number the completeness
    simulation predicts for galaxies of their redshift and brightness."""
    import catalog as K
    import completeness as CM
    import lf as L
    import selection as S
    sel = S.run()
    specz = S.dr4_specz()
    grid = CM.band_ratio_grid()
    loss = float(np.median(CM.aperture_loss_sample()))
    rows = []
    masks = {}
    for field in C.FIELDS:
        cat = K.catalog(field)
        ids = np.asarray(cat["ID"])
        g = CM.load(field)
        chosen = {k: {o["id"] for o in sel["fields"][field]["objects"][k]} for k in S.ORDER}
        arrays = S.catalogue_arrays(cat)
        masks[field] = {k: S.dropout_mask(cat, k, arrays=arrays) for k in S.ORDER}
        for (f, i), info in specz.items():
            z = info["z_spec"]
            if f != field or not (WINDOW_Z["F115W"][0] <= z < WINDOW_Z["F150W"][1]):
                continue
            j = int(np.searchsorted(ids, i))
            if j >= ids.size or ids[j] != i:
                continue
            kind = "F115W" if z < 12.0 else "F150W"
            m = L.muv_total(cat, [j], L.UV_BAND[kind], grid=grid, loss_median=loss)(0, z)["muv"]
            iz = int(np.searchsorted(g["z_edges"], z)) - 1
            im = int(np.clip(np.searchsorted(g["m_edges"], m) - 1, 0, g["m_edges"].size - 2))
            p = float(sum(g[f"{k}_c"][iz, im] for k in S.ORDER)) if np.isfinite(m) else 0.0
            found = [k for k in S.ORDER if i in chosen[k]]
            first_fail = None
            if not found:
                crit = masks[field][kind]["criteria"]
                for name in ("covered", "detected", "all_red_snr2", "blue_veto", "break",
                             "slope", "diagonal", "neighbour", "pz"):
                    if not bool(crit[name][j]):
                        first_fail = name
                        break
            rows.append({"field": field, "id": int(i), "name": info.get("name") or "",
                         "z_spec": z, "flag": info["flag"], "muv": round(float(m), 2),
                         "p_select_simulated": round(p, 3), "selected_in": found,
                         "first_failed_cut": first_fail})
    out = {}
    for label, lo, hi, mmax in (("z 8.5-12, M_UV < -18.5", 8.5, 12.0, -18.5),
                                ("z 8.5-12, all", 8.5, 12.0, 0.0),
                                ("z 12-16, all", 12.0, 16.0, 0.0)):
        r = [x for x in rows if lo <= x["z_spec"] < hi and x["muv"] < mmax]
        n_found = sum(bool(x["selected_in"]) for x in r)
        expect = sum(x["p_select_simulated"] for x in r)
        fails = {}
        for x in r:
            if not x["selected_in"]:
                fails[x["first_failed_cut"]] = fails.get(x["first_failed_cut"], 0) + 1
        out[label] = {"n_confirmed": len(r), "n_selected": n_found,
                      "n_expected_from_simulation": round(expect, 1),
                      "missed_by_first_failed_cut": fails}
    out["galaxies"] = sorted(rows, key=lambda x: -x["z_spec"])
    out["note"] = ("Spectroscopic targets are not a random sample (many were chosen as "
                   "dropouts, mostly in the deepest areas), so this checks the simulation for "
                   "galaxies like them; the 'z 8.5-12' rows include z = 8.5-9 galaxies whose "
                   "break sits at the blue edge of the window.")
    return out


def gs_z14_0_case() -> dict:
    """Why the redshift record holder (DR5 183348) is not among our F150W dropouts."""
    import catalog as K
    import selection as S
    cat = K.catalog("goods-s")
    ids = np.asarray(cat["ID"])
    j = int(np.searchsorted(ids, 183348))
    assert ids[j] == 183348
    m = S.dropout_mask(cat, "F150W")
    crit = {k: bool(v[j]) for k, v in m["criteria"].items()}
    snr = {b: round(float(cat.flux(b)[j] / cat.err(b)[j]), 2) for b in ("F090W", "F115W", "F150W",
                                                                         "F200W", "F277W")}
    # The neighbour: DR5 183349, whose DJA redshift is 3.4749 (G235M, grade 3).
    k = int(np.searchsorted(ids, 183349))
    assert ids[k] == 183349
    ra, dec = np.radians(np.asarray(cat.col("RA"))[[j, k]]), np.radians(np.asarray(cat.col("DEC"))[[j, k]])
    sep = np.degrees(2 * np.arcsin(np.sqrt(np.sin((dec[1] - dec[0]) / 2) ** 2 + np.cos(dec[0])
                                           * np.cos(dec[1]) * np.sin((ra[1] - ra[0]) / 2) ** 2))) * 3600
    brk = float(m["break_colour"][j])
    bn = int(np.asarray(cat.col("FLAG_BN"))[j])
    return {"dr5_id": 183348, "criteria": crit, "snr_circ1": snr,
            "break_colour_F150W_minus_F200W": round(brk, 2),
            "slope_colour_F200W_minus_F356W": round(float(m["slope_colour"][j]), 2),
            "flag_bn": bn,
            "neighbour": {"dr5_id": 183349, "separation_arcsec": round(float(sep), 2), "z_dja": 3.475},
            "explanation": (f"F115W has a {snr['F115W']:.1f}-sigma signal in the 0.1\" aperture "
                            f"(light of the z = 3.48 neighbour, {sep:.2f}\" away), so the blue veto "
                            f"needs a break > 3 mag, and the neighbour flag FLAG_BN = {bn} needs the "
                            f"same; the break is {brk:.2f} mag.")}


def bright_rejected(kind: str = "F150W", z_range=(12.0, 16.0), m_max: float = -19.6) -> dict:
    """Bright sources that look like galaxies in the window (EAZY z_a inside it, no F090W
    detection, detected redward) but that the automated cuts reject, and which cut does it.
    Whitler et al. inspected their candidates by eye and could keep such objects."""
    import catalog as K
    import completeness as CM
    import lf as L
    import selection as S
    grid = CM.band_ratio_grid()
    loss = float(np.median(CM.aperture_loss_sample()))
    soft = {"neighbour", "diagonal", "blue_veto"}
    rows = []
    for field in C.FIELDS:
        cat = K.catalog(field)
        ids = np.asarray(cat["ID"])
        za = np.asarray(cat.col("z_a"), float)
        m = S.dropout_mask(cat, kind)
        crit = m["criteria"]
        snr090 = np.asarray(cat.flux("F090W")) / np.asarray(cat.err("F090W"))
        cand = np.flatnonzero((za >= z_range[0]) & (za < z_range[1]) & (snr090 < 2))
        tot = L.muv_total(cat, cand, L.UV_BAND[kind], grid=grid, loss_median=loss)
        for k, j in enumerate(cand):
            mu = tot(k, za[j])["muv"]
            fails = [n for n in ("covered", "detected", "all_red_snr2", "blue_veto", "break", "slope",
                                 "diagonal", "neighbour", "pz") if not crit[n][j]]
            if not (mu < m_max) or not fails or not set(fails) <= soft:
                continue
            rows.append({"field": field, "id": int(ids[j]), "z_a": round(float(za[j]), 2),
                         "muv": round(float(mu), 2), "fails": fails,
                         "flag_bn": int(np.asarray(cat.col("FLAG_BN"))[j]),
                         "break_colour": round(float(m["break_colour"][j]), 2),
                         "slope_colour": round(float(m["slope_colour"][j]), 2)})
    rows.sort(key=lambda r: r["muv"])
    return {"window": kind, "z_a_range": list(z_range), "muv_max": m_max, "objects": rows}


def photoz_checks() -> dict:
    import selection as S
    pairs = S.photoz_specz_pairs()
    return {"z_spec_above_8": S.photoz_stats(pairs, 8.0),
            "z_spec_above_10": S.photoz_stats(pairs, 10.0)}


# --- spectra -------------------------------------------------------------------------------

def spectroscopy_checks() -> dict:
    b = _derived("break_vs_lines.json")
    excl = _derived("excluded_spectra.json")
    key = _csv("key_objects.csv")
    per = {o["name"]: o for o in b["objects"]}
    out = {k: b[k] for k in ("n_spectra_matched", "n_spectra_good", "n_objects",
                             "dz_break_median", "dz_break_nmad", "dv_break_median_kms",
                             "frac_positive") if k in b}
    if "corr_dz_lognhi" in b:
        out["corr_dz_lognhi"] = b["corr_dz_lognhi"]
    sp = [r for r in b["spectra"] if r["good"]]
    x = np.array([r["dla_lognhi"] for r in sp])
    y = np.array([r["dz_break"] for r in sp])
    out["pearson_r_dz_lognhi_spectra"] = float(np.corrcoef(x, y)[0, 1]) if len(sp) > 2 else None
    out["objects"] = {n: {k: per[n][k] for k in ("z_line", "dz_break", "dz_break_err", "n_spectra",
                                                 "lognhi_median") if k in per[n]}
                      for n in ("MoM-z14", "GS-z14-0", "GS-z12-0", "GS-z11-0", "GN-z11", "GHZ2")
                      if n in per}
    gs = key[(key.object == "JADES-GS-z14-0")]
    out["gs_z14_0_literature"] = {
        "z_break_carniani2024": float(gs[gs.quantity.str.startswith("z_break")].value.iloc[0]),
        "lognhi_needed_carniani2024": 22.23,
        "z_oiii88_alma": float(gs[gs.quantity.str.startswith("z_[OIII]88um")].value.iloc[0])}
    out["excluded_spectra"] = excl
    return out


def gnz11_checks() -> dict:
    """GN-z11's systemic redshift (both DR4 tiers) and line fluxes. Tier 3991 holds the
    exposures Bunker et al. (2023) analysed; we read DR4's 5-pixel extraction, the width of
    their headline fluxes, so that tier is the like-for-like comparison."""
    import literature as LT
    g = _derived("gnz11_lines.json")
    b5 = LT.bunker2023_gnz11_fluxes("5-pixel")
    b3 = LT.bunker2023_gnz11_fluxes("3-pixel")
    same = "mediumhst-00003991"

    def compare(fluxes: dict) -> tuple[dict, float, int]:
        lines, ratios = {}, []
        for name, (fb, eb) in b5.items():
            ours = fluxes.get(name)
            if not ours:
                continue
            rec = {"ours": round(ours["flux"], 1),
                   "ours_err": round(ours.get("flux_err_scaled", ours["flux_err"]), 1),
                   "bunker2023_5pix": fb if np.isfinite(fb) else None,
                   "bunker2023_5pix_err_or_limit": eb,
                   "bunker2023_3pix": b3.get(name, (np.nan,))[0] if np.isfinite(b3.get(name, (np.nan,))[0]) else None}
            if name in LT.BUNKER_NET:
                rec["bunker2023_is_net_emission_plus_absorption"] = True
            elif np.isfinite(fb):
                rec["ratio"] = round(ours["flux"] / fb, 2)
                ratios.append(ours["flux"] / fb)
            lines[name] = rec
        return lines, float(np.median(ratios)), len(ratios)

    lines, r_same, n_same = compare(g["tiers"][same]["combined"])
    other = [t for t in g["tiers"] if t != same]
    r_other = {t: compare(g["tiers"][t]["combined"])[1] for t in other}
    return {"z_sys": round(g["z_sys"], 5), "z_sys_err": round(g["z_sys_err"], 5),
            "z_sys_bunker2023": 10.6034, "z_sys_bunker2023_err": 0.0013,
            "difference_sigma": round((g["z_sys"] - 10.6034) / np.hypot(g["z_sys_err"], 0.0013), 2),
            "same_data_tier": same, "lines_1e-20_cgs_same_data": lines,
            "median_flux_ratio_same_data": round(r_same, 3), "n_lines": n_same,
            "median_flux_ratio_other_tiers": {t: round(v, 3) for t, v in r_other.items()},
            "note": ("1e-20 erg/s/cm2; Bunker's table is in 1e-19. Upper limits are not in the "
                     "ratio. C IV is a P Cygni profile: Bunker's emission + absorption against our "
                     "net fit, not in the ratio. The second tier observed GN-z11 again through a "
                     "different shutter.")}


# --- luminosity function ---------------------------------------------------------------------

def lf_checks() -> dict:
    import lf as L
    import literature as LT
    import warnings
    d = _derived("lf.json")
    out = {"bins": {}}
    for kind, b in d["bins"].items():
        rows = []
        for i, m in enumerate(b["m_centres"]):
            if not b["used"][i] or (b["n"][i] == 0 and kind != "F200W"):
                continue
            rows.append({"muv": m, "n": b["n"][i], "phi": b["phi"][i], "phi_err_lo": b["phi_err_lo"][i],
                         "phi_err_up": b["phi_err_up"][i], "sigma_cv_dex": b["sigma_cv"][i],
                         "upper_limit_1obj": b["upper_limit_1obj"][i]})
        out["bins"][kind] = {"z_median": b["z_median"], "rows": rows}
    from scipy.stats import poisson
    lit = LT.lf_binned()
    w = lit[(lit.paper_key == "whitler2025") & lit.limit_type.isna()]
    comp = []
    for _, r in w.iterrows():
        kind = "F115W" if r.z_hi <= 12 else "F150W"
        if r.z_lo >= 14:                       # their z >= 14 sub-bin: not a window of ours
            continue
        o = L.phi_in_bin(kind, r.muv - r.muv_bin_width / 2, r.muv + r.muv_bin_width / 2)
        comp.append({"window": kind, "muv": float(r.muv), "whitler2025": float(r.phi),
                     "whitler2025_err": [float(r.phi_err_lo), float(r.phi_err_up)],
                     "ours": o["phi"], "ours_n": o["n"], "ours_err": [o["phi"] - o["phi_lo"],
                                                                      o["phi_up"] - o["phi"]],
                     "ratio": o["phi"] / float(r.phi) if r.phi else None,
                     "relative_completeness": round(o["relative_completeness"], 2),
                     "within_our_completeness_limit": bool(o["reliable"]),
                     "n_expected_from_whitler_phi": float(r.phi) * o["veff_mpc3"] * float(r.muv_bin_width),
                     "poisson_p_n_or_fewer": float(poisson.cdf(o["n"], float(r.phi) * o["veff_mpc3"]
                                                               * float(r.muv_bin_width)))})
    out["same_bins_as_whitler2025"] = comp
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        ex = LT.excess_over_halo_model(-20.0)
        import halo as H
        var = LT.halo_variants()
        ours = {}
        for kind in ("F115W", "F150W"):
            o = L.phi_in_bin(kind, -20.5, -19.5)
            model = H.lf_model([-20.0], o["z_median"], *var["matched"])[0]
            ours[kind] = {"n": o["n"], "z_median": o["z_median"], "phi": o["phi"],
                          "ratio_to_matched_model": o["phi"] / model}
        f2 = L.phi_in_bin("F200W", -20.5, -19.5)
        ours["F200W"] = {"n_candidates": f2["n"], "phi_1sigma_upper_if_none_real":
                         1.841 / f2["veff_mpc3"], "veff_mpc3": f2["veff_mpc3"]}
    ex["ours"] = ours
    out["excess_at_muv_-20"] = {k: v for k, v in ex.items() if k != "points"}
    out["excess_at_muv_-20"]["n_points"] = len(ex["points"])
    hm = _derived("halo_models.json")
    out["halo_model_calibration"] = hm["calibration"]
    return out


def records() -> dict:
    from cosmology import COSMO, planck18
    p18 = planck18()
    objs = (("MoM-z14", 14.44), ("JADES-GS-z14-0", 14.1796), ("JADES-GS-z14-1", 13.86),
            ("JADES-GS-z13-1-LA", 13.01), ("GN-z11", 10.6013))
    out = {}
    for name, z in objs:
        t = float(COSMO.age_myr(z))
        out[name] = {"z": z, "age_myr_d3": round(t, 1), "age_myr_planck18": round(float(p18.age_myr(z)), 1),
                     "lookback_gyr": round(COSMO.age0_gyr - t / 1000, 3)}
    out["age_of_universe_gyr_d3"] = round(COSMO.age0_gyr, 3)
    return out


def run() -> dict:
    res = {"survey": survey_checks(),
           "selection": selection_checks(),
           "confirmed_recovery": confirmed_recovery(),
           "gs_z14_0_selection": gs_z14_0_case(),
           "bright_candidates_rejected": {"F150W": bright_rejected("F150W", (12.0, 16.0), -19.6),
                                          "F115W": bright_rejected("F115W", (9.0, 12.0), -20.0)},
           "photo_z": photoz_checks(),
           "spectroscopy": spectroscopy_checks(),
           "gn_z11": gnz11_checks(),
           "luminosity_function": lf_checks(),
           "records": records()}
    RESULTS_JSON.write_text(json.dumps(res, indent=1, default=float))
    return res


def summary(res: dict) -> str:
    s, sel, rec = res["survey"], res["selection"], res["confirmed_recovery"]
    sp, g, lfc = res["spectroscopy"], res["gn_z11"], res["luminosity_function"]
    lines = ["J8 results"]
    for f, v in s.items():
        lines.append(f"  {f}: core-8 area {v['area_core8_arcmin2']} arcmin2 (J26: "
                     f"{v['area_core8_johnson2026']}); depths within {v['max_abs_depth_difference']:.2f} mag of R26")
    for k in ("F115W", "F150W", "F200W"):
        v = sel[k]
        w = v["whitler2025"]
        lines.append(f"  {k}: {v['after_colour_cuts']} after colour cuts (Whitler {w['after_colour_cuts']}), "
                     f"{v['final']} final (Whitler {w['after_pz_and_specz']} -> {w['final_after_inspection']})")
    pu = sel["purity_where_spectra_exist"]
    lines.append(f"  purity: {pu['n_at_z_above_7']}/{pu['n']} dropouts with DR4 spectra are at z > 7")
    for k, v in rec.items():
        if isinstance(v, dict) and "n_confirmed" in v:
            lines.append(f"  confirmed {k}: selected {v['n_selected']}/{v['n_confirmed']}, "
                         f"simulation expects {v['n_expected_from_simulation']}; missed at {v['missed_by_first_failed_cut']}")
    for k, v in res["bright_candidates_rejected"].items():
        lines.append(f"  bright {k} look-alikes rejected only by neighbour/diagonal/blue-veto cuts: "
                     + ", ".join(f"{o['field'][-1].upper()}{o['id']} (M {o['muv']}, {'+'.join(o['fails'])})"
                                 for o in v["objects"]))
    pz = res["photo_z"]["z_spec_above_8"]
    lines.append(f"  photo-z at z>8: N={pz['n']} median {pz['median']:+.3f} NMAD {pz['nmad']:.3f}")
    lines.append(f"  break - line: {sp['n_spectra_good']} spectra of {sp['n_objects']} galaxies, median "
                 f"{sp['dz_break_median']:+.3f}, NMAD {sp['dz_break_nmad']:.3f}, r(dz, logN) "
                 f"{sp['pearson_r_dz_lognhi_spectra']:.2f}; {len(sp['excluded_spectra'])} spectra excluded")
    for n, o in sp["objects"].items():
        lines.append(f"    {n}: dz {o['dz_break']:+.3f} logN {o.get('lognhi_median', float('nan')):.1f}")
    lines.append(f"  GN-z11 z_sys {g['z_sys']} +- {g['z_sys_err']} (Bunker 10.6034; {g['difference_sigma']} sigma); "
                 f"same-data flux ratio {g['median_flux_ratio_same_data']:.2f} ({g['n_lines']} lines), "
                 f"other tier {g['median_flux_ratio_other_tiers']}")
    for c in lfc["same_bins_as_whitler2025"]:
        lines.append(f"  LF {c['window']} M={c['muv']}: ours {c['ours']:.2e} (N={c['ours_n']}; Whitler's phi "
                     f"predicts {c['n_expected_from_whitler_phi']:.1f}, P(<=N) {c['poisson_p_n_or_fewer']:.3f}) vs Whitler "
                     f"{c['whitler2025']:.2e}" + ("" if c["within_our_completeness_limit"] else
                                                 f"  [beyond our limit: rel. completeness {c['relative_completeness']}]"))
    for b in lfc["excess_at_muv_-20"]["bins"]:
        lines.append(f"  excess z {b['z_lo']}-{b['z_hi']}: median {b['matched']['median']:.1f}x "
                     f"({b['matched']['min']:.1f}-{b['matched']['max']:.1f}), bursty {b['bursty']['median']:.1f}x, "
                     f"ceiling max {b['ceiling']['max']:.3f}")
    for n, r in res["records"].items():
        if isinstance(r, dict):
            lines.append(f"  {n} z={r['z']}: {r['age_myr_d3']} Myr (Planck18 {r['age_myr_planck18']})")
    return "\n".join(lines)


if __name__ == "__main__":
    print(summary(run()))
