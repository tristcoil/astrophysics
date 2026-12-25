"""Lyman-break ("dropout") selection of z > 8.5 galaxies in JADES DR5.

Hydrogen between a distant galaxy and us absorbs all of its light blueward of
Lyman-alpha (1216 A in the galaxy's frame). A galaxy at z = 10 therefore
vanishes in every filter bluer than 1216 x 11 A = 1.34 micron while staying
bright redward: it "drops out" of F090W and F115W. A colour cut across the
break (F115W - F150W large) plus a blue continuum redward of it (F150W - F277W
small, which a red, dusty galaxy at z ~ 5 fails) picks it out from the 300,000
ordinary galaxies in the catalogue.

The cuts are Whitler et al. (2025)'s, built for these JADES catalogues and the
same 0.1"-radius CIRC1 apertures (``literature/dropout_criteria.csv``), in three
redshift windows:

* F115W dropouts, z ~ 8.5-12;
* F150W dropouts, z ~ 12-16 (the 'z ~ 13' bin; GS-z14-0 lives here);
* F200W dropouts, z ~ 16-22.5 (none survives in Whitler's sample; CEERS-93316
  was one before its spectrum put it at z = 4.9).

Steps after the colour cuts follow Whitler: a photometric-redshift check
(here JADES's own EAZY P(z) instead of BEAGLE), and each object goes to the
lowest-redshift window that selects it. There is no visual inspection, which
Whitler's team did, so a few artefacts survive (diffraction spikes, edges);
``analysis`` reports how many by comparing with their counts.

A second, independent selection uses JADES's EAZY redshifts alone with
Hainline et al. (2024)'s rules, the way most JWST luminosity functions are now
built.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import catalog as K  # noqa: E402
import config as C  # noqa: E402

#: Whitler et al. (2025), Table 2 and Sec. 3.1.
DROPOUTS = {
    "F115W": {"label": "F115W dropouts (z ~ 8.5-12)", "drop": "F115W", "blue": ("F090W",),
              "red1": "F150W", "red2": "F277W",
              "det": ("F150W", "F200W", "F277W", "F356W", "F410M", "F444W"), "n_det": 4,
              "all2": ("F150W", "F200W", "F277W", "F356W", "F444W"),
              "break_min": 1.3, "slope_max": 1.0, "z_lim": 8.0, "z_window": (8.5, 12.0)},
    "F150W": {"label": "F150W dropouts (z ~ 12-16)", "drop": "F150W", "blue": ("F090W", "F115W"),
              "red1": "F200W", "red2": "F356W",
              "det": ("F200W", "F277W", "F356W", "F410M", "F444W"), "n_det": 3,
              "all2": ("F200W", "F277W", "F356W", "F444W"),
              "break_min": 1.3, "slope_max": 1.0, "z_lim": 11.0, "z_window": (12.0, 16.0)},
    "F200W": {"label": "F200W dropouts (z ~ 16-22.5)", "drop": "F200W",
              "blue": ("F090W", "F115W", "F150W"), "red1": "F277W", "red2": "F444W",
              "det": ("F277W", "F356W", "F410M", "F444W"), "n_det": 3,
              "all2": ("F277W", "F356W", "F444W"),
              "break_min": 1.3, "slope_max": 1.0, "z_lim": 15.0, "z_window": (16.0, 22.5)},
}
ORDER = ("F115W", "F150W", "F200W")
#: Whitler et al. (2025)'s sample sizes (both fields), for the cut-flow comparison:
#: after the colour cuts / after P(z) and spec-z vetoes / final after inspection.
WHITLER_COUNTS = {"F115W": (417, 325, 309), "F150W": (124, 85, 63), "F200W": (90, 75, 0)}

SELECTION_JSON = C.DERIVED_DIR / "selection.json"
BLUE_SNR_MAX = C.SNR_VETO          # 2
DET_SNR = C.SNR_DETECT             # 5
ALL_SNR = 2.0


def _mag(f):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(f > 0, K.AB_ZP_NJY - 2.5 * np.log10(f), np.nan)


def prob_z_above(cat: K.Catalog, z_lim: float) -> np.ndarray:
    """P(z >= z_lim) from JADES's binned EAZY p(z) (unit bins centred on z_bins)."""
    zb = np.asarray(cat.col("z_bins"))
    p = np.asarray(cat.col("Prob_z_bins"), float)
    # Fraction of each bin above z_lim; the first bin (centre 0.35) spans 0-0.7.
    lo = np.concatenate([[0.0], zb[1:] - 0.5]); lo[1] = 0.7
    hi = np.concatenate([[0.7], zb[1:] + 0.5])
    frac = np.clip((hi - z_lim) / (hi - lo), 0.0, 1.0)
    tot = p.sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(tot > 0, p @ frac / tot, np.nan)


def apply_cuts(flux: dict, err: dict, covered: dict, flag_bn, kind: str) -> dict:
    """Whitler et al.'s colour selection on arrays of fluxes (nJy) and errors.

    ``flux``/``err``/``covered`` map band -> array (a band missing from the
    dict counts as not covered). The same function selects the real catalogue
    and the simulated galaxies of ``completeness``, so the two cannot drift
    apart. Returns every criterion as its own boolean array, and the colours."""
    d = DROPOUTS[kind]
    n = len(np.asarray(flag_bn))
    bands = set(d["blue"] + (d["drop"], d["red1"], d["red2"]) + d["det"] + d["all2"])
    snr = {}
    for b in bands:
        if b in flux and b in covered:
            with np.errstate(divide="ignore", invalid="ignore"):
                snr[b] = np.where(covered[b], flux[b] / err[b], np.nan)
        else:
            snr[b] = np.full(n, np.nan)
    need = d["blue"] + (d["drop"],) + d["all2"]
    cov = np.all([covered.get(b, np.zeros(n, bool)) for b in need], axis=0)
    f_drop, e_drop = flux[d["drop"]], err[d["drop"]]
    f_drop = np.where(f_drop < e_drop, e_drop, f_drop)      # S/N < 1 -> 1 sigma
    m_drop = _mag(f_drop)
    m1, m2 = _mag(flux[d["red1"]]), _mag(flux[d["red2"]])
    brk = m_drop - m1
    slope = m1 - m2
    n_det = np.sum([np.nan_to_num(snr[b], nan=0.0) > DET_SNR for b in d["det"]], axis=0)
    all2 = np.all([np.nan_to_num(snr[b], nan=0.0) > ALL_SNR for b in d["all2"]], axis=0)
    n_blue_nd = np.sum([np.nan_to_num(snr[b], nan=0.0) < BLUE_SNR_MAX for b in d["blue"]], axis=0)
    nb = len(d["blue"])
    with np.errstate(invalid="ignore"):
        blue_ok = (n_blue_nd == nb) | ((n_blue_nd >= nb - 1) & (brk > 3.0))
        crit = {
            "covered": cov,
            "detected": n_det >= d["n_det"],
            "all_red_snr2": all2,
            "blue_veto": blue_ok,
            "break": brk > d["break_min"],
            "slope": slope < d["slope_max"],
            "diagonal": brk > slope + d["break_min"],
            "neighbour": (np.asarray(flag_bn) < 2) | (brk > 3.0),
        }
    crit["colour_selected"] = np.all(list(crit.values()), axis=0)
    return {"criteria": crit, "break_colour": brk, "slope_colour": slope}


def catalogue_arrays(cat: K.Catalog, aper: str = C.COLOUR_APERTURE):
    bands = [b for b in set(sum((list(d["blue"] + (d["drop"], d["red1"], d["red2"]) + d["det"]
                                      + d["all2"]) for d in DROPOUTS.values()), []))
             if cat.has(b)]
    flux = {b: cat.flux(b, aper) for b in bands}
    err = {b: cat.err(b, aper) for b in bands}
    cov = {b: cat.covered(b, aper) for b in bands}
    return flux, err, cov


def dropout_mask(cat: K.Catalog, kind: str, aper: str = C.COLOUR_APERTURE,
                 arrays=None) -> dict:
    """The colour cuts on the catalogue, plus JADES's EAZY P(z >= z_lim) > 0.5."""
    flux, err, cov = arrays if arrays is not None else catalogue_arrays(cat, aper)
    m = apply_cuts(flux, err, cov, np.asarray(cat.col("FLAG_BN")), kind)
    pz = prob_z_above(cat, DROPOUTS[kind]["z_lim"])
    m["criteria"]["pz"] = np.nan_to_num(pz, nan=0.0) > 0.5
    m["p_z_above"] = pz
    return m


def eazy_mask(cat: K.Catalog) -> dict:
    """Hainline et al. (2024) rules on JADES's EAZY run (no visual inspection)."""
    za = np.asarray(cat.col("z_a"), float)
    det_bands = ("F115W", "F150W", "F200W", "F277W", "F335M", "F356W", "F410M", "F444W")
    n5 = np.sum([np.nan_to_num(cat.snr(b), nan=0.0) > 5 for b in det_bands], axis=0)
    dchi2 = np.asarray(cat.col("chisq_z_lt_7"), float) - np.asarray(cat.col("chi_a"), float)
    crit = {"z_a_gt_8": za > 8, "snr5_two_bands": n5 >= 2,
            "p_z_gt_7": np.asarray(cat.col("Prob_gt_7"), float) > 0.7,
            "dchi2_gt_4": dchi2 > 4, "neighbour": np.asarray(cat.col("FLAG_BN")) < 2}
    crit["selected"] = np.all(list(crit.values()), axis=0)
    return {"criteria": crit, "dchi2": dchi2}


def dr4_specz() -> dict[tuple[str, int], dict]:
    """JADES DR4 spectroscopic redshifts keyed by (field, DR5 ID): robust flags only,
    the deepest prism exposure when an object has several."""
    import targets as T
    out = {}
    for r in T.dr4_rows():
        if r["z_Spec_flag"] not in ("A", "B", "C") or not np.isfinite(r["z_Spec"]):
            continue
        dr5 = int(r["NIRCam_DR5_ID"])
        if dr5 <= 0:
            continue
        key = (r["field"], dr5)        # GOODS-N DR5 IDs carry a 1,000,000 offset in both
        rec = {"z_spec": float(r["z_Spec"]), "flag": r["z_Spec_flag"],
               "texp": float(r["tExp_PRISM"]) if np.isfinite(r["tExp_PRISM"]) else 0.0,
               "unique_id": r["Unique_ID"], "name": r["z_paper_name"]}
        if key not in out or rec["texp"] > out[key]["texp"]:
            out[key] = rec
    return out


def photoz_specz_pairs() -> dict:
    """JADES DR5 EAZY z_a against DR4 spectroscopic redshifts (flags A-C), both fields,
    and whether each object is in one of our dropout samples."""
    sel = run()
    specz = dr4_specz()
    zs, za, insel, keys = [], [], [], []
    for field in C.FIELDS:
        cat = K.catalog(field)
        ids = np.asarray(cat["ID"])
        z_a = np.asarray(cat.col("z_a"), float)
        chosen = set()
        for kind in ORDER:
            chosen |= {o["id"] for o in sel["fields"][field]["objects"][kind]}
        for (f, i), info in specz.items():
            if f != field:
                continue
            j = np.searchsorted(ids, i)
            if j < ids.size and ids[j] == i:
                zs.append(info["z_spec"])
                za.append(z_a[j])
                insel.append(i in chosen)
                keys.append((field, int(i)))
    return {"z_spec": np.asarray(zs), "z_phot": np.asarray(za), "in_sample": np.asarray(insel),
            "keys": keys}


def photoz_stats(pairs: dict, z_min: float = 8.0, catastrophic: float = 0.15) -> dict:
    """Bias, NMAD scatter and outlier rate of (z_phot - z_spec) / (1 + z_spec) above z_min."""
    hi = pairs["z_spec"] > z_min
    d = (pairs["z_phot"][hi] - pairs["z_spec"][hi]) / (1 + pairs["z_spec"][hi])
    med = float(np.median(d))
    return {"z_min": z_min, "n": int(hi.sum()), "median": med,
            "nmad": float(1.4826 * np.median(np.abs(d - med))),
            "frac_catastrophic": float(np.mean(np.abs(d) > catastrophic)),
            "catastrophic_threshold": catastrophic,
            "n_in_dropout_samples": int(pairs["in_sample"].sum())}


def run(force: bool = False) -> dict:
    if SELECTION_JSON.exists() and not force:
        return json.loads(SELECTION_JSON.read_text())
    specz = dr4_specz()
    result = {"fields": {}, "whitler_counts": WHITLER_COUNTS}
    for field in C.FIELDS:
        cat = K.catalog(field)
        ids = np.asarray(cat.col("ID"))
        fres = {"n_sources": int(cat.n), "cutflow": {}, "objects": {}}
        taken = np.zeros(cat.n, bool)
        arrays = catalogue_arrays(cat)
        for kind in ORDER:
            m = dropout_mask(cat, kind, arrays=arrays)
            crit = m["criteria"]
            flow, run_mask = {}, np.ones(cat.n, bool)
            for name in ("covered", "detected", "all_red_snr2", "blue_veto", "break", "slope",
                         "diagonal", "neighbour", "pz"):
                run_mask &= crit[name]
                flow[name] = int(run_mask.sum())
            final = run_mask & ~taken
            flow["not_lower_z"] = int(final.sum())
            colour_only = crit["colour_selected"] & ~taken
            taken |= crit["colour_selected"]
            fres["cutflow"][kind] = flow
            fres["objects"][kind] = _object_table(cat, field, ids, final, m, kind, specz)
            fres["objects"][kind + "_colour_only"] = [int(i) for i in ids[colour_only & ~final]]
        e = eazy_mask(cat)
        flow, run_mask = {}, np.ones(cat.n, bool)
        for name, v in e["criteria"].items():
            if name == "selected":
                continue
            run_mask &= v
            flow[name] = int(run_mask.sum())
        fres["cutflow"]["EAZY"] = flow
        fres["objects"]["EAZY"] = _object_table(cat, field, ids, e["criteria"]["selected"],
                                                None, "EAZY", specz, dchi2=e["dchi2"])
        result["fields"][field] = fres
    SELECTION_JSON.write_text(json.dumps(result, indent=1, default=float))
    return result


#: Bands stored for each selected object (CIRC1 flux and error, nJy).
TABLE_BANDS = ("F090W", "F115W", "F150W", "F162M", "F182M", "F200W", "F210M", "F277W",
               "F335M", "F356W", "F410M", "F444W")


def _object_table(cat, field, ids, mask, m, kind, specz, dchi2=None) -> list[dict]:
    idx = np.flatnonzero(mask)
    out = []
    za = np.asarray(cat.col("z_a"), float)
    cols = {k: np.asarray(cat.col(k), float) for k in ("z160", "z840", "Prob_gt_7", "chi_a",
                                                       "chisq_z_lt_7")}
    ra, dec = np.asarray(cat.col("RA")), np.asarray(cat.col("DEC"))
    bn = np.asarray(cat.col("FLAG_BN"))
    zbins = np.asarray(cat.col("z_bins"))
    pzb = cat.col("Prob_z_bins")
    for i in idx:
        rec = {"id": int(ids[i]), "ra": float(ra[i]), "dec": float(dec[i]),
               "z_a": float(za[i]), "z16": float(cols["z160"][i]), "z84": float(cols["z840"][i]),
               "p_gt_7": float(cols["Prob_gt_7"][i]),
               "dchi2_lowz": float(cols["chisq_z_lt_7"][i] - cols["chi_a"][i]),
               "flag_bn": int(bn[i])}
        if m is not None:
            rec["break_colour"] = float(m["break_colour"][i])
            rec["slope_colour"] = float(m["slope_colour"][i])
            rec["p_z_above_lim"] = float(m["p_z_above"][i])
            rec["z_highz_median"] = _median_above(zbins, pzb[i], DROPOUTS[kind]["z_lim"])
        flux = {}
        for b in TABLE_BANDS:
            if cat.has(b):
                flux[b] = [round(float(cat.flux(b)[i]), 3), round(float(cat.err(b)[i]), 3)]
                if b in ("F150W", "F200W", "F277W", "F356W", "F444W"):
                    flux[b + "_KRON_S"] = [round(float(cat[f"{b}_KRON_S"][i]), 3),
                                           round(float(cat[f"{b}_KRON_S_e"][i]), 3)]
        rec["flux_njy"] = flux
        sz = specz.get((field, int(ids[i])))
        if sz:
            rec["spec"] = sz
        out.append(rec)
    return out


def _median_above(zbins, p, z_lim) -> float:
    """Median of the binned P(z) restricted to z >= z_lim (the high-z solution)."""
    p = np.asarray(p, float)
    keep = zbins >= z_lim
    w = p[keep]
    if w.sum() <= 0:
        return float("nan")
    cdf = np.cumsum(w) / w.sum()
    return float(np.interp(0.5, cdf, zbins[keep]))


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    res = run(a.force)
    for field, fr in res["fields"].items():
        print(f"== {field}: {fr['n_sources']} sources")
        for kind, flow in fr["cutflow"].items():
            print(f"  {kind:6s}", " -> ".join(f"{k} {v}" for k, v in flow.items()))
            objs = fr["objects"][kind]
            spec = [o for o in objs if "spec" in o]
            print(f"         {len(objs)} selected; {len(spec)} with DR4 spec-z:",
                  sorted(round(o["spec"]["z_spec"], 2) for o in spec))
