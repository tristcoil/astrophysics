"""Route 2: the escape speed near the Sun, and the halo mass it implies.

Fits the Gaia DR3 high-velocity tail (escape.py) with Deason et al.
(2019)'s choices where they are choices (counter-rotating halo stars within
3 kpc, v > 300 km/s, tail exponent 1 < k < 2.5 from the Auriga simulations,
prior P(v_esc) ~ 1/v_esc) and modern ones where Gaia DR3 allows better
(each star's speed error convolved with the tail instead of Monte Carlo
resampling; Lindegren's parallax zero point; the radial-velocity quality
cuts of Roche et al. 2024, which drop the faint stars whose low-S/N spectra
give spurious 600-800 km/s radial velocities; the escape speed
allowed to vary across the 3-kpc sphere as any spherical potential
requires). Then a ladder of variants shows what each choice is worth, and
the escape speed is turned into a mass with Deason et al.'s own mass model
(d19model.py) for a like-for-like comparison.
"""

from __future__ import annotations

import json

import numpy as np

import d19model as D
import escape as E
from config import DERIVED_DIR

#: Stars flagged in the literature as possibly unbound (Li et al. 2023,
#: P_ub >= 0.68 for Deason et al.'s potential), DESI-HVS1 (Deng et al. 2026)
#: and the Sagittarius-linked high-velocity stars within 3 kpc (Li et al. 2023).
WATCH_LIST = (2503400067332349440, 1164837294370596992, 803054228887217024, 1264622956753148416,
              1263758598878844288, 1503968702337282048, 897267428899789440, 1517369756214955008,
              1500305198313028224, 1280443412952917632, 3726042154012422656, 3998883554967849216,
              1587301410160177920, 770479307125812864, 3938867537399911680, 1323614710521141120,
              383206057417413248, 1962742265496273920, 3793871060689209984, 564961308084113152,
              3702750168409332864, 1282270187101294592, 6716076404123420288)


def summary(fit: dict) -> dict:
    v, k = fit["vesc"], fit["k"]
    return {"n": fit["n"], "vesc": {kk: v[kk] for kk in ("median", "minus", "plus", "mode")},
            "k": {kk: k[kk] for kk in ("median", "minus", "plus")}, "gamma": fit["gamma"]}


def variants(s_zp, s_raw, s_bj) -> dict:
    base = E.TailSelection()
    runs = {}

    def go(label, s=s_zp, sel=base, **kw):
        f = E.fit_tail(s, sel, **kw)
        runs[label] = summary(f)
        return f

    main = go("main")
    go("k prior 2.3-3.7 (Piffl et al. 2014)", k_prior=(2.3, 3.7))
    wide = go("k prior 0.5-6 (wide)", k_prior=(0.5, 6.0))
    go("constant v_esc over the sample (gamma = 0)", gamma=0.0)
    go("flat prior on v_esc", vesc_prior="flat")
    go("outlier fraction 1%", eps=0.01)
    go("v_min = 350 km/s", sel=E.TailSelection(vmin=350.0))
    go("all directions (not only counter-rotating)", sel=E.TailSelection(counter_rotating=False))
    go("RV S/N >= 5 (Marchetti et al. 2022's cut)", sel=E.TailSelection(rv_snr_min=5.0))
    go("RV S/N >= 5 with a 1% outlier term", sel=E.TailSelection(rv_snr_min=5.0), eps=0.01)
    go("no radial-velocity quality cuts", sel=E.TailSelection(rv_nb_transits_min=0, rv_snr_min=0.0))
    go("speed error < 5 %", sel=E.TailSelection(max_rel_speed_err=0.05))
    go("parallax/error > 5, within 2 kpc", sel=E.TailSelection(plx_over_err_min=5.0, max_dist_kpc=2.0))
    go("watch-list stars removed", sel=E.TailSelection(exclude_ids=WATCH_LIST))
    go("no parallax zero-point correction", s=s_raw)
    go("Bailer-Jones photogeometric distances", s=s_bj)
    return main, wide, runs


def masses(vesc: dict, vc: float = 230.0) -> dict:
    """Deason et al. (2019)'s conversion: Pouliasis et al. (2017) Model I
    baryons + NFW halo; escape = climbing to 2 R200 (h = 0.6777)."""
    out = {}
    for label, v in (("median", vesc["median"]), ("lo", vesc["median"] - vesc["minus"]),
                     ("hi", vesc["median"] + vesc["plus"])):
        m_vc, c_vc = D.mass_for_vesc(v, vc_target=vc, c_rule="vc")
        m_dm, c_dm = D.mass_for_vesc(v, c_rule="dm14")
        out[label] = {"vesc": v, "m200_tot_vc230": m_vc, "c_vc230": c_vc, "m200_tot_dm14": m_dm, "c_dm14": c_dm}
    return out


def fastest(s, mask, n=12) -> list:
    t = s.t
    idx = np.flatnonzero(mask)
    order = idx[np.argsort(s.gc["speed"][idx])[::-1][:n]]
    rows = []
    for i in order:
        rows.append({"source_id": int(t["source_id"][i]), "speed": float(s.gc["speed"][i]),
                     "speed_err": float(s.speed_err[i]), "dist_kpc": float(s.dist[i]),
                     "vphi": float(s.gc["vphi"][i]), "rv": float(t["radial_velocity"][i]),
                     "rv_err": float(t["radial_velocity_error"][i]), "G": float(t["phot_g_mean_mag"][i]),
                     "ruwe": float(t["ruwe"][i]), "rv_nb_transits": int(t["rv_nb_transits"][i])})
    return rows


def run(verbose: bool = True) -> dict:
    s_zp = E.load_fast(distance="zp_parallax")
    s_raw = E.load_fast(distance="raw_parallax")
    s_bj = E.load_fast(distance="bj_photogeo")
    main, wide, runs = variants(s_zp, s_raw, s_bj)
    res = {"main": runs["main"], "variants": runs, "mass_d19": masses(runs["main"]["vesc"]),
           "fastest": fastest(s_zp, main["mask"]),
           "speeds": main["speeds"].tolist(), "errors": main["errors"].tolist(),
           "pdf_vesc": {"grid": main["vesc_grid"].tolist(), "pdf": main["vesc"]["pdf"].tolist()}}
    np.savez(DERIVED_DIR / "escape_main.npz", vesc_grid=main["vesc_grid"], k_grid=main["k_grid"],
             logpost=main["logpost"], speeds=main["speeds"], errors=main["errors"], r=main["r"],
             gamma=main["gamma"], k_grid_wide=wide["k_grid"], logpost_wide=wide["logpost"])
    (DERIVED_DIR / "escape_results.json").write_text(json.dumps(
        {k: v for k, v in res.items() if k not in ("speeds", "errors")}, indent=1))
    if verbose:
        for label, r in runs.items():
            v = r["vesc"]
            print(f"  {label:48s} N = {r['n']:5d}  v_esc = {v['median']:.0f} +{v['plus']:.0f} -{v['minus']:.0f}"
                  f"  k = {r['k']['median']:.2f}")
    return res


if __name__ == "__main__":
    run()
