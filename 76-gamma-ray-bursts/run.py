"""Run the whole project end to end.

    python run.py                  # everything (15-30 minutes, most of it bootstraps and Monte Carlo)
    python run.py --quick          # no bootstraps or skewed fits (a few minutes; replaces the full results)
    python run.py --figures-only   # redraw the figures from the last run (~1 minute)

Downloads whatever is not already cached (about 6 MB of catalogues, plus
3.6 MB sampled from Fermi's position history), runs every analysis, writes
``data/results.json`` and the figures, and prints the headline numbers. Once
the cache is warm this runs offline.
"""

from __future__ import annotations

import argparse
import json
import warnings

warnings.filterwarnings("ignore")

import analysis  # noqa: E402
import figures  # noqa: E402
from config import RESULTS_PATH  # noqa: E402
from fetch_data import fetch_all  # noqa: E402


def _z(d: dict) -> str:
    z = d.get("deviation_sigma")
    return "fixed" if z is None else f"{z:+.2f}σ"


def print_summary(R: dict) -> None:
    line = "=" * 78
    print(f"\n{line}\nRESULTS  (bursts up to {R['meta']['cutoff_label']})\n{line}")
    s = R["samples"]
    print(f"\nSamples: GBM {s['gbm']['n']:,} ({s['gbm']['n_gbm_positions']:,} with GBM's own positions), "
          f"BATSE {s['batse']['n']:,}, Swift {s['swift']['n']:,}, Greiner {s['greiner']['n']:,}; "
          f"{s['redshifts']['n_spectroscopic']} spectroscopic redshifts")

    E = R["exposure"]
    c = E["poshist_checks"]
    print("\n1. GBM's exposure from Fermi's position history")
    print(f"  {c['n_days']} days, {c['n_samples']:,} minutes; excluded {list(c['excluded_days'])}; "
          f"SAA flag vs GBM polygon agree {c['flag_polygon_agreement']:.2%}")
    print(f"  sky mean {E['sky_mean']:.4f} (visible-only {E['sky_mean_visible_only']:.4f}, SAA "
          f"{E['saa_fraction']:.1%}); orbit model max |diff| {E['orbit_model']['max_abs_diff']:.4f}")
    print(f"  GRB triggers inside the SAA polygon: {E['triggers_inside_saa']['n_inside']} of "
          f"{E['triggers_inside_saa']['n_triggers_with_position']:,}")
    for cat, d in E["batse_moment_check"].items():
        print(f"  BATSE {cat} exposure moments vs published: max |diff| {d['max_abs_diff']:.4f}")

    I = R["isotropy"]
    print("\n2. Isotropy (deviation from an isotropic sky through the exposure)")
    for key in ("gbm_all", "gbm_bright", "gbm_short", "gbm_long", "batse_4b"):
        for null in ("vs_exposure", "vs_weighted"):
            if null not in I[key]:
                continue
            v = I[key][null]
            tag = "geometric" if null == "vs_exposure" else "effective"
            print(f"  {key:<11} n={I[key]['n']:>5} {tag:<9} cos θ {v['cos_theta']['observed']:+.4f} "
                  f"({_z(v['cos_theta'])})  sin²b−⅓ {v['sin2b']['observed']:+.4f} ({_z(v['sin2b'])})  "
                  f"sin²δ−⅓ {_z(v['sin2dec'])}  W {_z(v['watson'])}  B {_z(v['bingham'])}  sun {_z(v['cos_sun'])}")
    ez = R["exposure"]["zenith_efficiency"]
    print("  limb efficiency (all bursts with a position, 0-110 deg): " + " ".join(f"{e:.2f}" for e in ez["samples"]["all"]["efficiency"])
          + f"  → effective <sin²δ>−⅓ {ez['weighted_moments']['all']['sin2dec']:.4f} "
          f"(geometric {R['exposure']['moments']['sin2dec']:.4f})")
    fb = ez["samples"]["faint"]
    bc = I["gbm_all"].get("blur_corrected_variant")
    print(f"  position-error blur: faint last two bins {fb['efficiency'][-2]:.2f} {fb['efficiency'][-1]:.2f} "
          f"measured, {fb['blur_corrected'][-2]:.2f} {fb['blur_corrected'][-1]:.2f} corrected; beyond the limb "
          f"{100 * fb['observed_fraction_beyond_limb']:.2f}% seen vs {100 * fb['predicted_fraction_beyond_limb']:.2f}%"
          " predicted"
          + ("" if bc is None else "; corrected exposure: " + ", ".join(
              f"{k} {bc[k]['deviation_sigma']:+.1f}σ" for k in ("cos_theta", "sin2b", "sin_dec", "sin2dec"))))
    v = I["batse_all"]["vs_ra_scramble"]
    print(f"  batse_all   n={I['batse_all']['n']:>5}  (RA-scramble null) cos θ {_z(v['cos_theta'])}  "
          f"sin²b−⅓ {_z(v['sin2b'])}")
    t = I["gbm_all"]["dec_histogram_test"]
    print(f"  GBM declinations vs exposure: χ² {t['chi2']:.1f}/{t['dof']} (p {t['p_value']:.2f}); "
          f"vs uniform χ² {t['chi2_uniform_exposure']:.1f} (p {t['p_value_uniform_exposure']:.1g})")
    p8 = I["batse_4b"]["published_table8"]
    o = I["batse_4b"]["observed"]
    print("  BATSE 4B, ours vs Paciesas et al. 1999 Table 8: " + ", ".join(
        f"{k} {o[k]:+.4f}/{p8[k]['observed']:+.3f}" for k in ("cos_theta", "sin2b", "sin_dec", "sin2dec"))
        + f", W {o['watson']:.2f}/{p8['watson']['observed']}, B {o['bingham']:.2f}/{p8['bingham']['observed']}")
    P = R.get("position_sources")
    if P:
        print("  by who supplied the position (RA-scramble null): ecliptic quadrupole, Bingham")
        for k in ("all", "gbm_own", "swift", "lat"):
            v = P[k]["vs_ra_scramble"]
            print(f"    {k:<8} n={P[k]['n']:>5}  <sin²β>−⅓ {_z(v['sin2beta'])}  B {_z(v['bingham'])}  "
                  f"(axis {P[k]['bingham_axis']['abs_ecliptic_latitude_deg']:.0f}° from the ecliptic plane)")
        v = P["batse_short"]["vs_ra_scramble"]
        print(f"  BATSE short bursts (n={P['batse_short']['n']}): sin²b−⅓ {_z(v['sin2b'])}, B {_z(v['bingham'])}")

    D = R["durations"]
    print("\n3. Durations (two log-normals)")
    pc = D["published_gbm_check"]
    print(f"  von Kienlin+2020 table: crossover {pc['crossover_s_reading_sigma_column_as_variance']:.2f} s "
          f"('sigma' column = variance), {pc['crossover_s_reading_sigma_column_as_width']:.2f} s if read as width")
    for key in ("gbm_4th_catalog", "gbm_all", "batse", "swift_bat"):
        d = D[key]["plain"]
        boot = d.get("bootstrap", {}).get("crossover_s_q16_50_84")
        bs = f" [{boot[0]:.2f}–{boot[2]:.2f}]" if boot else ""
        dec = D[key].get("deconvolved", {})
        dc = f"; deconvolved {dec['crossover_s']:.2f} s" if dec else ""
        sk = D[key].get("skew2", {})
        sks = f"; skew-2 ΔBIC vs 2G {sk['delta_bic_vs_gauss2']:+.1f}, vs 3G {sk['delta_bic_vs_gauss3']:+.1f}" if sk else ""
        dip = f"dip {d['dip_s']:.2f} s" if d.get("dip_s") else "no dip"
        print(f"  {key:<16} n={D[key]['n']:>5}  crossover {d['crossover_s']:.2f} s{bs}, {dip}, "
              f"short weight {d['short_weight']:.3f}, "
              f"ΔBIC(3−2) {d['delta_bic_3_minus_2']:+.1f}{dc}{sks}")

    H = R["hardness"]
    print("\n4. Hardness HR32 (median short / long)")
    for key in ("gbm", "batse"):
        h = H[key]
        print(f"  {key:<6} n={h['n']:>5}  {h['median_hr_short']:.2f} / {h['median_hr_long']:.2f}  "
              f"(p short harder {h['mannwhitney_short_harder_pvalue']:.1e}); 2-D BIC best k = {h['bic_best_k']}")

    It = R["intensity"]
    vv = It["batse_vvmax"]["4b"]["max"]
    pub = It["batse_vvmax"]["published_4br"]["full_4br"]
    print("\n5. Brightness")
    print(f"  BATSE 4B <V/Vmax> = {vv['mean']:.3f} ± {vv['error']:.3f} ({vv['n']}); published "
          f"{pub['mean']:.3f} ± {pub['error']:.3f} ({pub['n']})")
    for key in ("gbm_long_1024ms", "gbm_short_64ms"):
        r = [x for x in It["slopes"][key] if x.get("alpha") is not None]
        print(f"  {key:<16} slope α: " + ", ".join(f"P>{x['p_min']:g}: {x['alpha']:.2f}±{x['error']:.2f}"
                                                   for x in r if x["n"] >= 15))

    h = R["halo"]
    print(f"\n6. MODEL halo: {h['allowed_points']} of {h['grid_points']} (r_c, d_max) pairs pass all tests")

    Z = R["redshifts"]
    print("\n7. Redshifts")
    print(f"  long n={Z['long']['n']}, median {Z['long']['median']:.2f}; short n={Z['short']['n']}, "
          f"median {Z['short']['median']:.2f}; KS p {Z['ks_pvalue']:.1e}")
    if "grb221009a" in Z:
        print(f"  GRB 221009A: {Z['grb221009a']['n_long_nearer']} long bursts nearer "
              f"({Z['grb221009a']['fraction_of_long_bursts_nearer']:.1%})")
    fm = Z["matching"]["false_matches"]["mean_false_matches"]
    print(f"  GBM matching: chance matches per run {fm['time']:.2f} (time rule), {fm['day']:.2f} (day rule)")

    En = R["energetics"]
    print("\n8. Energetics")
    print(f"  {En['n_matched']} GBM bursts with redshifts, {En['n_epeak_ok']} with a measured peak energy")
    for cls, f in En["amati"].items():
        print(f"  Amati {cls:<5} n={f['n']:>3}: E_p,i = {f['K_keV']:.0f} keV × (E_iso/1e52)^{f['slope']:.2f}"
              f" (±{f['slope_err']:.2f}), scatter {f['sigma_int_dex']:.2f} dex; bisector slope "
              f"{f['slope_bisector']:.2f} ± {f['slope_bisector_err']:.2f}; r = {f['pearson_r']:.2f}")
    for name, d in En["named"].items():
        if d.get("e_iso_erg"):
            off = d.get("offset_from_long_relation_sigma")
            ofs = f", {off:+.1f}σ from the long-burst relation" if off is not None else ""
            print(f"  {name:<12} z={d['z']}: E_iso {d['e_iso_erg']:.2e} erg ({d['source']}){ofs}")

    if "rates" in R:
        g, b = R["rates"]["gbm"], R["rates"]["batse"]
        print("\n9. How often")
        print(f"  GBM saw {g['seen_per_day']:.2f} bursts a day; over the whole sky "
              f"{g['all_sky_per_day_geometric']:.2f} (geometric exposure) to "
              f"{g['all_sky_per_day_effective']:.2f} (effective), ~{g['all_sky_per_year_effective']:.0f} a year")
        print(f"  BATSE saw {b['seen_per_day']:.2f} a day; over the whole sky {b['all_sky_per_day_4b_exposure']:.2f}")
    if "lookback" in Z:
        print("  light travel times (Planck 2018): " + "; ".join(
            f"{k} z={v['z']:g}: {v['lookback_gyr']:.2f} Gyr" for k, v in Z["lookback"].items()))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="skip bootstraps and skewed fits")
    ap.add_argument("--figures-only", action="store_true", help="redraw figures from data/results.json")
    ap.add_argument("--refresh", action="store_true", help="re-download everything")
    args = ap.parse_args(argv)
    if args.figures_only:
        R = json.loads(RESULTS_PATH.read_text())
    else:
        fetch_all(refresh=args.refresh, quiet=True)
        analysis.run_all(quick=args.quick)
        R = json.loads(RESULTS_PATH.read_text())
    for p in figures.make_all(R):
        print("  wrote", p)
    print_summary(R)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
