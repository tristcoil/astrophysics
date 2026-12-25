"""Run the whole project: data, validation, population inference, analysis, figures.

    python run.py                  # fetch what is missing, sample what is not cached, draw
    python run.py --offline        # no network: everything from data/
    python run.py --refresh        # recompute every cached analysis step (not the samplers)
    python run.py --emcee          # also run (or finish) the emcee chains of section 6

First run: about 8 GB of downloads (1-2 h; 3.3 GB is kept), then a few hours
of sequential Monte Carlo (refine.py) per catalogue, and about an hour moving
the reference sample (validate.reference_drift); afterwards a few minutes.
Writes data/results.json (every number quoted in the README) and figures/.
"""

from __future__ import annotations

import argparse
import json
import platform
import sys
import time

import numpy as np

import config as cfg

FULL = cfg.CACHE_DIR / "full_results.json"


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def _bytes(path) -> int:
    return sum(p.stat().st_size for p in path.rglob("*") if p.is_file())


def data_summary(summary) -> dict:
    import catalogue
    import events
    import injections

    allc = events.gwosc_catalog()
    gw = catalogue.gw_catalogue()
    out = {"gwosc_candidates": int(len(allc)), "gwosc_with_masses_and_p_astro": int(len(gw)),
           "events_with_samples": int(len(summary)),
           "samples_total": int(summary["n_samples"].sum()),
           "samples_per_event_median": float(summary["n_samples"].median()),
           "samples_per_event_used": cfg.N_PE_PER_EVENT, "z_max": cfg.Z_MAX,
           "labels": summary["label"].value_counts().to_dict(),
           "kept_bytes": {"pe": _bytes(cfg.PE_DIR), "injections": _bytes(cfg.INJ_DIR),
                          "literature": _bytes(cfg.LIT_DIR), "raw": _bytes(cfg.RAW_DIR)}}
    for cat in ("GWTC-4.0", "GWTC-5.0"):
        names, rep = events.bbh_events(cat)
        meta = injections.load(cat)
        out[cat] = {"n_bbh": len(names), "by_run": summary[summary["name"].isin(names)]["run"]
                    .value_counts().to_dict(), "selection_report": rep,
                    "injections": {k: meta[k] for k in (
                        "file", "total_generated", "total_analysis_time_yr", "n_rows", "n_found",
                        "n_found_bbh", "n_found_by_run", "searches")}}
    return out


def compare(ours: dict, lvk: dict, predicted: dict | None = None) -> dict:
    """Our GWTC-4.0 hyperposterior vs the LVK's: median shifts in units of their 90% half-width.

    ``predicted``: the shifts the likelihood difference alone implies (validate.py), so
    what is left over is sampling noise of the two samplers."""
    shifts, width = {}, {}
    for name, v in ours["hyper"].items():
        w = lvk["hyper"][name]
        half = 0.5 * (w["p95"] - w["p05"])
        shifts[name] = round((v["median"] - w["median"]) / half, 3) if half > 0 else None
        width[name] = round((v["p95"] - v["p05"]) / (w["p95"] - w["p05"]), 3) if half > 0 else None
    worst = max(shifts, key=lambda k: abs(shifts[k] or 0))
    out = {"median_shift_in_lvk_half_widths": shifts,
           "largest_shift": {"parameter": worst, "shift": shifts[worst]},
           "width_ratio_90": width}
    if predicted:
        pred = {k: v["shift"] for k, v in predicted["shift_in_lvk_half_widths"].items()}
        left = {k: round(shifts[k] - pred[k], 3) for k in shifts}
        out["predicted_shift"] = pred
        out["shift_minus_predicted"] = left
        out["shift_minus_predicted_rms"] = round(float(np.sqrt(np.mean(
            np.square(list(left.values()))))), 3)
        w2 = max(left, key=lambda k: abs(left[k]))
        out["largest_unexplained"] = {"parameter": w2, "shift": left[w2]}
        pw = {k: v["ratio"] for k, v in predicted["width_ratio_90"].items()}
        out["predicted_width_ratio_90"] = pw
        out["width_ratio_over_predicted"] = {k: round(width[k] / pw[k], 3) for k in width}
    for k in ("rate_z02", "frac_m1_8_15", "frac_aligned", "frac_a_below_half", "chi_eff_mean"):
        out[k] = {"ours": ours[k], "lvk": lvk[k]}
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--offline", action="store_true", help="do not touch the network")
    ap.add_argument("--refresh", action="store_true", help="recompute cached analysis steps")
    ap.add_argument("--emcee", action="store_true",
                    help="also run or finish the emcee chains (a comparison; hours)")
    ap.add_argument("--threads", type=int, default=12, help="numba threads for the likelihood")
    ap.add_argument("--no-figures", action="store_true")
    args = ap.parse_args(argv)
    t0 = time.time()

    if not args.offline:
        import fetch_data
        fetch_data.main([])

    import numba

    import analysis
    import catalogue
    import infer
    import validate

    numba.set_num_threads(args.threads)
    print("Event tables ...", flush=True)
    summary = catalogue.pe_summary(force=args.refresh)
    data = data_summary(summary)

    print("Validation against the LVK's GWTC-4.0 hyperposterior ...", flush=True)
    if args.refresh or not validate.RESULT_PATH.exists():
        val = validate.main()
    else:
        val = json.loads(validate.RESULT_PATH.read_text())
    val["likelihood"].pop("per_point", None)

    chains = {}
    for cat, (walkers, steps) in cfg.CHAINS.items():
        done = 0
        if infer.chain_path(cat).exists():
            import emcee
            b = emcee.backends.HDFBackend(str(infer.chain_path(cat)), name="chain",
                                          read_only=True)
            done = b.iteration if b.initialized else 0
        if done < steps and args.emcee:
            print(f"Sampling {cat}: {done} of {steps} steps done; continuing "
                  f"(this takes hours) ...", flush=True)
            infer.sample(cat, steps, walkers, threads=args.threads)
            done = steps
        chains[cat] = done

    import refine
    for cat in ("GWTC-4.0", "GWTC-5.0"):
        if not refine.polish_path(cat, cfg.SMC_START).exists():
            print(f"Sequential Monte Carlo for {cat} (not cached; this takes hours, and an "
                  f"interrupted run carries on from its last stage or block) ...", flush=True)
    if not validate.DRIFT_PATH.exists():
        print("The reference sample under our own exact moves (not cached; about an hour, "
              "and an interrupted run carries on from its last block) ...", flush=True)
    validate.reference_drift()
    print("Population results ...", flush=True)
    lvk4, _ = analysis.lvk_gwtc4(refresh=args.refresh)
    ours4, _ = analysis.population("GWTC-4.0", refresh=args.refresh)
    ours5, _ = analysis.population("GWTC-5.0", refresh=args.refresh)
    analysis.population_informed("GWTC-5.0", refresh=args.refresh)    # for crude_selection, gaps
    crude, _ = analysis.crude_selection(refresh=args.refresh)
    hz, _ = analysis.horizons(refresh=args.refresh)
    gaps = analysis.gaps(summary)
    pub5 = analysis.gwtc5_published()

    R = {"meta": {"project": "C5 The black hole population (GWTC-5.0)",
                  "python": platform.python_version(),
                  "model": "BrokenPowerLawTwoPeaks + GaussianComponentSpins + PowerLawRedshift "
                           "(the GWTC-4.0/5.0 default)",
                  "emcee_chains": {"configured": cfg.CHAINS, "steps_done": chains},
                  "smc_start": cfg.SMC_START},
         "data": data, "validation": val,
         "populations": {"ours_GWTC-4.0": ours4, "lvk_GWTC-4.0": lvk4, "ours_GWTC-5.0": ours5},
         "gwtc5_published": pub5,
         "comparison_gwtc4": compare(ours4, lvk4, val.get("predicted_shifts")),
         "sampler_check": validate.sampler_check(),
         "graveyard": analysis.graveyard(), "mass_ratios": analysis.mass_ratios(summary),
         "crude_selection": crude, "horizons": hz, "gaps": gaps}
    R = _jsonable(R)

    if not args.no_figures:
        print("Figures ...", flush=True)
        import figures
        written = figures.make_all(R)
        print(f"  {len(written)} files in figures/")
        import explorer
        print(f"  explorer page: {explorer.write()}")
    R["meta"]["runtime_s"] = round(time.time() - t0, 1)
    FULL.write_text(json.dumps(R, indent=1))
    cfg.RESULTS_PATH.write_text(json.dumps(R, indent=1))

    def ci(v, scale=1.0, fmt="{:.1f}"):
        return (f"{fmt.format(v['median'] * scale)} ({fmt.format(v['p05'] * scale)}-"
                f"{fmt.format(v['p95'] * scale)})")

    print("\nHeadline numbers (median and 90% interval)")
    print(f"  GWOSC: {data['gwosc_candidates']} candidates; {data['GWTC-5.0']['n_bbh']} BBHs in "
          f"the GWTC-5.0 population set")
    print(f"  validation: ln L offset scatter {val['likelihood']['lnl_offset_scatter_std']:.2f}; "
          f"xi ratio {val['likelihood']['xi_ratio_median']:.4f}")
    for key, n in (("ours GWTC-4.0", ours4), ("LVK GWTC-4.0", lvk4), ("ours GWTC-5.0", ours5)):
        print(f"  {key}: R(0.2) = {ci(n['rate_z02'])} /Gpc^3/yr; "
              f"m1 in 8-15: {ci(n['frac_m1_8_15'], 100, '{:.0f}')}%; "
              f"alpha_2 = {ci(n['hyper']['alpha_2'])}; kappa = {ci(n['hyper']['kappa'])}")
    print(f"  GWTC-5.0 published: R(0.2) = {ci(pub5['rate_z02'])}; "
          f"m1 in 8-15: {ci(pub5['frac_m1_8_15'], 100, '{:.0f}')}%")
    print(f"  crude sum 1/VT: {crude['rate_sum_inverse_vt']:.1f} /Gpc^3/yr; detected share "
          f"8-15: {100 * crude['frac_m1_8_15']['observed']:.0f}% -> "
          f"{100 * crude['frac_m1_8_15']['inverse_vt']:.0f}% after 1/VT")
    g, up = gaps["population_prior"], gaps["upper"]
    print(f"  primaries more likely in 50-130 than not: {up['n_m1_more_likely_in_gap']} with the "
          f"default prior, {g['n_m1_more_likely_in_gap']} with the fitted population as the prior")
    print(f"Done in {R['meta']['runtime_s']:.0f} s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
