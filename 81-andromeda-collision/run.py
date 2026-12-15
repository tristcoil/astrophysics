"""Build the whole project with one command.

    python run.py            # fetch what is missing, check every quoted input, replay Sawala et
                             # al.'s stored runs, run every experiment (cached runs reused),
                             # draw the figures and the movie, build the interactive page,
                             # write results.json and print a summary
    python run.py --force    # recompute every cached orbit integration (~50 min on 8 cores)
    python run.py --check    # also run the self-checks in test_physics.py (a few seconds)

Once ``data/`` is filled this runs offline: nothing cached is fetched again.
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # noqa: E402

RESULTS_PATH = cfg.PROJECT_DIR / "results.json"


def _r(x, nd=4):
    return None if x is None else round(float(x), nd)


def build_results(an: dict, ak: list[dict]) -> dict:
    """The headline numbers, each beside what it reproduces or is compared with."""
    import inputs

    g = an["grid"]
    t = an["timing"]
    fid = "sawala|MW-M31-M33-LMC|sawala"
    stored = {r["stem"]: r for r in ak}
    big = [r for r in ak if r["n"] == 50000 and r["stem"].endswith("merge-20")][0]

    def row(key):
        s = g[key]
        return dict(p=_r(s["p"], 5), p_lo=_r(s["p_lo"], 5), p_hi=_r(s["p_hi"], 5), n=s["n"],
                    t50_gyr=_r(s["t50"], 2), t16_gyr=_r(s["t16"], 2), t84_gyr=_r(s["t84"], 2),
                    first_passage_t50_gyr=_r(s["peri_t50"], 2), first_passage_d50_kpc=_r(s["peri_d50"], 1),
                    lmc_merges=_r(s.get("lmc_p")), lmc_t50_gyr=_r(s.get("lmc_t50"), 2), m33=s.get("m33"))

    def by_set(scenario, physics):
        return {k.split("|")[1]: row(k) for k in g if k.startswith(scenario + "|") and k.endswith("|" + physics)}

    def agreement(label):
        rows = [r for r in ak if label in r]
        n = sum(r["n"] for r in rows)
        return dict(runs=len(rows), futures=n,
                    outcome_differs=sum(r[label]["n_flag_differ"] for r in rows),
                    step_differs=sum(round((1 - r[label]["index_equal"]) * r["n"]) for r in rows),
                    max_step_diff=max(r[label]["max_index_diff"] for r in rows))

    out = dict(
        project="J7 - Andromeda is coming, or is it? (labelled simulation)",
        note="Probabilities are fractions of Monte Carlo realisations of a simplified model "
             "(four or five extended haloes with approximate dynamical friction), not predictions "
             "of a full simulation. Times are true Gyr unless marked 'code units'.",
        answer_key=dict(
            runs_replayed=len(ak),
            worst_flag_agreement=min(r["M31_MW"]["flag_agree"] for r in ak),
            worst_sampler_reldiff=max(r["sampler_max_reldiff"] for r in ak),
            agreement={lab: agreement(lab) for lab in ("M31_MW", "LMC_MW", "M33_M31")},
            fiducial_50k=dict(theirs=big["M31_MW"]["theirs"], ours=big["M31_MW"]["ours"],
                              merger_step_equal=big["M31_MW"]["index_equal"]),
            wu_et_al=dict(
                published=dict(dr4_of_10000=9431, dr3=inputs.FACTS["wu2026_fiducial"].mean,
                               m33_before=inputs.FACTS["wu2026_m33_before"].mean, m33_after=0.05,
                               m33_none=inputs.FACTS["wu2026_m33_none"].mean,
                               sawala_m33=inputs.FACTS["sawala_m33"].mean),
                ours=an["wu_counts"]),
            runs={r["stem"]: dict(theirs=r["M31_MW"]["theirs"], ours=r["M31_MW"]["ours"])
                  for r in stored.values()}),
        timing_argument=dict(
            kahn_woltjer_1959=dict(ours=_r(t["kahn_woltjer_1959"]["mass"] / 1e12, 3), published="> 1.8e12"),
            li_white_2008=dict(ours=_r(t["li_white_2008"]["mass"] / 1e12, 3), published=5.32,
                               apocentre_kpc=_r(t["li_white_2008"]["r_apo"], 1), apocentre_published=1103),
            vdm2012a=dict(ours_radial=_r(t["vdm2012a_radial"]["mass"] / 1e12, 3), published_radial=4.23,
                          ours_tangential=_r(t["vdm2012a_tangential"]["mass"] / 1e12, 3),
                          published_tangential=4.27),
            partridge2013=t.get("partridge2013"),
            age_gyr=t["age"],
            today={k: v for k, v in t["monte_carlo"].items()},
            central_orbit=t["central_orbit"],
            halo_sum_1e12=[_r(t["halo_sum"]["mean"] / 1e12, 2), _r(t["halo_sum"]["sigma"] / 1e12, 2)]),
        sawala2025=dict(
            published=dict(abstract=inputs.FACTS["sawala_abstract"].quotes[0],
                           stored_50k_run=big["M31_MW"]["theirs"]),
            ours_code_units=row(fid),
            ours_true_10_gyr=row("sawala|MW-M31-M33-LMC|true_time"),
            by_galaxy_set_code_units=by_set("sawala", "sawala"),
            by_galaxy_set_true_10_gyr=by_set("sawala", "true_time")),
        wu2026=dict(published_p=inputs.FACTS["wu2026_fiducial"].mean, ours_code_units=row("wu2026|MW-M31-M33-LMC|sawala")),
        wu_dr4=dict(published_p=inputs.FACTS["wudr4_probability"].mean, ours_code_units=row("wu_dr4|MW-M31-M33-LMC|sawala"),
                    ours_true_10_gyr=row("wu_dr4|MW-M31-M33-LMC|true_time")),
        dr4_pm_sawala_rest=dict(ours_true_10_gyr=row("dr4_sawala_rest|MW-M31-M33-LMC|true_time")),
        j7=dict(ours_true_10_gyr=row("j7|MW-M31-M33-LMC|true_time"),
                by_galaxy_set_true_10_gyr=by_set("j7", "true_time")),
        physics_variants={k: dict(label=v["label"], p=_r(v["p"], 5), t50_gyr=_r(v["t50"], 2))
                          for k, v in an["variants"].items()},
        proper_motion_ladder={k: dict(label=v["label"], pm=[v["pmra"], v["pmdec"]], p=_r(v["p"], 5),
                                      t50_gyr=_r(v["t50"], 2)) for k, v in an["ladder"].items()},
        newest_pms_by_galaxy_set={k: {g: _r(p, 4) for g, p in v.items()} for k, v in an["newest_pms"].items()},
        what_decides={k: {r["name"]: [_r(r["p_low"]), _r(r["p_high"])] for r in rows} for k, rows in an["tornado"].items()},
        merging_disc={k: dict(head_on=[_r(x, 2) for x in v["head_on"]],
                              sets={g: dict(centre=[_r(x, 1) for x in s["centre"]], head_on=[_r(x, 1) for x in s["head_on"]],
                                            area=_r(s["area"], 0), n=s["n"])
                                    for g, s in v["sets"].items()}) for k, v in an["merging_disc"].items()},
    )
    return out


def summary(r: dict) -> None:
    print("\n" + "=" * 78)
    print("J7 - Andromeda is coming, or is it?  (a labelled simulation)")
    print("=" * 78)
    a = r["answer_key"]
    print(f"Sawala et al. (2025) replayed: {a['runs_replayed']} stored runs, MW-M31 outcome identical in "
          f"{100 * a['worst_flag_agreement']:.3f}% of samples (worst run); fiducial 50,000 runs: "
          f"{a['fiducial_50k']['ours']:.4f} vs {a['fiducial_50k']['theirs']:.4f}")
    t = r["timing_argument"]
    print(f"Timing argument: Kahn & Woltjer {t['kahn_woltjer_1959']['ours']:.2f}e12 (>1.8), Li & White "
          f"{t['li_white_2008']['ours']:.2f}e12 (5.32), van der Marel {t['vdm2012a']['ours_radial']:.2f}e12 (4.23)")
    dr4 = t["today"].get("dr4_wu")
    if dr4:
        m = dr4["mass_radial"]
        print(f"  today (Gaia DR4 proper motion, age {t['age_gyr']['t']:.2f} Gyr): radial {m[1] / 1e12:.2f} "
              f"[{m[0] / 1e12:.2f}-{m[2] / 1e12:.2f}]e12; with Lambda x{dr4['lambda_ratio']:.3f}; from the MW+LMC "
              f"barycentre {dr4['mass_lmc_barycentre'][1] / 1e12:.2f}e12; sum of halo masses "
              f"{t['halo_sum_1e12'][0]:.2f} +/- {t['halo_sum_1e12'][1]:.2f}e12")

    def line(label, s):
        print(f"  {label:44s} P(merge) = {100 * s['p']:5.1f}% [{100 * s['p_lo']:.1f}-{100 * s['p_hi']:.1f}]"
              f"  median {s['t50_gyr']:.1f} Gyr  (n = {s['n']})")

    print("\nMilky Way-M31 merger within 10 Gyr (MW, M31, M33, LMC):")
    line("Sawala et al. inputs, their 9.78 Gyr", r["sawala2025"]["ours_code_units"])
    line("Sawala et al. inputs, true 10 Gyr", r["sawala2025"]["ours_true_10_gyr"])
    line("Wu et al. 2026 inputs, 9.78 Gyr (paper 90.1%)", r["wu2026"]["ours_code_units"])
    line("Wu et al. DR4 inputs, 9.78 Gyr (paper 94.3%)", r["wu_dr4"]["ours_code_units"])
    line("Gaia DR4 proper motions, rest Sawala, 10 Gyr", r["dr4_pm_sawala_rest"]["ours_true_10_gyr"])
    line("J7 inputs (DR4 + Cepheid M33 distance), 10 Gyr", r["j7"]["ours_true_10_gyr"])
    print("\nPhysics variants (J7 inputs, 10 Gyr):")
    for k, v in r["physics_variants"].items():
        if k.startswith("j7|"):
            print(f"  {v['label']:44s} {100 * v['p']:5.1f}%  median {v['t50_gyr']:.1f} Gyr")
    print("\nM31 proper motion, everything else as Sawala et al. (10 Gyr):")
    for k, v in r["proper_motion_ladder"].items():
        print(f"  {v['label']:44s} ({v['pm'][0][0]:5.1f}, {v['pm'][1][0]:6.1f}) uas/yr  {100 * v['p']:5.1f}%")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", action="store_true", help="recompute every cached orbit integration")
    ap.add_argument("--check", action="store_true", help="also run test_physics.py")
    args = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=RuntimeWarning)

    import analysis
    import answer_key
    import explorer
    import fetch_data
    import figures
    import literature
    import montecarlo as mc
    import movie

    fetch_data.fetch_all()
    print("Checking every quoted input against its paper")
    problems = literature.check_all()
    if problems:
        for p in problems:
            print("MISSING", p)
        return 1
    if args.force and mc.RUN_DIR.exists():
        shutil.rmtree(mc.RUN_DIR)          # our own cache of orbit integrations, rebuilt below
    print("Replaying Sawala et al.'s stored runs")
    if args.force or not answer_key.OUT_PATH.exists():
        answer_key.main([])
    print("Experiments")
    an = analysis.run_all()
    ak = json.loads(answer_key.OUT_PATH.read_text())
    res = build_results(an, ak)
    RESULTS_PATH.write_text(json.dumps(res, indent=1, default=float) + "\n")
    print("Figures")
    figures.main()
    print("Movie")
    movie.main([])
    print("Interactive page")
    explorer.build()
    res["explorer_engine_check"] = explorer.verify()
    RESULTS_PATH.write_text(json.dumps(res, indent=1, default=float) + "\n")
    summary(res)
    if args.check:
        import test_physics
        return test_physics.main([])
    return 0


if __name__ == "__main__":
    sys.exit(main())
