"""Build the whole project with one command.

    python run.py            # fetch what is missing, every analysis step (cached steps
                             # reused), every figure, the interactive page, a summary
    python run.py --force    # recompute every cached step (~40 min on 8 cores)
    python run.py --check    # also run the self-checks in test_physics.py (~2 min)

Once ``data/`` is filled this runs offline: nothing cached is fetched again.
"""

from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def _iv(d: dict, nd: int = 2) -> str:
    return f"{d['median']:.{nd}f} +{d['plus']:.{nd}f}/-{d['minus']:.{nd}f}"


def summary(r: dict) -> None:
    print("\n" + "=" * 78)
    print("C8 - What is inside a neutron star?")
    print("=" * 78)
    ov = r["ov1939"]
    print(f"Free neutron gas (Oppenheimer & Volkoff 1939): M_max = {ov['m_max']:.3f} Msun at "
          f"R = {ov['r_at_mmax']:.2f} km (they found 0.71)")
    rd = r["read2009"]["summary_clean"]
    print(f"Read et al. 2009 Table III, {r['read2009']['n_eos']} EOS: M_max within "
          f"{rd['mmax_dtab_max_abs_pct']:.2f}%, R1.4 within {rd['r14_dtab_max_abs_pct']:.2f}% "
          "(tables with the same crust)")
    lt = r["gw170817"]["low"]["lambda_tilde"]["flat_marginal_lvk"]
    print(f"GW170817 Lambda-tilde (LIGO/Virgo's flat prior): 90% HPD {lt['hpd90'][0]:.0f}-"
          f"{lt['hpd90'][1]:.0f} (published 70-720)")
    lb = r["gw170817"]["lvk_rebuild"]
    print(f"LIGO/Virgo spectral EOS rebuilt for {lb['n']} samples: median dR {1e3*lb['dr1_km']['median']:.1f} m, "
          f"dLambda {lb['dlam1_pct']['median']:.2f}%")
    sc = r["scorecard"]
    print(f"Named EOS failing the 2 Msun test: {', '.join(sc['fails_mass'])}")
    print(f"Named EOS failing GW170817's tides: {', '.join(sc['fails_gw'])}")
    print("\nPiecewise-polytrope posteriors (90%):")
    for key, s in r["inference"].items():
        if key == "prior":
            continue
        q = s["summary"]
        print(f"  {s['label'][:58]:58s} R1.4 {_iv(q['r14']['90'])}  M_TOV {_iv(q['m_max']['90'])}")
    print("\nAgainst published fits (same credible level):")
    for row in r["compare_published"]["rows"]:
        unit = "km" if row["quantity"] == "r14" else "Msun"
        print(f"  {row['quantity']:5s} {row['published'][:36]:36s} {row['value']:.2f} | ours "
              f"{row['ours']:.2f} +{row['ours_plus']:.2f}/-{row['ours_minus']:.2f} {unit} "
              f"({int(100*row['level'])}%)")
    g = r["glitches"]
    v = g["vela"]
    fr = g["sizes"]["frac"]
    peaks = ", ".join(f"{10**m:.1e}" for m in fr["fits"][str(fr["best"])]["means"])
    print(f"\nGlitches: {g['n_glitches']} in {g['n_pulsars']} pulsars; Bayesian information "
          f"criterion picks {fr['best']} size groups, peaks at {peaks}")
    print(f"Vela: {v['n']} glitches; G = {100*v['g_all']:.2f}% (Link et al. 1999: 1.4%); large "
          f"glitches every {v['big_1e-07']['mean_interval_yr']:.2f} yr")
    j = g["j0537"]["all"]
    print(f"J0537-6910: wait = {j['slope_d_per_uhz']:.2f} d/uHz x size + {j['intercept_d']:.1f} d "
          "(Antonopoulou+2018: 5.17, 22.8)")
    p = g["pooled"]
    print(f"Glitches return {100*p['ratio']:.2f} +/- {100*p['err']:.2f}% of the spin-down "
          "(Fuentes+2017: 1.2 +/- 0.1%)")
    sf = r["superfluid"]
    for k in ("xpsi_now", "im_now"):
        n = sf["scenarios"][k]["nuclear"]
        print(f"Superfluid ({k}): P(1.4 Msun crust holds 1.6%) = {n['p_plain_14']:.2f}; with "
              f"entrainment only stars below {n['m_glitch_entrained']['median']:.2f} Msun (median)")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", action="store_true", help="recompute every cached step")
    ap.add_argument("--check", action="store_true", help="also run test_physics.py")
    args = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=RuntimeWarning)

    import analysis
    import explorer
    import fetch_data
    import figures

    fetch_data.fetch_all()
    results = analysis.run(force=args.force)
    print("Figures")
    figures.main([])
    print("Interactive page")
    explorer.build()
    summary(analysis.load())
    if args.check:
        import test_physics
        return test_physics.main([])
    return 0


if __name__ == "__main__":
    sys.exit(main())
