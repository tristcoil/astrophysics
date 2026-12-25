"""Build the whole project with one command.

    python run.py            # fetch what is missing, every analysis step (cached steps
                             # reused), every figure, a summary
    python run.py --force    # recompute every analysis step (~1 h on 8 cores)
    python run.py --check    # also run the self-checks in test_physics.py (~1 min)

Once ``data/`` is filled this runs offline: nothing cached is fetched again.
The first fetch takes a few hours (mostly the Gaia archive; see fetch_data.py).
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # noqa: E402

DER = cfg.DERIVED_DIR

#: (name, module, entry point, outputs in data/derived): run in this order --
#: the local density uses the rotation curve's slope, the joint fits use all four.
STEPS = [
    ("rotation curve (route 1)", "rotation_run", "run", ["rotation_results.json", "rotation_curve.npz"]),
    ("local dark-matter density (route 4)", "local_run", "run",
     ["local_results.json", "local_summary.json", "local_profiles_giants.npz"]),
    ("escape speed (route 2)", "escape_run", "run", ["escape_results.json", "escape_main.npz"]),
    ("Deason et al. 2019 rebuilt on Gaia DR2", "escape_d19", "run_and_save", ["escape_d19.json"]),
    ("joint halo fits (route 3 and all four)", "joint_run", "run", ["joint_results.json"]),
    ("each best-fit halo against each route", "joint_run", "route_checks", ["route_checks.json"]),
]


def run_steps(force: bool = False) -> None:
    import importlib

    for name, mod, fn, outputs in STEPS:
        if not force and all((DER / o).exists() for o in outputs):
            print(f"[{name}] cached")
            continue
        need = [cfg.GAIA_DIR / "fast_dr2.fits", cfg.GAIA_DIR / "fast_dr2_flags.fits"]
        if mod == "escape_d19" and not all(f.exists() for f in need):
            print(f"[{name}] skipped: gaia/fast_dr2(_flags).fits not downloaded (python fetch_data.py gaia)")
            continue
        print(f"[{name}] running ...", flush=True)
        t0 = time.time()
        getattr(importlib.import_module(mod), fn)()
        print(f"[{name}] done in {time.time() - t0:.0f} s", flush=True)


def _j(name: str) -> dict | None:
    p = DER / name
    return json.loads(p.read_text()) if p.exists() else None


def collect_results() -> dict:
    """The headline numbers of all four routes and the joint fits, in one file
    (data/results.json)."""
    rot, esc, loc = _j("rotation_results.json"), _j("escape_results.json"), _j("local_results.json")
    d19, joint = _j("escape_d19.json"), _j("joint_results.json")
    out = {"frame": rot["frame"] if rot else None}
    if rot:
        lf = rot["linear_fits"]["with_systematics"]
        out["rotation_curve"] = {
            "n_stars": rot["n_stars"], "vc_R0_jeans": rot["vc_R0"], "vc_R0_stat": rot["vc_R0_stat"],
            "vc_R0_sys": rot["vc_R0_sys"], "line_v0": lf["v0"], "line_v0_stat": lf["v0_stat"],
            "line_v0_sys": lf["v0_sys"], "line_slope": lf["slope"], "line_slope_stat": lf["slope_stat"],
            "line_slope_sys": lf["slope_sys"], "intrinsic_scatter": lf["jitter"],
            "eilers_reproduction": {k: rot["eilers_reproduction"][k] for k in
                                    ("n_stars", "median_diff_R_lt_20", "rms_diff_R_lt_20", "lift_at_R0",
                                     "lift_range_R_lt_21")},
            "curve": rot["curve"],
        }
    if esc:
        out["escape_speed"] = {"main": esc["main"], "mass_d19_model": esc["mass_d19"],
                               "variants": {k: v["vesc"]["median"] for k, v in esc["variants"].items()},
                               "fastest": esc["fastest"][:5]}
    if d19:
        out["deason2019_rebuilt"] = {k: d19[k] for k in ("n_central", "central", "mc_bootstrap",
                                                         "our_likelihood", "recipes", "mock_check",
                                                         "published")}
    if loc:
        gev = loc["gev_per_msun_pc3"]
        g = loc["populations"]["giants"]
        out["local_density"] = {
            "rho_dm": loc["rho_dm"], "stat": loc["rho_dm_stat"], "sys": loc["rho_dm_sys"], "err": loc["rho_dm_err"],
            "rho_dm_gev": loc["rho_dm"] * gev, "err_gev": loc["rho_dm_err"] * gev,
            "sigma_1.1_north": g["N"]["Sigma_1.1"], "sigma_1.1_south": g["S"]["Sigma_1.1"],
            "f_dwarfs_rho_dm": loc["populations"]["fstars"]["rho_dm"], "n_giants": g["n_stars"],
        }
    if loc and esc and rot:
        import earth_numbers

        out["everyday_numbers"] = {
            "inputs": "our rho_DM, v_esc(R0) and v_c(R0); the Earth moves at the Sun's speed",
            **earth_numbers.numbers(loc["rho_dm"] * loc["gev_per_msun_pc3"],
                                    v0=rot["linear_fits"]["with_systematics"]["v0"],
                                    vesc=esc["main"]["vesc"]["median"], vE=math.hypot(*rot["frame"]["v_sun"])),
        }
    if joint:
        keep = ("m200_tot", "m200_dm", "c200", "r200_tot", "m50", "m100", "vesc_2r200", "vc_r0", "rho_dm_r0")
        out["halo_fits"] = {k: {"label": v["label"], "profile": v["profile"],
                                **{q: v["derived"][q] for q in keep}} for k, v in joint.items()}
    return out


def _pm(d: dict, scale: float = 1.0, nd: int = 2) -> str:
    return f"{d['median'] / scale:.{nd}f} +{d['plus'] / scale:.{nd}f}/-{d['minus'] / scale:.{nd}f}"


def summary(r: dict) -> None:
    print("\n" + "=" * 78)
    print("K5 - Weigh the Milky Way's dark halo")
    print("=" * 78)
    rc = r.get("rotation_curve")
    if rc:
        er = rc["eilers_reproduction"]
        print(f"Route 1  rotation curve from {rc['n_stars']:,} red giants: v_c(R0) = {rc['line_v0']:.1f} "
              f"+- {rc['line_v0_stat']:.1f} (stat) +- {rc['line_v0_sys']:.1f} (sys) km/s, slope "
              f"{rc['line_slope']:.2f} +- {math.hypot(rc['line_slope_stat'], rc['line_slope_sys']):.2f} km/s/kpc "
              "(Eilers et al. 2019: 229.0, -1.7)")
        print(f"         Eilers et al. rebuilt from their own stars: median offset {er['median_diff_R_lt_20']:+.2f}, "
              f"rms {er['rms_diff_R_lt_20']:.2f} km/s; consistent slope arithmetic +{er['lift_at_R0']:.2f} km/s at R0")
    e = r.get("escape_speed")
    if e:
        m = e["main"]
        md = e["mass_d19_model"]["median"]
        print(f"Route 2  escape speed from {m['n']:,} fast halo stars: v_esc(R0) = {_pm(m['vesc'], nd=0)} km/s, "
              f"k = {m['k']['median']:.2f} (at the prior's edge; k free: "
              f"{e['variants']['k prior 0.5-6 (wide)']:.0f} km/s)")
        print(f"         in Deason et al.'s mass model: M200 = {md['m200_tot_vc230'] / 1e12:.2f}e12 (v_c = 230 rule) "
              f"or {md['m200_tot_dm14'] / 1e12:.2f}e12 (Dutton & Maccio c)")
    d = r.get("deason2019_rebuilt")
    if d:
        rec = d["recipes"].values()
        lo, hi = min(x["mc_bootstrap"]["median"] for x in rec), max(x["mc_bootstrap"]["median"] for x in rec)
        olo, ohi = min(x["our_likelihood"]["median"] for x in rec), max(x["our_likelihood"]["median"] for x in rec)
        print(f"         Deason et al. 2019 rebuilt on their DR2 stars ({d['n_central']}; they had ~240): "
              f"{lo:.0f}-{hi:.0f} km/s with their method over four distance treatments (published 528 +24/-25); "
              f"{olo:.0f}-{ohi:.0f} km/s with ours")
    h = r.get("halo_fits", {})
    if "tr_reflex" in h:
        t = h["tr_reflex"]
        print(f"Route 3  clusters + satellites (LMC reflex fitted): M(<50 kpc) = {_pm(t['m50'], 1e12)}e12, "
              f"M(<100 kpc) = {_pm(t['m100'], 1e12)}e12, M200 = {_pm(t['m200_tot'], 1e12)}e12 Msun")
    loc = r.get("local_density")
    if loc:
        print(f"Route 4  local dark matter from {loc['n_giants']:,} red giants: rho_DM = {loc['rho_dm']:.4f} +- "
              f"{loc['stat']:.4f} (stat) +- {loc['sys']:.4f} (sys) Msun/pc^3 = {loc['rho_dm_gev']:.2f} +- "
              f"{loc['err_gev']:.2f} GeV/cm^3")
    en = r.get("everyday_numbers")
    if en:
        print(f"         so at any moment the Earth holds {en['mass_inside_earth_kg']:.1f} kg of dark matter, and "
              f"{en['through_earth_kg_per_s'] * 1e3:.0f} g of it stream through the planet each second")
    if h:
        print("\nHalo fits (total M200, 1e12 Msun; predicted v_esc to 2 R200, v_c(R0), rho_DM(R0)):")
        for k, v in h.items():
            print(f"  {v['label'][:52]:52s} {_pm(v['m200_tot'], 1e12)}  v_esc {v['vesc_2r200']['median']:.0f}  "
                  f"v_c {v['vc_r0']['median']:.0f}  rho {v['rho_dm_r0']['median']:.4f}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", action="store_true", help="recompute every analysis step")
    ap.add_argument("--check", action="store_true", help="also run test_physics.py")
    args = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=RuntimeWarning)

    import fetch_data
    import figures

    fetch_data.main([])
    run_steps(force=args.force)
    results = collect_results()
    cfg.RESULTS_PATH.write_text(json.dumps(results, indent=1))
    print("Figures")
    for w in figures.main([]):
        print(f"  {Path(w).relative_to(cfg.PROJECT_DIR)}")
    summary(results)
    if args.check:
        import test_physics
        return test_physics.main([])
    return 0


if __name__ == "__main__":
    sys.exit(main())
