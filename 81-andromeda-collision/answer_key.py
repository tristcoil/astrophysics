"""Check our re-implementation against Sawala et al.'s own per-sample outputs.

    python answer_key.py            # all 29 stored runs (about 160,000 orbit integrations)
    python answer_key.py --quick    # the 2,500-sample runs only

Sawala et al. published, for every run in their paper, the sampled inputs of each Monte Carlo
realisation ("observables" files) and its outcome ("summary" files: merger step and minimum
distance of the MW-M31, LMC-MW and M33-M31 pairs). Two independent checks:

1. our sampler reproduces their sampled inputs (same seeds, same truncated normals);
2. our orbit code, fed *their* inputs, reproduces their outcome sample by sample.
"""

from __future__ import annotations

import argparse
import json
import re
import sys

import numpy as np

import config as cfg
import inputs
import montecarlo as mc
import orbits

STATS_DIR = cfg.EXTRACT_DIR / "sawala2025_stats"
OUT_PATH = cfg.DERIVED_DIR / "answer_key.json"


def runs(min_n: int = 2500) -> list[dict]:
    """The stored runs, parsed from the file names."""
    out = []
    for f in sorted(STATS_DIR.glob("summary_file_gx-*.npz")):
        m = re.match(r"summary_file_gx-(?P<gx>[A-Z0-9-]+)_Ns-(?P<n>\d+)_(?P<variant>\w+?)_DF-(?P<df>\w+?)"
                     r"(?:_clip-(?P<clip>[\d.]+))?_soft-(?P<soft>\d+)_merge-(?P<merge>\d+)\.npz", f.name)
        if not m:
            raise ValueError(f.name)
        d = m.groupdict()
        n = int(d["n"])
        if n < min_n:
            continue
        out.append(dict(stem=f.name[len("summary_file_"):-4], galaxies=tuple(d["gx"].split("-")), n=n,
                        variant=d["variant"], df=d["df"],
                        clip=float(d["clip"]) if d["clip"] else 1e9,
                        softening=float(d["soft"]), merge_r=float(d["merge"])))
    return out


def load(stem: str) -> tuple[dict, dict]:
    with np.load(STATS_DIR / f"observables_file_{stem}.npz", allow_pickle=False) as z:
        obs = {k: z[k] for k in z.files}
    with np.load(STATS_DIR / f"summary_file_{stem}.npz", allow_pickle=False) as z:
        summ = {k: z[k] for k in z.files}
    return obs, summ


def scenario_for(run: dict) -> inputs.Scenario:
    base = {("fiducial", True): inputs.SAWALA, ("vdM2019", True): inputs.SAWALA_VDM2019,
            ("fiducial", False): inputs.SAWALA_2500, ("vdM2019", False): inputs.SAWALA_VDM2019_2500}
    sc = base[(run["variant"], run["n"] == 50000)]
    return inputs.Scenario(sc.name, sc.label, sc.priors, run["galaxies"], run["clip"], sc.note)


def check_sampler(run: dict, obs: dict) -> float:
    """Largest relative difference between our draws and their stored inputs."""
    ours = mc.draw(scenario_for(run), run["n"])
    worst = 0.0
    for k in inputs.SAMPLING_ORDER:
        worst = max(worst, float(np.max(np.abs(ours[k] - obs[k]) / np.maximum(np.abs(obs[k]), 1e-30))))
    return worst


def replicate(run: dict, obs: dict) -> dict:
    physics = orbits.Physics(name=f"sawala_s{run['softening']:g}_m{run['merge_r']:g}_{run['df']}",
                             softening=run["softening"], merge_r=run["merge_r"], df=run["df"])
    samples = {k: np.asarray(obs[k], dtype=float) for k in inputs.SAMPLING_ORDER}
    sc = scenario_for(run)
    res = mc.simulate(sc, physics, run["n"], galaxies=run["galaxies"], samples=samples,
                      tag=f"sawala_stored:{run['stem']}")
    return mc.sawala_summary(res)


def compare(run: dict, ours: dict, theirs: dict) -> dict:
    row = dict(stem=run["stem"], n=run["n"])
    for label in ("M31_MW", "LMC_MW", "M33_M31"):
        key = f"idx_merger_{label}"
        if key not in ours:
            continue
        a, b = ours[key], theirs[key]
        same_flag = (a >= 0) == (b >= 0)
        both = (a >= 0) & (b >= 0)
        dmin_a, dmin_b = ours[f"dmin_{label}_array"], theirs[f"dmin_{label}_array"]
        row[label] = dict(
            theirs=float(np.mean(b > 0)), ours=float(np.mean(a > 0)),
            flag_agree=float(np.mean(same_flag)), index_equal=float(np.mean(a == b)),
            n_flag_differ=int(np.sum(~same_flag)),
            max_index_diff=int(np.max(np.abs(a[both] - b[both]))) if both.any() else 0,
            dmin_median_reldiff=float(np.median(np.abs(dmin_a / dmin_b - 1))),
            dmin_frac_within_1pct=float(np.mean(np.abs(dmin_a / dmin_b - 1) < 0.01)))
    return row


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--quick", action="store_true", help="skip the two 50,000-sample runs")
    args = ap.parse_args(argv)
    rows = []
    for run in runs():
        if args.quick and run["n"] > 2500:
            continue
        obs, theirs = load(run["stem"])
        samp = check_sampler(run, obs)
        ours = replicate(run, obs)
        row = compare(run, ours, theirs)
        row["sampler_max_reldiff"] = samp
        rows.append(row)
        r = row["M31_MW"]
        print(f"  {run['stem'][:70]:70s} sampler {samp:7.1e}  MW-M31 theirs {r['theirs']:.4f} "
              f"ours {r['ours']:.4f}  flags agree {r['flag_agree']:.5f}  index equal {r['index_equal']:.5f}",
              flush=True)
    OUT_PATH.write_text(json.dumps(rows, indent=1))
    worst = min(r["M31_MW"]["flag_agree"] for r in rows)
    print(f"worst per-sample agreement of the MW-M31 merger flag: {worst:.5f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
