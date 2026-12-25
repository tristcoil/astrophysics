"""Run the whole project end to end.

    python run.py                    # every stage whose output is missing, then figures + summary
    python run.py --force siren      # redo named stages even if their outputs exist
    python run.py --offline          # skip the download stage (cache already warm)
    python run.py --list             # the stages, and which are cached

The first run downloads ~1.9 GB and takes one to two hours of computing on
8 cores: the template-bank search (~15 min) and four nested-sampling runs
(~7-15 min each) dominate. Every stage writes its products to data/derived/ and is
skipped when they are present, so a second run takes about two minutes
(analysis, figures, explorer page and the summary table).

The LALSuite cross-checks (crosscheck_lal.py) need a separate environment
with LALSuite installed and are not run from here; see README.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import warnings

import config

D = config.DERIVED_DIR


def _frame():
    import strain

    out = strain.validate_frame()
    (D / "frame_validation.json").write_text(json.dumps(out, indent=1))
    return out


def _fetch():
    import fetch_data

    return fetch_data.fetch_all(quiet=True)


def _search():
    import search

    return search.main()


def _pe(tag):
    def go():
        import pe

        if tag in pe.COMBINED:
            for part in pe.COMBINED[tag]:
                if not (D / f"pe_{part}.npz").exists():
                    pe.run(part, n_proc=ARGS.procs)
            return pe.combine_hemispheres(tag)
        return pe.run(tag, n_proc=ARGS.procs)
    return go


def _module(name, fn="analyse"):
    def go():
        mod = __import__(name)
        return getattr(mod, fn)()
    return go


#: (name, what it does, function, output that marks it done -- None = always run)
STAGES = [
    ("fetch", "download and verify the data (~1.9 GB once)", _fetch, None),
    ("frame", "check the glitch-subtracted Livingston frame", _frame, D / "frame_validation.json"),
    ("search", "matched-filter search with our TaylorF2 bank", _search, D / "search.json"),
    ("pe_fixed_sky", "parameter estimation, sky fixed to the kilonova", _pe("fixed_sky"),
     D / "pe_fixed_sky.npz"),
    ("pe_free_sky", "parameter estimation, free sky, H1+L1+V1", _pe("free_sky"), D / "pe_free_sky.npz"),
    ("pe_free_sky_hl", "parameter estimation, free sky, LIGO only (two hemispheres)", _pe("free_sky_hl"),
     D / "pe_free_sky_hl.npz"),
    ("gbm", "Fermi GBM light curves and the gamma-ray onset", _module("gbm"), D / "gbm.json"),
    ("siren", "standard siren: H0", _module("siren"), D / "siren.json"),
    ("fundamental", "speed of gravity and the Shapiro delay", _module("fundamental"), D / "fundamental.json"),
    ("analysis", "Q-transforms, sky maps, detector responses, results.json", _module("analysis", "main"), None),
    ("figures", "the eight figures", _module("figures", "make_all"), None),
    ("explorer", "the interactive page (figures/merger_explorer.html)", _module("explorer", "build"), None),
]


def _fmt(v):
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(_fmt(x) for x in v) + "]"
    if isinstance(v, float):
        return f"{v:.4g}"
    return str(v)


def print_summary():
    res = json.loads(config.RESULTS_PATH.read_text())
    checks = res["checks"]
    print("\n" + "=" * 110)
    print("GW170817 and GRB 170817A: our measurements vs the published values")
    print("=" * 110)
    for c in checks:
        mark = "ok  " if c["agrees"] else "DIFF"
        print(f"  [{mark}] {c['quantity'][:52]:<52} {_fmt(c['ours']):>22}   {_fmt(c['published']):<22}")
        if c.get("note"):
            print(f"         {'':<52} {'':>22}   ({c['note']})")
    n_ok = sum(c["agrees"] for c in checks)
    print(f"\n  {n_ok}/{len(checks)} agree within the stated tolerances (see analysis.py for each).")


def main(argv=None) -> int:
    global ARGS
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--force", nargs="*", default=[], help="stages to redo even if cached")
    parser.add_argument("--offline", action="store_true", help="skip the download stage")
    parser.add_argument("--procs", type=int, default=8, help="processes for search and sampling (default 8)")
    parser.add_argument("--list", action="store_true", help="list the stages and exit")
    ARGS = parser.parse_args(argv)
    names = [s[0] for s in STAGES]
    unknown = [f for f in ARGS.force if f not in names]
    if unknown:
        parser.error(f"unknown stage(s) {unknown}; stages are {names}")
    if ARGS.list:
        for name, what, _fn, out in STAGES:
            state = "always" if out is None else ("cached" if out.exists() else "to do")
            print(f"  {name:15s} {state:7s} {what}")
        return 0
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    for name, what, fn, out in STAGES:
        if name == "fetch" and ARGS.offline:
            continue
        if out is not None and out.exists() and name not in ARGS.force:
            print(f"  {name:15s} cached")
            continue
        print(f"  {name:15s} {what} ...", flush=True)
        t0 = time.time()
        fn()
        print(f"  {name:15s} done in {time.time() - t0:.0f} s", flush=True)
    print_summary()
    return 0


ARGS = None

if __name__ == "__main__":
    sys.exit(main())
