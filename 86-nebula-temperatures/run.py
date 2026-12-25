"""Build the whole project with one command.

    python run.py            # fetch what is missing, then every step (cached steps reused):
                             # results.json, the figures and the interactive page
    python run.py --force    # recompute every cached step (downloads are never repeated)
    python run.py --check    # also run the self-checks in test_physics.py
    python run.py --offline  # do not look for missing downloads

The first run downloads about 11 GB and keeps 7.6 GB of it in ``data/``: parts of the MUSE mosaic
of Orion (4.5 GB pass through, 1.2 GB stay), cut-outs of MUSE cubes of NGC 7009, the fibre spectra
of Orion, Hubble images and Webb spectra and images of the Ring. The archives are slow; count on
four to five hours. After that nothing needs a network, and computing everything again takes ten
minutes.
"""

from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402,F401  (first: one thread per process)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", action="store_true", help="recompute every cached step")
    ap.add_argument("--check", action="store_true", help="also run test_physics.py")
    ap.add_argument("--offline", action="store_true", help="use only what is on disk")
    args = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    if args.force:
        for old in C.CACHE_DIR.glob("*.npz"):          # made by these steps, from data/raw
            old.unlink()

    import analysis
    import explorer
    import fetch_data
    import figures
    import ngc7009
    import orion
    import ppak
    import ring

    steps = [
        ("Orion: 8,281 fibre spectra, 40 lines each", ppak.lines),
        ("Orion: line maps from the MUSE mosaic", orion.lines),
        ("NGC 7009: line maps from four MUSE cubes", ngc7009.all_lines),
        ("NGC 7009: dust, density, temperature, oxygen", ngc7009.all_physics),
        ("The Ring: temperature maps from Hubble images", ring.hubble),
        ("The Ring: its finest structure, twice", lambda: [ring.small_scales(k) for k in
                                                           ("FQ437N", "FQ575N")]),
        ("The Ring: is that structure real?", ring.small_checks),
        ("The Ring: knots of molecular hydrogen", ring.knot_test),
        ("Every number -> results.json", analysis.run),
        ("Figures", lambda: figures.main([])),
        ("The interactive page", explorer.write),
    ]
    if not args.offline:
        steps.insert(0, ("Data (files on disk are not fetched again)",
                         lambda: fetch_data.main([])))
    begin = time.time()
    for name, step in steps:
        print(f"== {name}", flush=True)
        t0 = time.time()
        step()
        print(f"   ({time.time() - t0:.0f} s)", flush=True)
    print(f"\nDone in {(time.time() - begin) / 60:.1f} minutes.\n")
    print(analysis.summary())
    if args.check:
        import test_physics
        return test_physics.main([])
    return 0


if __name__ == "__main__":
    sys.exit(main())
