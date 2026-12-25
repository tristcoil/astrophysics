"""Build the whole project with one command.

    python run.py            # fetch what is missing, every analysis step (cached steps
                             # reused), every figure, results.json and a summary
    python run.py --force    # recompute every cached step (downloads are never repeated)
    python run.py --check    # also run the self-checks in test_physics.py

The first run downloads ~3 GB (mostly the two DR5 catalogues, read byte range by
byte range out of the 9 GB files at ~1-2 MB/s, so allow an hour or more). Once
``data/`` is filled everything runs offline; ``--force`` then takes a few minutes,
most of it the Lyman-break fits.
"""

from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too


def _step(name: str, t0: list) -> None:
    now = time.time()
    if t0:
        print(f"   ({now - t0[0]:.0f} s)", flush=True)
        t0[0] = now
    else:
        t0.append(now)
    if name:
        print(f"== {name}", flush=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", action="store_true", help="recompute every cached step")
    ap.add_argument("--check", action="store_true", help="also run test_physics.py")
    ap.add_argument("--nproc", type=int, default=6, help="processes for the spectral fits")
    args = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    force = args.force

    import analysis
    import catalog
    import completeness
    import config as C
    import fetch_data
    import figures
    import halo
    import lf
    import selection
    import spectroscopy
    import survey

    t0: list = []
    _step("Data (cached files are not fetched again)", t0)
    fetch_data.main(["catalog", "dr4", "filters", "igm", "instrument", "spectra", "deepfield"])
    _step("Catalogues -> column arrays", t0)
    for field in C.FIELDS:
        catalog.build(field, force=force)
    _step("Survey area and depth", t0)
    survey.run(force)
    _step("Dropout selection", t0)
    selection.run(force)
    _step("Image stamps of the selected galaxies (needs the selection)", t0)
    fetch_data.main(["stamps"])
    _step("Completeness simulation (with and without aperture losses)", t0)
    completeness.run(force)
    completeness.run(force, point_source=True)
    _step("UV luminosity function", t0)
    lf.run(force)
    lf.run(force, point_source=True)
    _step("Halo-model predictions", t0)
    halo.predictions(force)
    _step("Spectra: Lyman-break fits, GN-z11 lines, break vs lines", t0)
    spectroscopy.break_fits(args.nproc, force)
    spectroscopy.gnz11_lines(force)
    spectroscopy.break_vs_lines(force, args.nproc)
    _step("Figures", t0)
    figures.main([])
    _step("Checks against the literature -> results.json", t0)
    res = analysis.run()
    _step("", t0)
    print()
    print(analysis.summary(res))
    if args.check:
        import test_physics
        return test_physics.main([])
    return 0


if __name__ == "__main__":
    sys.exit(main())
