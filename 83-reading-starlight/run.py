"""Build the whole project with one command.

    python run.py            # fetch what is missing, then every step (cached steps reused):
                             # results.json, tables, figures and the interactive page
    python run.py --force    # recompute every cached step (downloads are never repeated)
    python run.py --check    # also run the self-checks in test_physics.py
    python run.py --nproc 4  # processes for the redshifts and the gas lines (default 6)

The first run downloads about 3 GB, most of it star and quasar spectra, and keeps it in
``data/``. After that nothing needs a network.
"""

from __future__ import annotations

import os

# The parallel steps start their own processes; one linear-algebra thread in each is fastest.
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", action="store_true", help="recompute every cached step")
    ap.add_argument("--check", action="store_true", help="also run test_physics.py")
    ap.add_argument("--nproc", type=int, default=min(6, os.cpu_count() or 1), help="processes for the fits")
    args = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    warnings.filterwarnings("ignore", category=FutureWarning)
    force, n = args.force, max(1, args.nproc)

    import analysis
    import blind
    import bpt
    import emission
    import explorer
    import fetch_data
    import figures
    import library
    import quasars
    import templates

    steps = (
        ("Data (cached files are not fetched again)", lambda: fetch_data.main([])),
        ("Star library: 10,252 spectra to rest, on one grid", lambda: library.build(force)),
        ("Templates for the redshifts, from real stars", lambda: templates.build(force)),
        ("Eight plates, 5,120 fibres, read blind", lambda: blind.read_all(force, n)),
        ("Gas lines of the plates' galaxies", lambda: emission.measure_plates(blind.read_all(), force, n)),
        ("The same galaxies at rest, stars and gas apart", lambda: emission.rest_spectra(force, n)),
        ("Quasars: one grid", lambda: quasars.load(force)),
        ("Quasars: line by line", lambda: (quasars.measure(force, n), quasars.unblended_ciii(force, n))),
        ("Quasars: read blind", lambda: quasars.read_blind(force, n)),
        ("656,691 catalogued galaxies", lambda: bpt.load(force)),
        ("Every number -> results.json, tables/", lambda: analysis.run(force)),
        ("Figures", lambda: figures.main([])),
        ("The interactive page", lambda: explorer.write(force)),
    )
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
