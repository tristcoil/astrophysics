"""Build the whole project with one command.

    python run.py            # fetch what is missing, every analysis step (cached steps are
                             # reused), every figure, results.json, the page and a summary
    python run.py --force    # compute every step again (downloads are never repeated)
    python run.py --check    # also run the self-checks in test_physics.py

The first run downloads about 6 GB and unpacks the six JWST mosaics into working copies that
take another 11 GB on disk. The computing takes three to four hours on eight cores: about 13
minutes per filter for 8,000 fits, 3 per filter for the artificial galaxies, an hour for the
shapes and bars of galaxies moved to higher redshift, ten minutes for the portraits of the
interactive page. Nearly every long step can be interrupted and picks up where it stopped.
Afterwards everything runs offline from the cached tables in about five minutes.
"""

from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

#: Computed tables in data/derived/; --force moves them to data/scratch/previous/
PRODUCTS = ("ceers_master.csv", "psf_*.npz", "psf_stars_*.csv", "fits_*.csv", "hst_shift.csv", "injections_*.csv", "vdw14_sample.csv",
            "size_*.csv", "shapes*.csv", "bar_*.jsonl", "family_tree.csv")


def _step(name: str, t0: list) -> None:
    now = time.time()
    if t0:
        print(f"   ({now - t0[0]:.0f} s)", flush=True)
        t0[0] = now
    else:
        t0.append(now)
    if name:
        print(f"== {name}", flush=True)


def set_aside() -> None:
    import config as C
    old = C.DATA_DIR / "scratch" / "previous"
    old.mkdir(parents=True, exist_ok=True)
    for pattern in PRODUCTS:
        for f in C.DERIVED_DIR.glob(pattern):
            f.replace(old / f.name)
    for pattern in ("*.partial", "portraits_*.npz"):
        for f in (C.DATA_DIR / "scratch").glob(pattern):
            f.unlink()


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", action="store_true", help="compute every step again")
    ap.add_argument("--check", action="store_true", help="also run test_physics.py")
    ap.add_argument("--nproc", type=int, default=8, help="processes for the long steps")
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    if a.force:
        set_aside()

    import analysis
    import bar_profiles
    import bar_tests
    import explorer
    import fetch_data
    import figures
    import fit_all
    import growth
    import hubble
    import restframe
    import shape3d
    import shapes
    import simulate

    t0: list = []
    _step("Data (cached files are not fetched again)", t0)
    fetch_data.main([])
    for b in restframe.BANDS:
        _step(f"Blur and Sersic fits, {b}", t0)
        fit_all.run(b, a.nproc)
    _step("The same fits on Hubble's F160W image", t0)
    hubble.measure_all(a.nproc)
    _step("Artificial galaxies of known size", t0)
    for b in restframe.BANDS:
        simulate.run(b, 900, workers=a.nproc)
    _step("Size against mass, and its growth", t0)
    growth.main()
    growth.variants(a.nproc)
    _step("Three-dimensional shapes from axis ratios", t0)
    shape3d.main()
    shape3d.control()
    _step("Model-free shapes, real galaxies and the moved control", t0)
    shapes.real(a.nproc)
    shapes.moved(a.nproc)
    _step("Bars: ellipse profiles, moved galaxies, artificial discs", t0)
    for b in ("F200W", "F444W"):
        bar_profiles.run(b, a.nproc)
    bar_tests.moved(a.nproc)
    bar_tests.models(a.nproc)
    _step("Figures", t0)
    figures.main([])
    _step("All numbers -> results.json", t0)
    res = analysis.run()
    _step("Interactive page", t0)
    explorer.main()
    _step("", t0)
    print()
    print(analysis.summary(res))
    if a.check:
        import test_physics
        return test_physics.main([])
    return 0


if __name__ == "__main__":
    sys.exit(main())
