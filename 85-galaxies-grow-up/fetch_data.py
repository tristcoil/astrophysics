"""Download and cache everything Q18 needs under data/raw/ (nothing is fetched twice).

    python fetch_data.py                 # everything
    python fetch_data.py catalogs        # one or more steps by name

Steps: catalogs (3D-HST, DJA photometry and spectra, published size and bar catalogues,
0.7 GB), ceers (six JWST mosaics, 5 GB), hubble (stamps of about 1,500 galaxies and stars cut
out of three 2 GB Hubble mosaics by byte range, 80 MB). The last step needs the first two,
because the catalogues decide which galaxies are cut out.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import remote as R  # noqa: E402


def fetch_catalogs(names=None) -> None:
    for rel, url in C.CATALOG_URLS.items():
        if names and rel not in names:
            continue
        dest = C.RAW_DIR / rel
        if dest.exists():
            if str(dest.relative_to(C.DATA_DIR)) not in R.load_manifest():
                R.record(dest, url)
            continue
        print(f"  {rel}", flush=True)
        try:
            R.download(url, dest, streams=5)
        except Exception as err:                       # one dead server must not stop the rest
            print(f"    FAILED: {err!r}", flush=True)
    if (C.RAW_DIR / "vdw" / "allfields.tar").exists():
        unpack_vdw()


def fetch_ceers(bands=None) -> None:
    for band in bands or C.CEERS_BANDS:
        url = C.ceers_mosaic_url(band)
        dest = C.RAW_DIR / "ceers" / url.rsplit("/", 1)[1]
        if not dest.exists():
            print(f"  CEERS {band}", flush=True)
            R.download(url, dest, streams=6, band=band)


def unpack_vdw() -> None:
    """The van der Wel et al. tar holds ten text tables, <field>/<field>_3dhst.v4.1_<band>.galfit."""
    import re
    import tarfile
    ok = re.compile(r"(aegis|cosmos|goodsn|goodss|uds)/\1_3dhst\.v4\.1_f1(25|60)w\.galfit")
    with tarfile.open(C.RAW_DIR / "vdw" / "allfields.tar") as t:
        for m in t.getmembers():
            if not (m.isfile() and ok.fullmatch(m.name)):
                continue
            out = C.RAW_DIR / "vdw" / m.name
            if not out.exists():
                out.parent.mkdir(exist_ok=True)
                out.write_bytes(t.extractfile(m).read())


def fetch_hubble(_=None) -> None:
    import compare_hst
    import familytree
    import hubble
    hubble.fetch()
    hubble.fetch_acs_stars()
    familytree.fetch_hubble(familytree.select())
    compare_hst.fetch_missed()


STEPS = {"catalogs": fetch_catalogs, "ceers": fetch_ceers, "hubble": fetch_hubble}


def main(argv=None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    for name in args or list(STEPS):
        step, _, sub = name.partition(":")
        print(f"[{step}]", flush=True)
        STEPS[step](sub.split(",")) if sub else STEPS[step]()
    return 0


if __name__ == "__main__":
    sys.exit(main())
