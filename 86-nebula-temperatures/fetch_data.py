"""Download everything Q9 needs (no account anywhere), a named set at a time.

    python fetch_data.py                  # everything
    python fetch_data.py --only ngc7009   # one set
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import io
import sys
import tarfile
import time
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import remote as R  # noqa: E402
from astropy.io import fits  # noqa: E402
from cubes import block_mean  # noqa: E402


def fetch_atomic() -> None:
    """The published atomic data tables, taken out of the PyNeb wheel (nothing in it is run)."""
    names = {f"atomic_data/{f}.dat" for choices in C.ATOMIC_DATA.values() for f in choices[1:]}
    names |= {f"atomic_data/{f}.dat" for alt in C.ATOMIC_ALTERNATIVES.values()
              for files in alt for f in files[1:]}
    names |= {f"atomic_data/levels/{files[0]}.dat" for files in C.ATOMIC_DATA.values()}
    names |= {f"atomic_data_fits/{f}" for f in C.RECOMBINATION_FILES}
    names |= {f"atomic_data/{f}" for f in C.RECOMBINATION_TEXT}
    if all((C.ATOMIC_DIR / Path(n).name).exists() for n in names):
        return
    wheel = C.RAW_DIR / Path(C.PYNEB_WHEEL_URL).name
    R.download(C.PYNEB_WHEEL_URL, wheel, sha256=C.PYNEB_WHEEL_SHA256)
    if R.file_hash(wheel) != C.PYNEB_WHEEL_SHA256:
        raise RuntimeError("the PyNeb wheel is not the expected file")
    C.ATOMIC_DIR.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(wheel) as z:
        available = set(z.namelist())
        for name in sorted(names):
            # a few older tables live in a subfolder for data PyNeb no longer recommends
            inside = next(p for p in (f"pyneb/{name}",
                                      f"pyneb/atomic_data/deprecated/{Path(name).name}")
                          if p in available)
            dest = C.ATOMIC_DIR / Path(name).name
            dest.write_bytes(z.read(inside))
            R.record(dest, f"{C.PYNEB_WHEEL_URL}#{inside}")
    wheel.unlink()
    print(f"Atomic data: {len(names)} tables")


def ngc7009_path(name: str, window: tuple) -> Path:
    return C.RAW_DIR / "ngc7009" / name / f"{window[0]}-{window[1]}.fits"


def fetch_ngc7009() -> None:
    """About 100 wavelength windows from four MUSE cubes, cut out by the ESO archive."""
    circle = (*C.NGC7009_CENTRE, C.NGC7009_RADIUS)
    order = ("ext_short", "ext_deep", "nom_deep", "nom_short")
    jobs = [(name, w) for name in order for w in C.NGC7009_WINDOWS[name]
            if not ngc7009_path(name, w).exists()]
    print(f"NGC 7009: {len(jobs)} cutouts to fetch", flush=True)
    t0 = time.time()

    def one(job):
        name, window = job
        path = R.eso_cutout(C.NGC7009_CUBES[name], circle, window, ngc7009_path(name, window))
        print(f"  {name} {window[0]}-{window[1]} A: {path.stat().st_size / 1e6:.0f} MB "
              f"({(time.time() - t0) / 60:.0f} min)", flush=True)

    with cf.ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(one, jobs))


def jwst_cube_path(position: int, band: str) -> Path:
    return C.RAW_DIR / "ring" / f"pos{position}" / f"{band}.fits"


def fetch_ring_jwst() -> None:
    """JWST spectral cubes at two positions and five images of the Ring Nebula."""
    print("Ring Nebula: JWST", flush=True)
    for pos, (mrs, nirspec) in C.JWST_POSITIONS.items():
        for band in C.MRS_BANDS + C.NIRSPEC_BANDS:
            obs, inst = (mrs, "miri") if band.startswith("ch") else (nirspec, "nirspec")
            path = jwst_cube_path(pos, band)
            if not path.exists():
                R.fits_head(f"{C.MAST_FILE}JWST/product/jw01558-{obs}_{inst}_{band}_s3d.fits",
                            path, extensions=2)
                print(f"  position {pos} {band}: {path.stat().st_size / 1e6:.0f} MB", flush=True)
    for name, stem in C.JWST_IMAGES.items():
        path = C.RAW_DIR / "ring" / "images" / f"jwst_{name}.fits"
        if not path.exists():
            R.fits_head(f"{C.MAST_FILE}JWST/product/jw01558-{stem}_i2d.fits", path, extensions=1)
            print(f"  {name}: {path.stat().st_size / 1e6:.0f} MB", flush=True)


def fetch_ring_hst() -> None:
    """Ten Hubble images of the Ring Nebula."""
    print("Ring Nebula: Hubble", flush=True)
    for name, file in C.HST_IMAGES.items():
        path = C.RAW_DIR / "ring" / "images" / f"hst_{name}.fits"
        if not path.exists():
            R.fits_head(f"{C.MAST_FILE}HST/product/{file}", path, extensions=1)
            print(f"  {name}: {path.stat().st_size / 1e6:.0f} MB", flush=True)


def fetch_ring_single() -> None:
    """Seven single Hubble exposures of the two faintest lines (one chip each, 50 MB)."""
    print("Ring Nebula: single Hubble exposures", flush=True)
    for name, (files, chip) in C.HST_SINGLE.items():
        for file in files:
            path = C.RAW_DIR / "ring" / "single" / f"{name}_{file}.fits"
            if not path.exists():
                R.fits_pick(f"{C.MAST_FILE}HST/product/{file}_flc.fits", path,
                            {("SCI", chip), ("DQ", chip)})
                print(f"  {name} {file}: {path.stat().st_size / 1e6:.0f} MB", flush=True)


def fetch_orion_ppak() -> None:
    """8,281 fibre spectra of the Orion Nebula and their positions, from the Internet Archive."""
    for name, url in C.ORION_PPAK_FILES.items():
        path = C.RAW_DIR / "orion_ppak" / name
        if path.exists() and path.stat().st_size == C.ORION_PPAK_BYTES[name]:
            continue
        print(f"Orion (PPAK): {name}", flush=True)
        R.stream(url, path, C.ORION_PPAK_BYTES[name])


def orion_muse_path(window: tuple) -> Path:
    return C.RAW_DIR / "orion_muse" / f"{window[0]}-{window[1]}.npy"


def muse_channels(window: tuple) -> np.ndarray:
    wave = C.MUSE_ORION_WAVE[0] + C.MUSE_ORION_WAVE[1] * np.arange(C.MUSE_ORION_SHAPE[0])
    return np.flatnonzero((wave >= window[0]) & (wave <= window[1]))


def fetch_orion_muse() -> None:
    """Eleven wavelength windows of the MUSE mosaic of Orion, averaged over 2 x 2 pixels while they
    arrive (4.4 GB fetched, 1.1 GB kept), and twelve maps that its team published."""
    folder = C.RAW_DIR / "orion_muse"
    for file in C.MUSE_ORION_MAPS.values():
        R.download(C.MUSE_ORION_MAPS_URL + file, folder / file, quiet=True)
    for file in C.MUSE_ORION_LINES.values():
        path = (folder / file).with_suffix(".npy")
        if path.exists():
            continue
        whole = R.download(C.MUSE_ORION_MAPS_URL + file, folder / file, quiet=True)
        with fits.open(whole) as h:
            image = np.squeeze(next(x.data for x in h if x.data is not None)).astype(float)
        np.save(path, block_mean(image, 2).astype("f4"))
        R.record(path, C.MUSE_ORION_MAPS_URL + file, note="averaged over 2 x 2 pixels")
        R.discard(whole)
    _, ny, nx = C.MUSE_ORION_SHAPE
    plane, step = 4 * ny * nx, 3

    def piece(first: int, last: int) -> np.ndarray:
        body = R._range(C.MUSE_ORION, C.MUSE_ORION_START + first * plane,
                        C.MUSE_ORION_START + last * plane)
        if len(body) != (last - first) * plane:
            raise RuntimeError(f"channels {first}-{last}: short answer")
        return block_mean(np.frombuffer(body, ">f4").reshape(-1, ny, nx).astype("f4"), 2).astype("f4")

    for window in C.MUSE_ORION_WINDOWS:
        path = orion_muse_path(window)
        if path.exists():
            continue
        t0, k = time.time(), muse_channels(window)
        starts = range(k[0], k[-1] + 1, step)
        with cf.ThreadPoolExecutor(max_workers=6) as pool:
            parts = list(pool.map(lambda a: piece(a, min(a + step, k[-1] + 1)), starts))
        tmp = path.with_suffix(".part.npy")
        np.save(tmp, np.concatenate(parts))
        tmp.replace(path)
        R.record(path, C.MUSE_ORION, note=f"channels {k[0]}-{k[-1]}, averaged over 2 x 2 pixels")
        print(f"Orion (MUSE): {window[0]}-{window[1]} A, {len(k)} channels "
              f"({time.time() - t0:.0f} s)", flush=True)


def proplyd_path(window: tuple) -> Path:
    return C.RAW_DIR / "proplyd" / C.PROPLYD / f"{window[0]}-{window[1]}.fits"


def fetch_proplyd() -> None:
    """Four wavelength windows (140 MB) of the MUSE cube of one proplyd in Orion."""
    for window in C.PROPLYD_WINDOWS:
        path = proplyd_path(window)
        if not path.exists():
            R.eso_cutout(C.PROPLYD_CUBE, C.PROPLYD_CIRCLE, window, path)
            print(f"Orion: proplyd {C.PROPLYD}, {window[0]}-{window[1]} A: "
                  f"{path.stat().st_size / 1e6:.0f} MB", flush=True)


def fetch_orion_slits() -> None:
    """The source of one preprint (0.6 MB); its figures hold the temperatures along four slits of
    Hubble's spectrograph (Rubin et al. 2003)."""
    path = C.HUBBLE_SLITS_PATH
    if path.exists():
        return
    body = R.http_get(C.HUBBLE_SLITS_URL, cap=5_000_000)
    with tarfile.open(fileobj=io.BytesIO(body)) as t:
        if not set(C.HUBBLE_SLITS_FIGURES) <= set(t.getnames()):
            raise RuntimeError("the source of astro-ph/0212244 does not hold the expected figures")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(body)
    R.record(path, C.HUBBLE_SLITS_URL)
    print("Orion: figures of Rubin et al. (2003)", flush=True)


SETS = {"atomic": fetch_atomic, "ngc7009": fetch_ngc7009, "ring_jwst": fetch_ring_jwst,
        "ring_hst": fetch_ring_hst, "ring_single": fetch_ring_single,
        "orion": fetch_orion_ppak, "orion_muse": fetch_orion_muse, "proplyd": fetch_proplyd,
        "orion_slits": fetch_orion_slits}


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--only", nargs="*", choices=sorted(SETS), default=None)
    args = ap.parse_args(argv)
    for name, job in SETS.items():
        if args.only is None or name in args.only:
            job()


if __name__ == "__main__":
    main()
