"""Download and cache everything the project needs, all public, no account.

1. **Hubble** (Space Telescope Science Institute, public S3 bucket): every exposure of the yearly monitoring
   pair (blue and red), plus the [O III] and H-alpha images, 1994 to 2025: the list is exposures.csv. Only the
   detector chip that holds the supernova is fetched, by HTTP byte range.
2. **Gaia DR4** (ESA archive): the stars around the supernova, which tie all images to one frame.
3. **IUE** (MAST): the short-wavelength ultraviolet spectra of 1987-1994, for the ring's light curves.
4. **Chandra** (Chandra X-ray Center): the X-ray events of the monitoring observations.
5. **Webb** (MAST): the parts of the spectral image cubes around the lines of the central source.
6. **Very Large Telescope** (ESO archive): spectra of 2017 and 2024 (UVES) and parts of a cube of 2023 (MUSE).
7. **Filter curves** (SVO) and **measured point-spread functions** (J. Anderson's STDPSF library, STScI).

Everything lands in data/ with data/manifest.json recording source, date and SHA-256 of each file.
Files already present are skipped, so an interrupted download simply continues.

    python fetch_data.py                  # everything
    python fetch_data.py --only gaia      # gaia | iue | filters | psf | foc | hubble | webb | eso | chandra
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import re
import shutil
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits

import config as C
import remote as R

GROUPS = ("gaia", "iue", "filters", "psf", "foc", "hubble", "webb", "eso", "chandra")
IUE = "https://archive.stsci.edu/pub/iue/data/"


def tap(query: str) -> bytes:
    """Ask the Gaia archive. Direct queries are refused when it is busy, so fall back on its job queue."""
    base = "https://gea.esac.esa.int/tap-server/tap/"
    form = dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)
    head = {"User-Agent": R.AGENT}

    def ask(url: str, data: dict | None = None):
        body = urllib.parse.urlencode(data).encode() if data else None
        return urllib.request.urlopen(urllib.request.Request(url, data=body, headers=head), timeout=180)

    last: Exception | None = None
    for i in range(12):
        try:
            with ask(base + "sync", form) as r:
                return r.read()
        except (OSError, urllib.error.URLError) as err:
            last = err
        try:
            with ask(base + "async", form | dict(PHASE="RUN")) as r:
                job = r.url                                  # the server redirects to the new job's page
            for _ in range(120):
                time.sleep(10)
                with ask(job + "/phase") as r:
                    phase = r.read().decode().strip()
                if phase == "COMPLETED":
                    with ask(job + "/results/result") as r:
                        return r.read()
                if phase in ("ERROR", "ABORTED"):          # the query itself is wrong: say why, do not retry
                    with ask(job + "/error") as r:
                        raise RuntimeError(f"Gaia archive refused the query: {r.read().decode()[:600]}")
        except (OSError, urllib.error.URLError) as err:
            last = err
        time.sleep(min(120, 10 * 2**i))
    raise OSError(f"Gaia archive: {last}")


def gaia_job(table: str, name: str, radius: float):
    cols = ("source_id,ref_epoch,ra,dec,ra_error,dec_error,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,"
            "ra_dec_corr,ra_pmra_corr,dec_pmdec_corr,ruwe,phot_g_mean_mag,phot_bp_mean_mag,"
            "phot_rp_mean_mag")
    q = f"SELECT {cols} FROM {table} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{C.RA0},{C.DEC0},{radius}))"

    def do(dest: Path) -> dict:
        raw = tap(q)
        if not raw.startswith(b"source_id") or raw.count(b"\n") < 20:
            raise OSError(f"unexpected answer from the Gaia archive: {raw[:200]!r}")
        dest.write_bytes(raw)
        return {}
    return C.GAIA / name, do, dict(url="https://gea.esac.esa.int/tap-server/tap", query=q)


def iue_jobs():
    """One extracted low-resolution spectrum per exposure (MXLO file); the list is iue_spectra.csv."""
    out = []
    with open(C.HERE / "iue_spectra.csv", newline="") as f:
        for r in csv.DictReader(f):
            name = r["name"].lower()
            url = f"{IUE}{name[:3]}/{int(name[3:]) // 1000 * 1000:05d}/{name}.mxlo.gz"

            def do(dest: Path, url=url) -> dict:
                raw = gzip.decompress(R.get(url))
                if not raw.startswith(b"SIMPLE"):
                    raise OSError(f"{url}: not a FITS file")
                dest.write_bytes(raw)
                return {}
            out.append((C.IUE / f"{name}.mxlo", do, dict(url=url)))
    return out


FULL_FRAME = ((0, 1100), (180, 860))               # columns and rows around the supernova in the 2024-25 exposures


def hubble_job(e: C.Exposure):
    """One chip of an exposure: the whole PC chip, HRC image or WFC3 subarray; a cut of WFC3 full frames."""
    full = e.camera == "UVIS" and e.mjd > 60500          # from August 2024 on the whole detector is read out

    def do(dest: Path) -> dict:
        if full:
            return R.fetch_cut(e.key, dest, e.chip, *FULL_FRAME)
        return R.fetch_hdus(e.key, dest, lambda name, ver: name in ("PRIMARY", "D2IMARR", "WCSDVARR") or
                            (name in ("SCI", "DQ") and ver == e.chip))
    return e.path, do, dict(url=R.S3 + e.key)


def foc_jobs():
    """Hubble's first look at the ring (Faint Object Camera, 1990-94), from MAST: these are not in the bucket."""
    out = []
    with open(C.HERE / "foc_images.csv", newline="") as f:
        for r in csv.DictReader(f):
            url = f"{R.MAST}HST/product/{r['name']}_c1f.fits"

            def do(dest: Path, url=url) -> dict:
                raw = R.get(url)
                if not raw.startswith(b"SIMPLE"):
                    raise OSError(f"{url}: not a FITS file")
                dest.write_bytes(raw)
                return {}
            out.append((C.RAW / "foc" / f"{r['name']}_c1f.fits", do, dict(url=url)))
    return out


def webb_jobs():
    """Slices of the pipeline's spectral cubes around the lines we use (config.CUBES)."""
    out = [(C.JWST / f"{name}.fits", lambda dest, k=key, w=windows: R.fetch_planes(k, dest, w), dict(url=R.S3 + key))
           for name, (key, windows) in C.CUBES.items()]
    return out + [(C.JWST / f"{name}.fits", lambda dest, k=key: R.fetch_column(k, dest, 1.7), dict(url=R.S3 + key)) for name, key in C.SCANS.items()]


def eso_jobs():
    """Finished spectra as they are (10 MB each); of the 3 GB cube a small circle, two stretches of wavelength."""
    def download(url: str, dest: Path) -> dict:
        part = dest.with_suffix(".part")
        with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": R.AGENT}), timeout=600) as r, open(part, "wb") as f:
            shutil.copyfileobj(r, f, 1 << 20)
        with open(part, "rb") as f:
            if f.read(6) != b"SIMPLE":
                raise OSError("the answer is not a FITS file")
        if part.stat().st_size % 2880:
            raise OSError("the file is cut short")
        part.rename(dest)
        return {}

    out = []
    with open(C.HERE / "uves_spectra.csv", newline="") as f:
        for r in csv.DictReader(f):
            url = C.ESO_FILE + r["id"]
            out.append((C.ESO / f"uves_{r['id'].replace(':', '-')}.fits", lambda dest, url=url: download(url, dest), dict(url=url)))
    for name, (lo, hi) in C.MUSE_BANDS.items():
        url = C.ESO_SODA + "?" + urllib.parse.urlencode({"ID": C.MUSE, "CIRCLE": f"{C.MUSE_PLACE[0]:.6f} {C.MUSE_PLACE[1]:.6f} {C.MUSE_RADIUS / 3600:.6f}", "BAND": f"{lo * 1e-10:.6e} {hi * 1e-10:.6e}"})
        out.append((C.ESO / f"muse_{name}.fits", lambda dest, url=url: download(url, dest), dict(url=url)))
    return out


CXC = "https://cxc.cfa.harvard.edu/"


def chandra_jobs():
    """The list is chandra_obs.csv. From observations with the high-energy grating: the spectra spread out by it, with the
    telescope's sensitivity on that very day. From the yearly ones the X-ray picture (events within 25 arcsec)."""
    out = []
    with open(C.HERE / "chandra_obs.csv", newline="") as f:
        for r in csv.DictReader(f):
            folder = f"{CXC}cdaftp/byobsid/{r['obsid'][-1]}/{r['obsid']}/primary/"
            if r["grating"] == "1":
                out.append((C.CHANDRA / f"grating_{r['obsid']}.fits", lambda dest, folder=folder: chandra_spectra(folder, dest), dict(url=folder)))
            if r["image"] == "1":
                out.append((C.CHANDRA / f"events_{r['obsid']}.fits", lambda dest, folder=folder: chandra_events(folder, dest), dict(url=folder)))
    return out


def chandra_events(folder: str, dest: Path) -> dict:
    name = re.search(r'href="(acisf\d+N\d+_evt2\.fits\.gz)"', R.get(folder).decode("latin-1")).group(1)
    raw = gzip.decompress(R.get(folder + name, timeout=600))
    with fits.open(io.BytesIO(raw)) as h:
        q = h["EVENTS"].header
        k = next(i for i in range(1, 60) if q.get(f"TTYPE{i}") == "x")
        x0 = q[f"TCRPX{k}"] + (C.RA0 - q[f"TCRVL{k}"]) * np.cos(np.radians(C.DEC0)) / q[f"TCDLT{k}"]
        y0 = q[f"TCRPX{k + 1}"] + (C.DEC0 - q[f"TCRVL{k + 1}"]) / q[f"TCDLT{k + 1}"]
        d = h["EVENTS"].data
        m = np.hypot(d["x"] - x0, d["y"] - y0) * abs(q[f"TCDLT{k}"]) * 3600 < 25
        kinds = (("time", "D"), ("x", "E"), ("y", "E"), ("energy", "E"), ("grade", "I"), ("ccd_id", "I"))
        t = fits.BinTableHDU.from_columns([fits.Column(name=c, format=f, array=d[c][m]) for c, f in kinds], name="EVENTS")
        for c in ("OBS_ID", "DATE-OBS", "TSTART", "TSTOP", "LIVETIME", "EXPOSURE", "GRATING", "ASCDSVER", "CALDBVER", "ROLL_NOM"):
            if c in q:
                t.header[c] = q[c]
        t.header["SNX"], t.header["SNY"] = x0, y0                  # where the supernova is, in these coordinates
        fits.HDUList([fits.PrimaryHDU(), t]).writeto(dest, overwrite=True)
    return dict(file=name)


def chandra_spectra(folder: str, dest: Path) -> dict:
    """First-order spectra of both gratings, on both sides, with their effective areas, in one table."""
    name = re.search(r'href="(acisf\d+N\d+)_pha2\.fits\.gz"', R.get(folder).decode("latin-1")).group(1)
    out = [fits.PrimaryHDU()]
    with fits.open(io.BytesIO(gzip.decompress(R.get(f"{folder}{name}_pha2.fits.gz", timeout=300)))) as h:
        q, d = h["SPECTRUM"].header, h["SPECTRUM"].data
        for part, letter in ((1, "H"), (2, "M")):
            for order, side in ((-1, "m1"), (1, "p1")):
                i = int(np.where((d["TG_PART"] == part) & (d["TG_M"] == order))[0][0])
                with fits.open(io.BytesIO(gzip.decompress(R.get(f"{folder}responses/{name}_{letter}{side}_arf2.fits.gz")))) as a:
                    area = np.array(a["SPECRESP"].data["SPECRESP"], float)
                    if not np.allclose(a["SPECRESP"].data["BIN_LO"], d["BIN_LO"][i], atol=1e-3):
                        raise OSError("sensitivity curve and spectrum have different wavelength bins")
                cols = [("BIN_LO", "E", d["BIN_LO"][i]), ("BIN_HI", "E", d["BIN_HI"][i]), ("COUNTS", "J", d["COUNTS"][i]), ("AREA", "E", area),
                        ("BACK", "J", d["BACKGROUND_UP"][i].astype(int) + d["BACKGROUND_DOWN"][i])]
                t = fits.BinTableHDU.from_columns([fits.Column(name=n, format=f, array=v) for n, f, v in cols], name=letter + side)
                t.header["BACKSCAL"] = q["BACKSCUP"] + q["BACKSCDN"], "background area in units of the source area"
                for c in ("OBS_ID", "DATE-OBS", "DATE-END", "EXPOSURE", "CALDBVER"):
                    t.header[c] = q[c]
                out.append(t)
    fits.HDUList(out).writeto(dest, overwrite=True)
    return dict(file=f"{name}_pha2.fits.gz")


def url_job(url: str, dest: Path, magic: bytes | None = None):
    def do(dest: Path) -> dict:
        raw = R.get(url)
        if magic and not raw.startswith(magic):
            raise OSError(f"{url}: not the expected kind of file ({raw[:60]!r})")
        dest.write_bytes(raw)
        return {}
    return dest, do, dict(url=url)


def jobs(only: str | None):
    svo = "https://svo2.cab.inta-csic.es/theory/fps/getdata.php?"
    curves = [("WFPC2-PC", f) for f in ("F439W", "F675W", "F502N", "F656N", "F658N")]
    curves += [("ACS_HRC", f) for f in ("F435W", "F625W", "F502N", "F658N")]
    curves += [(u, f) for u in ("WFC3_UVIS1", "WFC3_UVIS2") for f in ("F438W", "F625W", "F502N", "F657N")]
    psfs = ["WFPC2/STDPSF_WFPC2_F555W", "WFPC2/STDPSF_WFPC2_F675W", "WFPC2/STDPSF_WFPC2_F658N", "ACSHRC/STDPSF_ACSHRC_F435W",
            "ACSHRC/STDPSF_ACSHRC_F475W", "ACSHRC/STDPSF_ACSHRC_F625W", "WFC3UV/STDPSF_WFC3UV_F438W", "WFC3UV/STDPSF_WFC3UV_F467M",
            "WFC3UV/STDPSF_WFC3UV_F621M"]
    groups = {
        "filters": [url_job(svo + urllib.parse.urlencode(dict(format="ascii", id=f"HST/{c}.{f}")), C.FILTERS / f"{c}.{f}.dat") for c, f in curves],
        "psf": [url_job(f"https://www.stsci.edu/~jayander/HST1PASS/LIB/PSFs/STDPSFs/{u}.fits", C.DATA / "psf" / f"{u.rsplit('/', 1)[-1]}.fits", b"SIMPLE")
                for u in psfs],
        "gaia": [gaia_job("gaiadr4.gaia_source", "dr4.csv", 0.05)],
        "iue": iue_jobs(),
        "webb": webb_jobs(),
        "eso": eso_jobs(),
        "foc": foc_jobs(),
        "chandra": chandra_jobs(),
        "hubble": [hubble_job(e) for e in sorted(C.exposures(), key=lambda e: ("RBOH".index(e.band), e.mjd))],
    }
    if only:
        return groups[only]
    return [j for g in GROUPS for j in groups.get(g, [])]


def run(only: str | None = None, workers: int = 4) -> int:
    man = R.Manifest(C.MANIFEST)
    every = jobs(only)
    todo = [j for j in every if not j[0].exists()]
    done = [0, 0]
    t0 = time.time()

    def one(job) -> str | None:
        dest, do, source = job
        dest.parent.mkdir(parents=True, exist_ok=True)
        for i in range(4):
            try:
                man.add(dest, C.DATA, **(source | do(dest)))
                break
            except Exception as e:                  # noqa: BLE001  (report and go on with the next file)
                if i == 3 or "404" in str(e):
                    return f"{dest.name}: {e}"
                time.sleep(5 * 2**i)
        done[0] += 1
        done[1] += dest.stat().st_size
        print(f"[{done[0]:3d}/{len(todo)}] {dest.relative_to(C.DATA)}  {dest.stat().st_size / 1e6:.2f} MB   "
              f"(total {done[1] / 1e9:.3f} GB, {done[1] / 1e6 / (time.time() - t0):.2f} MB/s)", flush=True)
        return None

    with ThreadPoolExecutor(workers) as ex:
        bad = [m for m in ex.map(one, todo) if m]
    man.prune(C.DATA)
    known = man.read()
    for dest, _, source in every:                   # a file whose record was lost (interrupted run): redo it
        if dest.exists() and str(dest.relative_to(C.DATA)) not in known:
            man.add(dest, C.DATA, **source)
    for m in bad:
        print("FAILED", m, file=sys.stderr)
    if not bad:
        print(f"all {len(every)} files present")
    return 1 if bad else 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", choices=GROUPS)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    sys.exit(run(a.only, a.workers))
