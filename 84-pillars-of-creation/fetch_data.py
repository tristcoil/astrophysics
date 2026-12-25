"""Download and cache everything the project needs: about 5.2 GB, all public, no account.

1. **Exposures** (Space Telescope Science Institute, public S3 bucket): 229 calibrated exposures of the
   Pillars from 1995 (Hubble WFPC2), 2014 and 2021 (Hubble WFC3) and 2022 (Webb NIRCam and MIRI).
   Only the parts we use are fetched (image, quality flags, distortion tables), by HTTP byte range:
   the same files are 22.5 GB in full. The list is in exposures.csv.
2. **Gaia DR4 and DR3** (ESA archive): every star within 4.5 arcmin.
3. **The answer key**: rows of the combined images made by MAST and by the Hubble Heritage team.
4. **The released pictures** (ESA/Hubble, ESA/Webb), **filter curves** (SVO) and **measured point-spread
   functions** (J. Anderson's STDPSF library, STScI).
5. One raw 1995 frame and a strip of one Webb ramp, to show what the calibrated files start from.

Everything lands in data/ with data/manifest.json recording source, date and SHA-256 of each file.
Files already present are skipped, so an interrupted download simply continues.

    python fetch_data.py                  # everything
    python fetch_data.py --only gaia      # exposures | gaia | official | pictures | filters | psf | raw
"""

from __future__ import annotations

import argparse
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

GROUPS = ("gaia", "filters", "psf", "pictures", "raw", "exposures", "official")
JAYANDER = "https://www.stsci.edu/~jayander/"
WFC3 = "https://www.stsci.edu/files/live/sites/www/files/home/hst/instrumentation/wfc3/data-analysis/photometric-calibration/"
ORDER = ("F656N", "F673N", "F502N", "F547M", "F657N", "F187N", "F470N", "F110W", "F160W",
         "F335M", "F444W", "F770W", "F1130W", "F1500W", "F200W", "F090W")
WCS_TABLES = {"D2IMARR", "WCSDVARR"}
RAMP = ("jwst/public/jw02739/jw02739001002/jw02739001002_02101_00002_nrcb4_uncal.fits", 1380, 1790)      # the jet's surroundings


def exposure_job(e: C.Exposure):
    def keep(name: str, ver: int) -> bool:
        if e.epoch == "2022":                        # bad pixels are NaN in SCI, the exact WCS is in ASDF
            return name in ("PRIMARY", "SCI", "ASDF")
        return name == "PRIMARY" or name in WCS_TABLES or (name in ("SCI", "DQ") and ver in e.chips)
    return e.path, lambda dest: R.fetch_hdus(e.key, dest, keep), dict(url=R.S3 + e.key)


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


def gaia_job(table: str, name: str):
    cols = ("source_id,ref_epoch,ra,dec,ra_error,dec_error,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,"
            "ra_dec_corr,ra_pmra_corr,dec_pmdec_corr,ruwe,phot_g_mean_mag,phot_bp_mean_mag,"
            "phot_rp_mean_mag")
    q = f"SELECT {cols} FROM {table} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{C.RA0},{C.DEC0},0.075))"

    def do(dest: Path) -> dict:
        raw = tap(q)
        if not raw.startswith(b"source_id") or raw.count(b"\n") < 100:
            raise OSError(f"unexpected answer from the Gaia archive: {raw[:200]!r}")
        dest.write_bytes(raw)
        return {}
    return C.GAIA / name, do, dict(url="https://gea.esac.esa.int/tap-server/tap", query=q)


def gspc_job():
    """Absolute fluxes that Gaia's own low-resolution spectra give in standard filters: the photometry's judge.
    From DR3: in this crowded field its table lists 62 stars, that of DR4 only 33."""
    bands = ("g_sdss", "v_jkc", "f606w_acswfc", "r_sdss", "r_jkc", "i_sdss", "f814w_acswfc", "i_jkc")
    cols = ",".join(f"s.{b}_flux,s.{b}_flux_error" for b in bands)
    q = (f"SELECT s.source_id,{cols} FROM gaiadr3.synthetic_photometry_gspc AS s JOIN gaiadr3.gaia_source AS g "
         f"ON s.source_id=g.source_id WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{C.RA0},{C.DEC0},0.04))")

    def do(dest: Path) -> dict:
        raw = tap(q)
        if not raw.startswith(b"source_id") or raw.count(b"\n") < 10:
            raise OSError(f"unexpected answer from the Gaia archive: {raw[:200]!r}")
        dest.write_bytes(raw)
        return {}
    return C.GAIA / "gspc.csv", do, dict(url="https://gea.esac.esa.int/tap-server/tap", query=q)


def url_job(url: str, dest: Path, magic: bytes | None = None):
    def do(dest: Path) -> dict:
        raw = R.get(url)
        if magic and not raw.startswith(magic):
            raise OSError(f"{url}: not the expected kind of file ({raw[:60]!r})")
        dest.write_bytes(raw)
        return {}
    return dest, do, dict(url=url)


def ramp_job():
    """Rows of each of the six samples up one Webb ramp (raw counts), as a small cube."""
    key, y0, y1 = RAMP

    def do(dest: Path) -> dict:
        b = next(b for b in R.hdu_map(key, stop_after=("SCI", 1)) if b["name"] == "SCI")
        h = fits.Header.fromstring(b["header"].decode("latin1"))
        nx, ny, ng = h["NAXIS1"], h["NAXIS2"], h["NAXIS3"]
        cube = [np.frombuffer(R.read_range(key, b["data"] + 2 * nx * (g * ny + y0), b["data"] + 2 * nx * (g * ny + y1)),
                              ">i2").reshape(y1 - y0, nx).astype(np.int32) + int(h.get("BZERO", 0)) for g in range(ng)]
        p = fits.PrimaryHDU(np.array(cube, dtype=np.int32))
        p.header["ROW0"] = y0
        p.writeto(dest, overwrite=True)
        return dict(hdus=f"SCI rows {y0}-{y1 - 1} of {ng} groups")
    return C.RAW / "ramp" / "nrcb4_uncal_rows.fits", do, dict(url=R.S3 + key)


def whole_job(key: str, dest: Path):
    return dest, lambda d: R.fetch_whole(key, d), dict(url=R.S3 + key)


def rows_job(key: str, dest: Path, hdu: str, row0: int, row1: int):
    return dest, lambda d: R.fetch_rows(key, d, hdu, row0, row1), dict(url=R.mirrors(key)[0])


def jobs(only: str | None):
    svo = {"WFPC2-PC": "HST/WFPC2-PC", "UVIS": "HST/WFC3_UVIS2", "IR": "HST/WFC3_IR", "NIRCam": "JWST/NIRCam", "MIRI": "JWST/MIRI"}
    curves = [("WFPC2-PC", f) for f in ("F656N", "F673N", "F502N", "F547M")]
    curves += [("UVIS", f) for f in ("F656N", "F657N", "F673N", "F502N")] + [("IR", f) for f in ("F110W", "F160W")]
    curves += [("NIRCam", f) for f in ("F090W", "F187N", "F200W", "F335M", "F444W", "F470N")]
    curves += [("MIRI", f) for f in ("F770W", "F1130W", "F1500W")]
    pics = dict(opo9544a="https://cdn.esahubble.org/archives/images/screen/opo9544a.jpg",
                heic1501a="https://cdn.esahubble.org/archives/images/publicationjpg/heic1501a.jpg",
                heic1501b="https://cdn.esahubble.org/archives/images/screen/heic1501b.jpg",
                weic2216b="https://cdn.esawebb.org/archives/images/publicationjpg/weic2216b.jpg")
    psfs = [f"HST1PASS/LIB/PSFs/STDPSFs/{f}" for f in ("WFPC2/STDPSF_WFPC2_F658N.fits", "WFPC2/STDPSF_WFPC2_F555W.fits",
                                                       "WFC3UV/STDPSF_WFC3UV_F621M.fits", "WFC3UV/STDPSF_WFC3UV_F467M.fits")]
    psfs += [f"JWST1PASS/LIB/PSFs/STDPSFs/NIRCam/SWC/{f}/STDPSF_NRC{d}_{f}.fits" for f in ("F182M", "F200W", "F090W")
             for d in ("A1", "A3", "A4", "B1", "B2", "B3", "B4")]
    psfs += [f"JWST1PASS/LIB/PSFs/STDPSFs/NIRCam/LWC/STDPSF_NRC{m}L_{f}.fits" for m in "AB" for f in ("F356W", "F444W", "F480M")]
    ex = sorted(C.exposures(), key=lambda e: (e.epoch == "2022", ORDER.index(e.filter), e.key))
    first = [e for e in ex if e.epoch in ("1995", "2021") or e.filter == "F657N"]
    groups = {
        "gaia": [gaia_job("gaiadr4.gaia_source", "dr4.csv"), gaia_job("gaiadr3.gaia_source", "dr3.csv"), gspc_job()],
        "filters": [url_job(WFC3 + u, C.FILTERS / n, b"FILTER") for u, n in (
                        ("uvis-encircled-energy/_documents/wfc3uvis2_aper_007_syn.csv", "ee_uvis.csv"),
                        ("ir-encircled-energy/_documents/ir_ee_corrections.csv", "ee_ir.csv"))] + [url_job("https://svo2.cab.inta-csic.es/theory/fps/getdata.php?" +
                            urllib.parse.urlencode(dict(format="ascii", id=f"{svo[i]}.{f}")), C.FILTERS / f"{i}.{f}.dat") for i, f in curves],
        "pictures": [url_job(u, C.RELEASED / f"{n}.jpg", b"\xff\xd8") for n, u in pics.items()],
        "raw": [whole_job("hst/public/u2lx/u2lx0501t/u2lx0501t_d0m.fits", C.RAW / "wfpc2" / "u2lx0501t_d0m.fits"), ramp_job()],
        "exposures": [exposure_job(e) for e in first + [e for e in ex if e not in first]],
        "official": [
            rows_job(C.HERITAGE.format(f="f657n"), C.OFFICIAL / "heritage_f657n.fits", "PRIMARY", 3200, 7840),
            rows_job("hst/public/u2lx/hst_5773_05/hst_5773_05_wfpc2_pc_f656n_u2lx05_drz.fits", C.OFFICIAL / "mast_wfpc2_f656n.fits", "SCI", 0, 4675),
            rows_job(C.L3 + "o001/jw02739-o001_t001_nircam_f444w-f470n_i2d.fits", C.OFFICIAL / "mast_f470n.fits", "SCI", 0, 2850),
            rows_job(C.L3 + "o001/jw02739-o001_t001_nircam_clear-f187n_i2d.fits", C.OFFICIAL / "mast_f187n.fits", "SCI", 1700, 3400),
            rows_job(C.L3 + "o002/jw02739-o002_t001_miri_f770w_i2d.fits", C.OFFICIAL / "mast_f770w.fits", "SCI", 0, 1600),
        ],
        "psf": [url_job(JAYANDER + u, C.DATA / "psf" / u.rsplit("/", 1)[-1], b"SIMPLE") for u in psfs],
    }
    if only:
        return groups[only]
    a = groups["exposures"]
    n = len(first)
    return groups["gaia"] + groups["filters"] + groups["psf"] + groups["pictures"] + groups["raw"] + a[:n] + groups["official"] + a[n:]


def run(only: str | None = None, workers: int = 4) -> int:
    man = R.Manifest(C.MANIFEST)
    every = jobs(only)
    todo = [j for j in every if not j[0].exists()]
    done = [0, 0]
    t0 = time.time()

    def one(job) -> str | None:
        dest, do, source = job
        dest.parent.mkdir(parents=True, exist_ok=True)
        try:
            man.add(dest, C.DATA, **(source | do(dest)))
        except Exception as e:                      # noqa: BLE001  (report and go on with the next file)
            return f"{dest.name}: {e}"
        done[0] += 1
        done[1] += dest.stat().st_size
        print(f"[{done[0]:3d}/{len(todo)}] {dest.relative_to(C.DATA)}  {dest.stat().st_size / 1e6:.1f} MB   "
              f"(total {done[1] / 1e9:.2f} GB, {done[1] / 1e6 / (time.time() - t0):.2f} MB/s)", flush=True)
        return None

    with ThreadPoolExecutor(workers) as ex:
        bad = [m for m in ex.map(one, todo) if m]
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
