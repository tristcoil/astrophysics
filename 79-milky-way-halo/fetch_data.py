"""Download every input of project K5 (run once; everything is cached).

    python fetch_data.py            # all sources
    python fetch_data.py --list     # what would be fetched, and what is cached
    python fetch_data.py gaia       # only the Gaia samples (slow: 1-2 hours)

Sources (all public, no account needed):

1. Gaia (ESA archive, synchronous ADQL in HEALPix chunks; fetch_gaia.py):
   * fast      -- DR3 stars with radial velocities moving faster than
                  ~250-300 km/s in the Galactic rest frame (escape speed);
   * fast_dr2  -- the same from DR2, to reproduce Deason et al. (2019),
                  plus three DR2 quality flags for those stars (by source_id);
   * local     -- DR3 stars brighter than M_G = 3.2 in a 1.2-kpc cylinder
                  around the Sun's vertical axis (local dark-matter density).
2. Globular clusters: Baumgardt's catalogue pages (orbits_table.txt; mean
   motions of Vasiliev & Baumgardt 2021).
3. Satellite galaxies: the Local Volume Database (Pace 2024), release v1.1.3.
4. Published rotation curves from the papers' LaTeX sources on arXiv:
   Eilers et al. (2019) Table 1, Ou et al. (2024) Table 1, Jiao et al.
   (2023) Table 3.
5. Red giants for the rotation curve:
   * APOGEE DR17 giants (log g < 2.5) from SDSS SkyServer (SQL), with the
     Gaia EDR3 astrometry attached by the survey;
   * the astroNN DR17 catalogue of spectro-photometric distances (647 MB,
     SDSS science archive);
   * Hogg, Eilers & Rix (2019)'s parallaxes (Zenodo), to reproduce Eilers
     et al. (2019);
   * the StarHorse DR17 distances (289 MB, SDSS science archive), a third
     distance scale for the outer disc.
6. Dust: the SFD (1998) E(B-V) map on a HEALPix grid (NASA LAMBDA), to
   deredden the local sample.

Every file is recorded in data/manifest.json with its URL, time and SHA-256.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import re
import sys
import tarfile
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

from config import MANIFEST_PATH, RAW_DIR, USER_AGENT

BAUMGARDT_URL = "https://people.smp.uq.edu.au/HolgerBaumgardt/globular/orbits_table.txt"
LVDB_URL = "https://github.com/apace7/local_volume_database/releases/download/v1.1.3/comb_all.csv"
EILERS19_ARXIV = "https://arxiv.org/e-print/1810.09466"
OU24_ARXIV = "https://arxiv.org/e-print/2303.12838"
JIAO23_ARXIV = "https://arxiv.org/e-print/2309.00048"
HOGG19_URL = "https://zenodo.org/api/records/1468053/files/data_HoggEilersRix2018.fits/content"
HOGG19_MD5 = "efc8f8f67a992a74395d2e51d242c2bd"
ASTRONN_URL = "https://data.sdss.org/sas/dr17/apogee/vac/apogee-astronn/apogee_astroNN-DR17.fits"
ASTRONN_BYTES = 647_328_960
ASTRONN_ROWS = 733_901
SFD_URL = "https://lambda.gsfc.nasa.gov/data/foregrounds/SFD/lambda_sfd_ebv.fits"
SFD_BYTES = 25_174_080
STARHORSE_URL = ("https://data.sdss.org/sas/dr17/apogee/vac/apogee-starhorse/"
                 "APOGEE_DR17_EDR3_STARHORSE_v2.fits")
STARHORSE_BYTES = 289_100_160
STARHORSE_ROWS = 562_424
#: SDSS SkyServer's SQL service for the DR17 APOGEE tables. (VizieR's copy,
#: III/286, was unreachable on 2026-12-10: CDS answered 404 and the CfA
#: mirror "database not reachable".)
SKYSERVER_SQL = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"
APOGEE_COLUMNS = ("s.apogee_id", "s.telescope", "s.field", "s.ra", "s.dec", "s.glon", "s.glat",
                  "s.extratarg", "s.nvisits", "s.snr", "s.starflag", "s.vhelio_avg", "s.vscatter",
                  "s.verr", "s.gaiaedr3_source_id", "s.gaiaedr3_parallax", "s.gaiaedr3_parallax_error",
                  "s.gaiaedr3_pmra", "s.gaiaedr3_pmra_error", "s.gaiaedr3_pmdec", "s.gaiaedr3_pmdec_error",
                  "s.gaiaedr3_phot_g_mean_mag", "s.gaiaedr3_phot_bp_mean_mag", "s.gaiaedr3_phot_rp_mean_mag",
                  "a.teff", "a.logg", "a.m_h", "a.alpha_m", "a.aspcapflag")
APOGEE_GIANTS_TOTAL = 257_503  # rows with -1 < log g < 2.5 (SkyServer count, 2026-12-10)
APOGEE_LOGG_MAX = 2.5  # giants (Eilers et al. and Ou et al. use log g < 2.2)


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load_manifest() -> dict:
    if MANIFEST_PATH.exists():
        return json.loads(MANIFEST_PATH.read_text())
    return {"files": {}}


def save_manifest(m: dict) -> None:
    tmp = MANIFEST_PATH.with_suffix(".json.part")
    tmp.write_text(json.dumps(m, indent=1, sort_keys=True))
    tmp.replace(MANIFEST_PATH)


def record(path: Path, source: str, **extra) -> None:
    m = load_manifest()
    m["files"][str(path.relative_to(MANIFEST_PATH.parent))] = {
        "source": source, "retrieved_utc": _now(), "bytes": path.stat().st_size,
        "sha256": _sha256(path), **extra}
    save_manifest(m)


def get(url: str, *, attempts: int = 4, timeout: float = 120.0) -> bytes:
    last = None
    for i in range(attempts):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(5 * (i + 1))
    raise RuntimeError(f"{url}: {last}")


def write_atomic(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_bytes(data)
    tmp.replace(path)


def fetch_plain(url: str, path: Path, what: str, *, refresh=False, check=None) -> None:
    if path.exists() and not refresh:
        print(f"  cached   {path.relative_to(RAW_DIR.parent)}")
        return
    data = get(url)
    if data[:200].lstrip().lower().startswith((b"<!doctype", b"<html")):
        raise RuntimeError(f"{url} returned an HTML page")
    if check:
        check(data)
    write_atomic(path, data)
    record(path, url, what=what)
    print(f"  fetched  {path.relative_to(RAW_DIR.parent)} ({len(data):,} bytes)")


def _check_baumgardt(data: bytes) -> None:
    rows = [ln for ln in data.decode().splitlines() if ln.strip() and not ln.startswith("#")]
    if len(rows) < 150 or any(len(r.split()) != 31 for r in rows):
        raise RuntimeError("orbits_table.txt: unexpected layout (expected 31 columns, >150 clusters)")


def _check_lvdb(data: bytes) -> None:
    head = data[:2000].decode("utf-8", "replace")
    for col in ("key", "host", "distance_modulus", "vlos_systemic", "pmra", "pmdec", "table"):
        if col not in head.split("\n")[0].split(","):
            raise RuntimeError(f"LVDB comb_all.csv: column {col!r} missing")


def fetch_eilers19(*, refresh=False) -> None:
    """Eilers et al. (2019) Table 1 from the arXiv LaTeX source (the table is
    not on VizieR). The first rows (inside 5 kpc) are commented out in the
    source and were not published; they are skipped."""
    path = RAW_DIR / "published" / "eilers19_vc.txt"
    if path.exists() and not refresh:
        print(f"  cached   {path.relative_to(RAW_DIR.parent)}")
        return
    payload = get(EILERS19_ARXIV)
    with tarfile.open(fileobj=io.BytesIO(payload), mode="r:*") as tar:
        tex = tar.extractfile("main.tex").read().decode("utf-8")
    block = tex[tex.index("label{tab:measurements}"):]
    block = block[block.index(r"\startdata") + len(r"\startdata"):block.index(r"\enddata")]
    rows = []
    for line in block.splitlines():
        line = line.strip()
        if not line or line.startswith("%"):
            continue
        nums = [float(x) for x in re.findall(r"[-+]?\d+\.?\d*", line)]
        if len(nums) != 4:
            raise RuntimeError(f"unexpected Eilers et al. row: {line!r}")
        rows.append(nums)
    header = ("# Eilers, Hogg, Rix & Ness 2019, ApJ 871, 120, Table 1 (arXiv:1810.09466)\n"
              "# circular velocity from red giants; R0 = 8.122 kpc\n"
              "# R_kpc  vc_kms  err_minus_kms  err_plus_kms\n")
    write_atomic(path, (header + "".join(f"{r[0]:.2f} {r[1]:.2f} {r[2]:.2f} {r[3]:.2f}\n" for r in rows)).encode())
    record(path, EILERS19_ARXIV, what="Eilers et al. 2019 Table 1 from the LaTeX source",
           source_sha256=hashlib.sha256(payload).hexdigest(), rows=len(rows))
    print(f"  fetched  {path.relative_to(RAW_DIR.parent)} ({len(rows)} rows)")


def _arxiv_member(url: str, name: str) -> tuple[str, bytes]:
    payload = get(url)
    with tarfile.open(fileobj=io.BytesIO(payload), mode="r:*") as tar:
        return tar.extractfile(name).read().decode("utf-8"), payload


def _tex_rows(tex: str, ncol: int, what: str) -> list[list[float]]:
    """Numeric rows (``a & b & ... \\``) of a LaTeX tabular."""
    rows = []
    for line in tex.splitlines():
        line = line.split("%")[0].strip()
        if "&" not in line or not re.match(r"^[-+]?\d", line):
            continue
        cells = [c.strip().rstrip("\\").strip() for c in line.split("&")]
        try:
            nums = [float(c) for c in cells]
        except ValueError:
            continue
        if len(nums) != ncol:
            raise RuntimeError(f"unexpected {what} row: {line!r}")
        rows.append(nums)
    return rows


def fetch_ou24(*, refresh=False) -> None:
    """Ou et al. (2024) Table 1 (tab01.tex in the arXiv source; the published
    table is identical). Its error columns are sigma+ then sigma-; they are
    written here as minus, plus like the other curves."""
    path = RAW_DIR / "published" / "ou24_vc.txt"
    if path.exists() and not refresh:
        print(f"  cached   {path.relative_to(RAW_DIR.parent)}")
        return
    tex, payload = _arxiv_member(OU24_ARXIV, "tab01.tex")
    rows = _tex_rows(tex, 5, "Ou et al.")
    if len(rows) != 37 or sum(int(r[4]) for r in rows) != 33335:
        raise RuntimeError(f"Ou et al. Table 1: {len(rows)} rows (expected 37 summing to 33,335 stars)")
    header = ("# Ou, Eilers, Necib & Frebel 2024, MNRAS 528, 693, Table 1 (arXiv:2303.12838)\n"
              "# circular velocity from APOGEE DR17 red giants; R0 = 8.178 kpc, v_sun = (5.1, 247.3, 7.8)\n"
              "# errors: bootstrap only (systematics are 2-4 % to 22 kpc, >15 % beyond; their Fig. 5)\n"
              "# R_kpc  vc_kms  err_minus_kms  err_plus_kms  N_star\n")
    body = "".join(f"{r[0]:.2f} {r[1]:.2f} {r[3]:.2f} {r[2]:.2f} {int(r[4])}\n" for r in rows)
    write_atomic(path, (header + body).encode())
    record(path, OU24_ARXIV, what="Ou et al. 2024 Table 1 from the LaTeX source (tab01.tex)",
           source_sha256=hashlib.sha256(payload).hexdigest(), rows=len(rows))
    print(f"  fetched  {path.relative_to(RAW_DIR.parent)} ({len(rows)} rows)")


def fetch_jiao23(*, refresh=False) -> None:
    """Jiao et al. (2023) Table 3 (rc_mw_z3.tex): their re-derivation of the
    Gaia DR3 curve of Wang et al. (2023), errors = statistical + systematic."""
    path = RAW_DIR / "published" / "jiao23_vc.txt"
    if path.exists() and not refresh:
        print(f"  cached   {path.relative_to(RAW_DIR.parent)}")
        return
    tex, payload = _arxiv_member(JIAO23_ARXIV, "rc_mw_z3.tex")
    rows = _tex_rows(tex, 3, "Jiao et al.")
    if len(rows) != 18:
        raise RuntimeError(f"Jiao et al. Table 3: {len(rows)} rows (expected 18)")
    header = ("# Jiao, Hammer, Wang, Wang, Amram, Chemin & Yang 2023, A&A 678, A208, Table 3 (arXiv:2309.00048)\n"
              "# circular velocity from Gaia DR3 (re-derived from Wang et al. 2023); R0 = 8.34 kpc\n"
              "# errors include systematics\n"
              "# R_kpc  vc_kms  err_kms\n")
    write_atomic(path, (header + "".join(f"{r[0]:.2f} {r[1]:.2f} {r[2]:.2f}\n" for r in rows)).encode())
    record(path, JIAO23_ARXIV, what="Jiao et al. 2023 Table 3 from the LaTeX source (rc_mw_z3.tex)",
           source_sha256=hashlib.sha256(payload).hexdigest(), rows=len(rows))
    print(f"  fetched  {path.relative_to(RAW_DIR.parent)} ({len(rows)} rows)")


def fetch_published(*, refresh=False) -> None:
    fetch_eilers19(refresh=refresh)
    fetch_ou24(refresh=refresh)
    fetch_jiao23(refresh=refresh)


def fetch_hogg19(*, refresh=False) -> None:
    """Hogg, Eilers & Rix (2019) spectrophotometric parallaxes of 44,784
    APOGEE DR14 giants (Zenodo record 1468053): the distances behind Eilers
    et al. (2019)'s curve."""
    path = RAW_DIR / "published" / "data_HoggEilersRix2018.fits"
    if path.exists() and not refresh:
        print(f"  cached   {path.relative_to(RAW_DIR.parent)}")
        return
    data = get(HOGG19_URL)
    if hashlib.md5(data).hexdigest() != HOGG19_MD5:
        raise RuntimeError("Hogg et al. catalogue: MD5 differs from Zenodo's")
    write_atomic(path, data)
    record(path, HOGG19_URL, what="Hogg, Eilers & Rix 2019 spectrophotometric parallaxes (Zenodo 1468053)",
           md5=HOGG19_MD5)
    print(f"  fetched  {path.relative_to(RAW_DIR.parent)} ({len(data):,} bytes)")


def _apogee_strip(lo: int, hi: int) -> bytes:
    from urllib.parse import urlencode

    sql = (f"SELECT {', '.join(APOGEE_COLUMNS)} FROM apogeeStar s "
           "JOIN aspcapStar a ON a.apstar_id = s.apstar_id "
           f"WHERE a.logg > -1 AND a.logg < {APOGEE_LOGG_MAX} AND s.ra >= {lo} AND s.ra < {hi}")
    url = f"{SKYSERVER_SQL}?{urlencode({'cmd': sql, 'format': 'csv'})}"
    names = [c.split(".")[1] for c in APOGEE_COLUMNS]
    problem = ""
    for attempt in range(10):
        if attempt:
            time.sleep(min(15 * attempt, 120))
        try:
            data = get(url, timeout=600)
        except RuntimeError as exc:
            problem = str(exc)
            continue
        lines = data.decode("utf-8", "replace").splitlines()
        if len(lines) < 3 or lines[0] != "#Table1" or lines[1].split(",") != names:
            problem = "unexpected reply"
        elif any(len(ln.split(",")) != len(names) for ln in lines[2:]):
            problem = "ragged rows"
        else:
            return data
    raise RuntimeError(f"SkyServer APOGEE RA {lo}-{hi}: {problem} (10 attempts)")


def fetch_apogee(*, refresh=False) -> None:
    """APOGEE DR17 giants (log g < 2.5) from SDSS SkyServer (apogeeStar
    joined to aspcapStar), in 24 strips of right ascension: ASPCAP
    parameters, radial velocities and the Gaia EDR3 astrometry the survey
    attached to every star."""
    folder = RAW_DIR / "apogee" / "allstar"
    total = 0
    for lo in range(0, 360, 15):
        path = folder / f"ra{lo:03d}-{lo + 15:03d}.csv"
        if path.exists() and not refresh:
            total += path.read_text().count("\n") - 2
            continue
        data = _apogee_strip(lo, lo + 15)
        write_atomic(path, data)
        rows = data.count(b"\n") - 2
        total += rows
        record(path, f"{SKYSERVER_SQL} (DR17 apogeeStar x aspcapStar, RA {lo}-{lo + 15}, "
               f"logg<{APOGEE_LOGG_MAX})", what="APOGEE DR17 giants", rows=rows)
        print(f"  fetched  {path.relative_to(RAW_DIR.parent)} ({rows:,} rows)")
    if total != APOGEE_GIANTS_TOTAL:
        raise RuntimeError(f"APOGEE giants: {total:,} rows, SkyServer counts {APOGEE_GIANTS_TOTAL:,}")
    print(f"  ready    {folder.relative_to(RAW_DIR.parent)} ({total:,} giants in 24 strips)")


def _ranged(url: str, start: int, stop: int, path: Path, attempts: int = 12) -> None:
    """Download bytes [start, stop) into path, resuming after failures."""
    for i in range(attempts):
        have = path.stat().st_size if path.exists() else 0
        if have >= stop - start:
            return
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT,
                                                       "Range": f"bytes={start + have}-{stop - 1}"})
            with urllib.request.urlopen(req, timeout=120) as r, open(path, "ab") as f:
                if r.status != 206:
                    raise RuntimeError(f"HTTP {r.status} to a range request")
                for block in iter(lambda: r.read(1 << 20), b""):
                    f.write(block)
        except Exception:  # noqa: BLE001
            time.sleep(5 * (i + 1))
    if not path.exists() or path.stat().st_size != stop - start:
        raise RuntimeError(f"{url}: bytes {start}-{stop} incomplete")


def fetch_astronn(*, refresh=False, parts: int = 8) -> None:
    """The astroNN DR17 value-added catalogue (647 MB; Leung & Bovy 2019
    method): neural-network spectro-photometric distances for every APOGEE
    DR17 spectrum, row-matched to allStar. Fetched in parallel byte ranges."""
    from concurrent.futures import ThreadPoolExecutor

    path = RAW_DIR / "apogee" / "apogee_astroNN-DR17.fits"
    if path.exists() and not refresh:
        print(f"  cached   {path.relative_to(RAW_DIR.parent)}")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    edges = [round(ASTRONN_BYTES * i / parts) for i in range(parts + 1)]
    pieces = [path.with_suffix(f".part{i}") for i in range(parts)]
    if refresh:
        for pc in pieces:
            pc.unlink(missing_ok=True)
    with ThreadPoolExecutor(parts) as ex:
        list(ex.map(lambda i: _ranged(ASTRONN_URL, edges[i], edges[i + 1], pieces[i]), range(parts)))
    tmp = path.with_suffix(".fits.part")
    with open(tmp, "wb") as out:
        for pc in pieces:
            out.write(pc.read_bytes())
    head = tmp.read_bytes()[:2880 * 4].decode("ascii", "replace")
    if tmp.stat().st_size != ASTRONN_BYTES or f"NAXIS2  = {ASTRONN_ROWS:>20d}" not in head:
        raise RuntimeError("astroNN catalogue: size or row count differs from the release")
    tmp.replace(path)
    for pc in pieces:
        pc.unlink()
    record(path, ASTRONN_URL, what="astroNN DR17 VAC (Leung & Bovy 2019; Mackereth et al. 2019)")
    print(f"  fetched  {path.relative_to(RAW_DIR.parent)} ({ASTRONN_BYTES:,} bytes)")


def _fetch_big_fits(url: str, path: Path, nbytes: int, nrows: int, what: str, *, refresh=False,
                    parts: int = 8) -> None:
    from concurrent.futures import ThreadPoolExecutor

    if path.exists() and not refresh:
        print(f"  cached   {path.relative_to(RAW_DIR.parent)}")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    edges = [round(nbytes * i / parts) for i in range(parts + 1)]
    pieces = [path.with_suffix(f".part{i}") for i in range(parts)]
    if refresh:
        for pc in pieces:
            pc.unlink(missing_ok=True)
    with ThreadPoolExecutor(parts) as ex:
        list(ex.map(lambda i: _ranged(url, edges[i], edges[i + 1], pieces[i]), range(parts)))
    tmp = path.with_suffix(".fits.part")
    with open(tmp, "wb") as out:
        for pc in pieces:
            out.write(pc.read_bytes())
    head = tmp.read_bytes()[:2880 * 4].decode("ascii", "replace")
    if tmp.stat().st_size != nbytes or f"NAXIS2  = {nrows:>20d}" not in head:
        raise RuntimeError(f"{path.name}: size or row count differs from the release")
    tmp.replace(path)
    for pc in pieces:
        pc.unlink()
    record(path, url, what=what)
    print(f"  fetched  {path.relative_to(RAW_DIR.parent)} ({nbytes:,} bytes)")


def fetch_starhorse(*, refresh=False) -> None:
    """StarHorse distances for APOGEE DR17 (Queiroz et al. 2023; 289 MB):
    Bayesian isochrone fits to APOGEE parameters, photometry and the Gaia
    EDR3 parallax. A third, independent distance scale for the outer disc."""
    _fetch_big_fits(STARHORSE_URL, RAW_DIR / "apogee" / "APOGEE_DR17_EDR3_STARHORSE_v2.fits",
                    STARHORSE_BYTES, STARHORSE_ROWS, "StarHorse DR17 VAC (Queiroz et al. 2023)",
                    refresh=refresh)


def fetch_rotation(*, refresh=False) -> None:
    fetch_hogg19(refresh=refresh)
    fetch_apogee(refresh=refresh)
    fetch_astronn(refresh=refresh)
    fetch_starhorse(refresh=refresh)


def _check_sfd(data: bytes) -> None:
    if len(data) != SFD_BYTES or not data.startswith(b"SIMPLE  ="):
        raise RuntimeError("SFD map: unexpected size or not a FITS file")


def fetch_dust(*, refresh=False) -> None:
    """Schlegel, Finkbeiner & Davis (1998) E(B-V) on a HEALPix grid (NASA
    LAMBDA): dereddening of the local disc sample at |b| > 20 deg."""
    fetch_plain(SFD_URL, RAW_DIR / "dust" / "lambda_sfd_ebv.fits",
                "SFD 1998 E(B-V), HEALPix (LAMBDA)", refresh=refresh, check=_check_sfd)


def fetch_tracers(*, refresh=False) -> None:
    fetch_plain(BAUMGARDT_URL, RAW_DIR / "baumgardt" / "orbits_table.txt",
                "Galactic globular clusters: positions, distances, mean motions (Baumgardt's catalogue)",
                refresh=refresh, check=_check_baumgardt)
    fetch_plain(LVDB_URL, RAW_DIR / "lvdb" / "comb_all.csv",
                "Local Volume Database v1.1.3 (Pace 2024), all systems", refresh=refresh, check=_check_lvdb)


def fetch_gaia(*, refresh=False, workers=4) -> None:
    import fetch_gaia as FG

    for key in ("fast", "local", "fast_dr2"):
        FG.fetch_sample(key, workers=workers, refresh=refresh)
    FG.fetch_dr2_flags(refresh=refresh)


STEPS = {"tracers": fetch_tracers, "published": fetch_published, "rotation": fetch_rotation,
         "gaia": fetch_gaia, "astronn": fetch_astronn, "apogee": fetch_apogee, "hogg": fetch_hogg19,
         "starhorse": fetch_starhorse, "dust": fetch_dust}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("steps", nargs="*", default=["tracers", "published", "rotation", "dust", "gaia"])
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args(argv)
    if a.list:
        for k, v in sorted(load_manifest()["files"].items()):
            print(f"{k:50s} {v['bytes']:>12,d}  {v['retrieved_utc']}")
        return 0
    for step in a.steps:
        print(f"[{step}]")
        STEPS[step](refresh=a.refresh)
    return 0


if __name__ == "__main__":
    sys.exit(main())
