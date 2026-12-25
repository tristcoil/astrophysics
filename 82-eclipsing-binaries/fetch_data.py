"""Download and cache every input of the project, recording provenance.

    python fetch_data.py                 # everything not yet cached (~2.8 GB)
    python fetch_data.py --group tess    # one group: tess, harps, models, literature, vizier,
                                         # debcat, gaia, sphere

Each file lands in ``data/raw/<path>`` and gets an entry in
``data/manifest.json``: URL, size, SHA-256 and the UTC retrieval time. Files
already present are not downloaded again, so once the cache is warm the whole
project runs offline. Downloads resume after an interruption (HTTP ranges).

Two archives were unreliable when this was built (2026-12-24), so two sources
have fallbacks, and the manifest says which one answered:

* VizieR tables: Strasbourg first, then its mirrors in South Africa and the USA;
* DEBCat: Keele University first, then the copy that project M2 downloaded in
  October 2026, then the Internet Archive.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import io
import json
import sys
import tarfile
import time
import urllib.parse
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import requests

import config as cfg

# --- manifest -----------------------------------------------------------------------


def load_manifest() -> dict:
    if cfg.MANIFEST_PATH.exists():
        return json.loads(cfg.MANIFEST_PATH.read_text())
    return {"files": {}}


def save_manifest(m: dict) -> None:
    tmp = cfg.MANIFEST_PATH.with_suffix(".tmp")
    tmp.write_text(json.dumps(m, indent=1, sort_keys=True))
    tmp.replace(cfg.MANIFEST_PATH)


def file_hash(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def now_utc() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def record(manifest: dict, key: str, url: str, note: str, **extra) -> None:
    dest = cfg.RAW_DIR / key
    # re-read first: another group may be downloading in a second process
    manifest["files"] = {**manifest["files"], **load_manifest()["files"]}
    manifest["files"][key] = dict(url=url, bytes=dest.stat().st_size, sha256=file_hash(dest),
                                  retrieved=now_utc(), note=note, **extra)
    save_manifest(manifest)


def cached(manifest: dict, key: str) -> bool:
    return (cfg.RAW_DIR / key).exists() and key in manifest["files"]


# --- downloading --------------------------------------------------------------------

SESSION = requests.Session()
SESSION.headers["User-Agent"] = cfg.USER_AGENT
# Range requests and checksums need the plain bytes, never an on-the-fly gzip.
SESSION.headers["Accept-Encoding"] = "identity"


def download(url: str, dest: Path, *, tries: int = 6, timeout: float = 180.0) -> None:
    """Stream ``url`` to ``dest``, resuming a partial ``.part`` file if present."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, tries + 1):
        have = part.stat().st_size if part.exists() else 0
        headers = {"Range": f"bytes={have}-"} if have else {}
        try:
            with SESSION.get(url, headers=headers, stream=True, timeout=timeout) as r:
                if r.status_code == 416 and have:       # already complete
                    part.replace(dest)
                    return
                if have and r.status_code == 200:       # server ignored the range
                    have = 0
                    part.unlink(missing_ok=True)
                r.raise_for_status()
                total = r.headers.get("Content-Length")
                total = int(total) + have if total else None
                t0, done = time.time(), have
                with open(part, "ab" if have else "wb") as f:
                    for chunk in r.raw.stream(1 << 20, decode_content=False):
                        f.write(chunk)
                        done += len(chunk)
                        if total and time.time() - t0 > 30:
                            print(f"    {done / 1e6:8.1f} / {total / 1e6:.1f} MB", flush=True)
                            t0 = time.time()
            if total is not None and part.stat().st_size != total:
                raise IOError(f"incomplete: {part.stat().st_size} of {total} bytes")
            part.replace(dest)
            return
        except (requests.RequestException, IOError) as e:
            wait = min(8 * attempt, 60)
            print(f"    attempt {attempt} failed ({type(e).__name__}); retry in {wait} s", flush=True)
            time.sleep(wait)
    raise RuntimeError(f"could not download {url}")


def looks_like_html(path: Path) -> bool:
    """Bot walls and error pages answer with an HTML page, sometimes with HTTP 200."""
    head = path.read_bytes()[:300].lower()
    return b"<!doctype html" in head or b"<html" in head


def fetch_file(entry: dict, manifest: dict) -> None:
    key = entry["path"]
    if cached(manifest, key):
        return
    dest = cfg.RAW_DIR / key
    print(f"  {key}", flush=True)
    if not dest.exists():
        download(entry["url"], dest)
    if looks_like_html(dest):
        dest.unlink()
        raise RuntimeError(f"{entry['url']} returned an HTML page instead of data")
    record(manifest, key, entry["url"], entry["note"])
    if key.startswith("arxiv/"):
        extract_arxiv(dest)
        time.sleep(3)                                   # arXiv asks for 3 s between requests


def extract_arxiv(tar_path: Path) -> Path:
    """Unpack an arXiv e-print (tar.gz, or a single gzipped TeX file)."""
    out = cfg.EXTRACT_DIR / "arxiv" / tar_path.name.replace(".tar.gz", "")
    stamp = out / ".extracted"
    if stamp.exists():
        return out
    out.mkdir(parents=True, exist_ok=True)
    root = out.resolve()
    try:
        with tarfile.open(tar_path, "r:gz") as tf:
            for m in tf.getmembers():
                target = (out / m.name).resolve()
                if root not in target.parents and target != root:
                    raise RuntimeError(f"unsafe member {m.name!r} in {tar_path}")
                if m.isfile() or m.isdir():
                    tf.extract(m, out, filter="data")
    except tarfile.ReadError:
        import gzip
        (out / "main.tex").write_bytes(gzip.decompress(tar_path.read_bytes()))
    stamp.write_text(now_utc())
    return out


# --- VizieR -----------------------------------------------------------------------------

def fetch_vizier(t: dict, manifest: dict) -> None:
    key = t["path"]
    if cached(manifest, key):
        return
    dest = cfg.RAW_DIR / key
    dest.parent.mkdir(parents=True, exist_ok=True)
    q = [("-source", t["source"]), ("-out.max", "unlimited"), ("-out.all", "")]
    q += [(k, v) for k, v in t["where"].items()]
    query = urllib.parse.urlencode(q)
    errors = []
    for host in cfg.VIZIER_HOSTS:
        url = f"{host}/viz-bin/asu-tsv?{query}"
        try:
            r = SESSION.get(url, timeout=240)
            r.raise_for_status()
            text = r.content.decode("utf-8", "replace")
            if "#Table" not in text or "Error=" in text or "\n--" not in text:
                raise RuntimeError("no table in the reply")
        except (requests.RequestException, RuntimeError) as e:
            errors.append(f"{host}: {type(e).__name__}")
            continue
        # The reply opens with the query time and the full request: keep the file identical
        # between downloads by dropping those lines (the manifest records both).
        lines = [ln for ln in text.splitlines()
                 if not ln.startswith(("#INFO\trequest", "#    Date:", "#   VizieR Astro"))]
        dest.write_text("\n".join(lines) + "\n")
        n = sum(1 for ln in lines if ln and not ln.startswith("#")) - 3
        print(f"  {key}  ({n} rows from {host.split('//')[1]})", flush=True)
        record(manifest, key, url, t["note"], rows=n)
        return
    raise RuntimeError(f"{t['source']}: no VizieR host answered ({'; '.join(errors)})")


# --- DEBCat ------------------------------------------------------------------------------

def fetch_debcat(manifest: dict) -> None:
    key = "debcat/debs.dat"
    if cached(manifest, key):
        return
    dest = cfg.RAW_DIR / key
    dest.parent.mkdir(parents=True, exist_ok=True)
    note = "DEBCat (Southworth 2015): well-studied detached eclipsing binaries"
    try:
        download(cfg.DEBCAT_URL, dest, tries=1, timeout=30)
        if looks_like_html(dest):
            dest.unlink()
            raise RuntimeError("HTML instead of data")
        record(manifest, key, cfg.DEBCAT_URL, note + ", from Keele")
        print(f"  {key}  (from Keele)", flush=True)
        return
    except RuntimeError as e:
        print(f"  DEBCat: Keele did not answer ({e}); using a stored copy", flush=True)
    for kind, where, what in cfg.DEBCAT_FALLBACKS:
        try:
            if kind == "sibling":
                if not Path(where).exists():
                    continue
                dest.write_bytes(Path(where).read_bytes())
            else:
                download(where, dest, tries=3)
                if looks_like_html(dest):
                    dest.unlink()
                    continue
        except RuntimeError:
            continue
        url = cfg.DEBCAT_URL if kind == "sibling" else where
        record(manifest, key, url, f"{note}; {what}")
        print(f"  {key}  ({what})", flush=True)
        return
    raise RuntimeError("DEBCat: no source answered")


def fetch_solar(manifest: dict) -> None:
    a = cfg.SOLAR_ATLAS
    if cached(manifest, a["path"]):
        return
    dest = cfg.RAW_DIR / a["path"]
    dest.parent.mkdir(parents=True, exist_ok=True)
    extra = {}
    if Path(a["sibling"]).exists():
        dest.write_bytes(Path(a["sibling"]).read_bytes())
        extra["copied_from"] = "project N3 (58-gravitational-redshift), which fetched the same URL"
    else:
        download(a["url"], dest)
    print(f"  {a['path']}", flush=True)
    record(manifest, a["path"], a["url"], a["note"], **extra)


# --- Gaia ---------------------------------------------------------------------------------

def tap(adql: str, *, tries: int = 5, timeout: float = 200.0) -> str:
    """One synchronous query to ESA's Gaia archive; returns CSV text."""
    data = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}
    for attempt in range(1, tries + 1):
        try:
            r = SESSION.post(cfg.GAIA_TAP, data=data, timeout=timeout)
            if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                return r.text
            msg = f"HTTP {r.status_code}"
        except requests.RequestException as e:
            msg = type(e).__name__
        print(f"    Gaia archive: {msg}; attempt {attempt}", flush=True)
        time.sleep(10 * attempt)
    raise RuntimeError("the Gaia archive did not answer")


def gaia_queries() -> dict[str, tuple[str, str]]:
    """file name -> (ADQL, note)."""
    ids = ", ".join(str(s["gaia"]) for s in cfg.SYSTEMS.values())
    pix = f"CAST(source_id / {2 ** (35 + 2 * (12 - cfg.HPX_LEVEL))} AS INTEGER)"
    q: dict[str, tuple[str, str]] = {}
    for rel in ("dr3", "dr4"):
        tab = f"gaia{rel}.vari_eclipsing_binary"
        q[f"eb_sky_{rel}.csv"] = (
            f"SELECT {pix} AS hpx, COUNT(*) AS n FROM {tab} GROUP BY hpx ORDER BY hpx",
            f"Number of Gaia {rel.upper()} eclipsing-binary candidates per HEALPix pixel "
            f"(level {cfg.HPX_LEVEL}, nested, equatorial)")
        q[f"eb_period_{rel}.csv"] = (
            f"SELECT CAST(FLOOR(50 * LOG10(1 / frequency)) AS INTEGER) AS bin, COUNT(*) AS n "
            f"FROM {tab} GROUP BY bin ORDER BY bin",
            f"Histogram of log10(period/day), bins of 0.02 dex, Gaia {rel.upper()} candidates")
        q[f"eb_total_{rel}.csv"] = (
            f"SELECT COUNT(*) AS n, MIN(1 / frequency) AS p_min, MAX(1 / frequency) AS p_max, "
            f"AVG(global_ranking) AS mean_rank FROM {tab}",
            f"Size and period range of the Gaia {rel.upper()} eclipsing-binary table")
        q[f"targets_eb_{rel}.csv"] = (f"SELECT * FROM {tab} WHERE source_id IN ({ids})",
                                      f"Our two binaries in Gaia {rel.upper()}'s table")
    q["targets_source_dr3.csv"] = (
        "SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, ruwe, phot_g_mean_mag, "
        f"bp_rp, radial_velocity FROM gaiadr3.gaia_source WHERE source_id IN ({ids})",
        "Gaia DR3 astrometry and photometry of our two binaries")
    q["targets_nss_dr4.csv"] = (
        f"SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({ids})",
        "Gaia DR4 orbital solutions of our two binaries")
    for name, s in cfg.SYSTEMS.items():
        slug = name.lower().replace(" ", "_")
        q[f"field_{slug}.csv"] = (
            "SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag, bp_rp, parallax "
            f"FROM gaiadr3.gaia_source WHERE 1 = CONTAINS(POINT(ra, dec), "
            f"CIRCLE({s['ra']}, {s['dec']}, 0.05)) AND phot_g_mean_mag < 19.5",
            f"Gaia DR3 neighbours within 3 arcmin of {name}, for light that leaks into TESS's pixels")
    ra, dec = cfg.SPHERE_NORTH_CHECK
    q["field_sphere_check.csv"] = (
        "SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag FROM gaiadr3.gaia_source "
        f"WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE({ra}, {dec}, 0.002))",
        "Gaia DR3 stars within 7 arcsec of a SPHERE comparison star: which way is north in its images?")
    return q


def fetch_gaia(manifest: dict) -> None:
    for name, (adql, note) in gaia_queries().items():
        key = f"gaia/{name}"
        if cached(manifest, key):
            continue
        t0 = time.time()
        text = tap(adql)
        dest = cfg.RAW_DIR / key
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(text)
        print(f"  {key}  ({text.count(chr(10)) - 1} rows, {time.time() - t0:.0f} s)", flush=True)
        record(manifest, key, cfg.GAIA_TAP, note, adql=adql)
    fetch_gaia_epochs(manifest)


def fetch_gaia_epochs(manifest: dict) -> None:
    """Individual DR4 velocities and photometry of the two binaries (DataLink)."""
    ids = ",".join(str(s["gaia"]) for s in cfg.SYSTEMS.values())
    for kind, note in [
            ("EPOCH_PARAMETERS_RVS_DOUBLE", "Gaia DR4 epoch radial velocities of both stars"),
            ("EPOCH_PARAMETERS_RVS_SINGLE", "Gaia DR4 epochs at which only one line system was seen"),
            ("EPOCH_PHOTOMETRY", "Gaia DR4 epoch photometry"),
            ("EPOCH_ASTROMETRY", "Gaia DR4 epoch astrometry: every single position measurement"),
            ("EPOCH_FLAGS_NSS", "Gaia DR4: epochs used by the binary-orbit pipeline")]:
        key = f"gaia/{kind.lower()}.csv"
        if cached(manifest, key):
            continue
        params = {"RETRIEVAL_TYPE": kind, "ID": ids, "RELEASE": "Gaia DR4",
                  "DATA_STRUCTURE": "DATAMODEL_GAIA", "FORMAT": "csv", "USE_ZIP_ALWAYS": "true"}
        for attempt in range(1, 6):
            try:
                r = SESSION.get(cfg.GAIA_DATA, params=params, timeout=200)
                if r.status_code == 200 and r.content[:2] == b"PK":
                    break
                msg = f"HTTP {r.status_code}"
            except requests.RequestException as e:
                msg = type(e).__name__
            print(f"    Gaia data server: {msg}; attempt {attempt}", flush=True)
            time.sleep(15 * attempt)
        else:
            raise RuntimeError(f"Gaia data server: no answer for {kind}")
        with zipfile.ZipFile(io.BytesIO(r.content)) as z:
            names = z.namelist()
            if len(names) != 1:
                raise RuntimeError(f"{kind}: expected one file in the archive, got {names}")
            blob = z.read(names[0])
        dest = cfg.RAW_DIR / key
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(blob)
        print(f"  {key}  ({len(blob) / 1e3:.0f} kB)", flush=True)
        record(manifest, key, cfg.GAIA_DATA, note, request=params)


# --- main ----------------------------------------------------------------------------------

GROUPS = ["literature", "vizier", "debcat", "tess", "harps", "gaia", "models", "sphere"]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--group", choices=GROUPS, action="append", help="fetch only these groups")
    a = ap.parse_args(argv)
    groups = a.group or GROUPS
    manifest = load_manifest()
    failed = []
    for g in groups:
        print(f"[{g}]", flush=True)
        jobs = [(lambda e=e: fetch_file(e, manifest), e["path"])
                for e in cfg.DOWNLOADS if e["group"] == g]
        if g == "vizier":
            jobs = [(lambda t=t: fetch_vizier(t, manifest), t["path"]) for t in cfg.VIZIER_TABLES]
        elif g == "debcat":
            jobs = [(lambda: fetch_debcat(manifest), "debcat")]
        elif g == "gaia":
            jobs = [(lambda: fetch_gaia(manifest), "gaia")]
        elif g == "harps":
            jobs.append((lambda: fetch_solar(manifest), "solar atlas"))
        for job, name in jobs:
            try:
                job()
            except RuntimeError as e:
                print(f"  FAILED {name}: {e}", flush=True)
                failed.append(name)
    total = sum(f["bytes"] for f in manifest["files"].values())
    print(f"{len(manifest['files'])} files, {total / 1e6:.0f} MB in the manifest")
    if failed:
        print("failed:", ", ".join(failed))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
