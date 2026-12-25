"""Download and cache every input of the project, recording provenance.

    python fetch_data.py            # everything not yet cached (~1.4 GB)
    python fetch_data.py --refresh-volatile   # re-download the two glitch tables

Each file lands in ``data/raw/<path>`` and gets an entry in
``data/manifest.json``: URL, size, SHA-256 and the UTC retrieval time. Files
already present are not downloaded again, so once the cache is warm the whole
project runs offline. Downloads resume after an interruption (HTTP ranges).

Zenodo allows ~133 requests per minute per IP address, shared by every
download from this machine; on HTTP 429 we wait for ``Retry-After``.
"""

from __future__ import annotations

import argparse
import datetime as dt
import fcntl
import hashlib
import json
import os
import re
import shutil
import sys
import tarfile
import time
from pathlib import Path

import requests

import config as cfg

C2_PSRCAT_DB = cfg.PROJECT_DIR.parent / "03-pulsar-ppdot" / "data" / "psrcat_v2.8.1.db"
PSRCAT_VERSION = "2.8.1"
PSRCAT_URL = ("https://www.atnf.csiro.au/research/pulsar/psrcat/downloads/"
              f"psrcat_pkg.v{PSRCAT_VERSION}.tar.gz")
PSRCAT_DB = cfg.RAW_DIR / "psrcat" / f"psrcat_v{PSRCAT_VERSION}.db"


# --- manifest -----------------------------------------------------------------------

def load_manifest() -> dict:
    if cfg.MANIFEST_PATH.exists():
        return json.loads(cfg.MANIFEST_PATH.read_text())
    return {"files": {}}


def save_manifest(m: dict) -> None:
    tmp = cfg.MANIFEST_PATH.with_suffix(".tmp")
    tmp.write_text(json.dumps(m, indent=1, sort_keys=True))
    tmp.replace(cfg.MANIFEST_PATH)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def now_utc() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


# --- downloading --------------------------------------------------------------------

SESSION = requests.Session()
SESSION.headers["User-Agent"] = cfg.USER_AGENT
# Zenodo gzips some text files on the fly when asked to; the checksums are of
# the plain files, and Range requests need the plain bytes, so ask for those.
SESSION.headers["Accept-Encoding"] = "identity"


def download(url: str, dest: Path, *, tries: int = 8, timeout: float = 120.0) -> None:
    """Stream ``url`` to ``dest``, resuming a partial ``.part`` file if present."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, tries + 1):
        have = part.stat().st_size if part.exists() else 0
        headers = {"Range": f"bytes={have}-"} if have else {}
        try:
            with SESSION.get(url, headers=headers, stream=True, timeout=timeout,
                             allow_redirects=True) as r:
                if r.status_code == 429:
                    wait = float(r.headers.get("Retry-After", 60))
                    print(f"    rate-limited; waiting {wait:.0f} s", flush=True)
                    time.sleep(wait + 1)
                    continue
                if r.status_code == 416 and have:  # already complete
                    part.replace(dest)
                    return
                if have and r.status_code == 200:  # server ignored the range
                    have = 0
                    part.unlink(missing_ok=True)
                r.raise_for_status()
                total = r.headers.get("Content-Length")
                total = int(total) + have if total else None
                mode = "ab" if have else "wb"
                t0, done = time.time(), have
                with open(part, mode) as f:
                    # raw bytes: never let the client undo a Content-Encoding
                    for chunk in r.raw.stream(1 << 20, decode_content=False):
                        f.write(chunk)
                        done += len(chunk)
                        if total and time.time() - t0 > 20:
                            print(f"    {done / 1e6:8.1f} / {total / 1e6:.1f} MB", flush=True)
                            t0 = time.time()
            if total is not None and part.stat().st_size != total:
                raise IOError(f"incomplete: {part.stat().st_size} of {total} bytes")
            part.replace(dest)
            return
        except (requests.RequestException, IOError) as e:
            wait = min(10 * attempt, 90)
            print(f"    attempt {attempt} failed ({type(e).__name__}: {e}); retry in {wait} s",
                  flush=True)
            time.sleep(wait)
    raise RuntimeError(f"could not download {url}")


_ZENODO_FILES: dict[int, dict] = {}


def expected(url: str) -> dict:
    """What the server says the file should be: Zenodo publishes an MD5 and a
    size for every file; elsewhere we use the Content-Length of a HEAD request."""
    m = re.match(r"https://zenodo.org/records/(\d+)/files/([^?]+)", url)
    if m:
        rec, name = int(m.group(1)), requests.utils.unquote(m.group(2))
        if rec not in _ZENODO_FILES:
            for attempt in range(5):
                r = SESSION.get(f"https://zenodo.org/api/records/{rec}", timeout=60)
                if r.status_code == 429:
                    time.sleep(float(r.headers.get("Retry-After", 60)) + 1)
                    continue
                r.raise_for_status()
                _ZENODO_FILES[rec] = {f["key"]: f for f in r.json()["files"]}
                break
        f = _ZENODO_FILES[rec][name]
        return dict(bytes=int(f["size"]), md5=f["checksum"].split(":", 1)[1])
    try:
        r = SESSION.head(url, timeout=60, allow_redirects=True)
        n = r.headers.get("Content-Length")
        if r.ok and n and "gzip" not in r.headers.get("Content-Encoding", ""):
            return dict(bytes=int(n))
    except requests.RequestException:
        pass
    return {}


def md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def verify(path: Path, exp: dict) -> bool:
    if exp.get("bytes") is not None and path.stat().st_size != exp["bytes"]:
        return False
    if exp.get("md5") and md5(path) != exp["md5"]:
        return False
    return True


def fetch_one(entry: dict, manifest: dict, *, refresh: bool = False) -> Path:
    dest = cfg.RAW_DIR / entry["path"]
    rec = manifest["files"].get(entry["path"])
    if dest.exists() and rec and rec.get("verified") and not refresh:
        return dest
    exp = {} if entry.get("volatile") else expected(entry["url"])
    if dest.exists() and not refresh and verify(dest, exp):
        print(f"  verified {entry['path']}", flush=True)
    else:
        print(f"  fetching {entry['path']}", flush=True)
        dest.unlink(missing_ok=True)
        download(entry["url"], dest)
        if not verify(dest, exp):
            raise RuntimeError(f"{entry['path']}: size/checksum differ from the server's")
    manifest["files"][entry["path"]] = dict(
        url=entry["url"], bytes=dest.stat().st_size, sha256=sha256(dest),
        md5_checked=bool(exp.get("md5")), size_checked=exp.get("bytes") is not None,
        verified=True, retrieved_utc=(rec or {}).get("retrieved_utc") or now_utc(),
        note=entry.get("note", ""))
    save_manifest(manifest)
    return dest


# --- LALSuite equation-of-state tables -------------------------------------------------

def lalsuite_commit(manifest: dict) -> str:
    """Resolve (once) and pin the lalsuite commit the tables come from."""
    if manifest.get("lalsuite_commit"):
        return manifest["lalsuite_commit"]
    api = ("https://git.ligo.org/api/v4/projects/lscsoft%2Flalsuite/repository/commits/"
           f"{cfg.LALSUITE_REF}")
    r = SESSION.get(api, timeout=60)
    r.raise_for_status()
    sha = r.json()["id"]
    manifest["lalsuite_commit"] = sha
    manifest["lalsuite_commit_date"] = r.json().get("committed_date")
    save_manifest(manifest)
    return sha


def fetch_lalsuite_eos(manifest: dict) -> None:
    commit = lalsuite_commit(manifest)
    names = list(dict.fromkeys(list(cfg.NAMED_EOS) + list(cfg.READ2009_LAL.values())
                               + list(cfg.MODERN_EOS)))
    for name in names:
        entry = dict(path=f"eos/lalsuite/LALSimNeutronStarEOS_{name}.dat.gz",
                     url=cfg.LALSUITE_RAW.format(commit=commit, name=name),
                     note=f"LALSuite tabulated EOS {name} (commit {commit[:10]})")
        fetch_one(entry, manifest)


# --- ATNF catalogue (shared with C2) -----------------------------------------------------

def fetch_psrcat(manifest: dict) -> Path:
    """Reuse C2's copy of the ATNF catalogue by hard link; otherwise download it."""
    key = f"psrcat/psrcat_v{PSRCAT_VERSION}.db"
    if PSRCAT_DB.exists() and key in manifest["files"]:
        return PSRCAT_DB
    PSRCAT_DB.parent.mkdir(parents=True, exist_ok=True)
    if C2_PSRCAT_DB.exists():
        if not PSRCAT_DB.exists():
            try:
                os.link(C2_PSRCAT_DB, PSRCAT_DB)
            except OSError:
                shutil.copy2(C2_PSRCAT_DB, PSRCAT_DB)
        src = f"hard link to C2's copy ({C2_PSRCAT_DB.parent.parent.name}/data)"
        url = PSRCAT_URL
    else:
        tarball = PSRCAT_DB.parent / f"psrcat_pkg.v{PSRCAT_VERSION}.tar.gz"
        download(PSRCAT_URL, tarball)
        with tarfile.open(tarball) as tf:
            member = next(m for m in tf.getmembers() if m.name.endswith("psrcat.db"))
            with tf.extractfile(member) as fsrc, open(PSRCAT_DB, "wb") as fdst:
                shutil.copyfileobj(fsrc, fdst)
        src = "extracted from the ATNF tarball"
        url = PSRCAT_URL
    manifest["files"][key] = dict(url=url, bytes=PSRCAT_DB.stat().st_size,
                                  sha256=sha256(PSRCAT_DB), retrieved_utc=now_utc(),
                                  note=f"ATNF Pulsar Catalogue v{PSRCAT_VERSION}; {src}")
    save_manifest(manifest)
    return PSRCAT_DB


# --- entry point -----------------------------------------------------------------------

def fetch_all(*, refresh_volatile: bool = False) -> dict:
    lock = open(cfg.DATA_DIR / ".fetch.lock", "w")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        raise SystemExit("another fetch_data.py is already running in this folder")
    manifest = load_manifest()
    print("Downloading inputs (cached files are skipped)")
    for entry in cfg.DOWNLOADS:
        fetch_one(entry, manifest, refresh=refresh_volatile and entry.get("volatile", False))
    fetch_lalsuite_eos(manifest)
    fetch_psrcat(manifest)
    total = sum(v["bytes"] for v in manifest["files"].values())
    print(f"  {len(manifest['files'])} files, {total / 1e9:.2f} GB in data/raw")
    return manifest


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--refresh-volatile", action="store_true",
                    help="re-download the glitch tables (they are updated by their curators)")
    args = ap.parse_args(argv)
    fetch_all(refresh_volatile=args.refresh_volatile)
    return 0


if __name__ == "__main__":
    sys.exit(main())
