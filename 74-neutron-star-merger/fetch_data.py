"""Download and cache everything the analysis needs (~1.9 GB the first time).

All of it is public, from four places:

1. **Strain data** (GWOSC and the LIGO Document Control Center), 4096 s around
   the merger, 4096 samples per second, for LIGO Hanford (H1), LIGO Livingston
   (L1) and Virgo (V1), in two calibrations:
   - ``c00`` -- the low-latency data the searches used in August 2017 (DCC
     P1700337), checked against the md5 sums published with them;
   - ``gwtc1`` -- the final calibration with noise subtraction, as released
     with the GWTC-1 catalogue (GWOSC event record GW170817-v3).
   Both still contain the instrumental glitch in Livingston 1.1 s before the
   merger.

2. **The glitch-subtracted Livingston frame** (DCC T1700406-v3, 1.03 GB, 16 kHz):
   a GWF frame file holding three channels -- Livingston's strain with the
   glitch, the same strain with BayesWave's glitch model subtracted (what the
   GWTC-1 parameter estimation used), and the glitch model itself. We read it
   with our own frame reader (``gwf.py``).

3. **LIGO/Virgo results** used as references and as inputs to the standard
   siren: the GWTC-1 posterior samples (DCC P1800370), the 2018 "properties"
   paper's samples and noise spectra with the sky fixed to the kilonova (DCC
   P1800061), and the standard-siren paper's own figure data (DCC P1700296).

4. **Fermi GBM data** for trigger bn170817529 (HEASARC): time-tagged events
   (every photon, with its arrival time and energy channel) for all 14
   detectors, the trigger data and catalogue files, and the spacecraft's
   position-and-attitude history for the day.

Everything is cached under ``data/``; ``data/manifest.json`` records each file's
URL, size, SHA-256 and the date fetched. Nothing already present is fetched
again, and interrupted downloads resume. Large files are fetched as parallel
byte ranges: GWOSC serves ~0.6 MB/s per connection.

    python fetch_data.py            # everything
    python fetch_data.py gbm pe     # just some groups
    python fetch_data.py --list
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import json
import sys
import time
import urllib.error
import urllib.request
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

from config import (DATA_DIR, EVENT_JSON_PATH, FRAME_DIR, GBM_DATE, GBM_DIR,
                    GBM_TRIGGER, H0_PAPER_DIR, MANIFEST_PATH, PE_DIR, STRAIN_DIR,
                    TEST_DIR)

USER_AGENT = "astrophysics-project-atlas/0.1 (hobbyist; caches every download)"
PART_BYTES = 16 * 1024 * 1024
MAX_PARALLEL_PARTS = 6
RETRIES = 6

EVENT_API_URL = "https://gwosc.org/eventapi/json/GWTC-1-confident/GW170817/v3/"
C00_BASE = "https://dcc.ligo.org/public/0146/P1700337/001/"
C00_FILES = {
    "H1": "H-H1_LOSC_C00_4_V1-1187006834-4096.hdf5",
    "L1": "L-L1_LOSC_C00_4_V1-1187006834-4096.hdf5",
    "V1": "V-V1_LOSC_C00_4_V1-1187006834-4096.hdf5",
}
FRAME_URL = ("https://dcc.ligo.org/public/0144/T1700406/003/"
             "L-L1_CLEANED_HOFT_C02_T1700406_v3-1187008667-4096.gwf")
PE_FILES = {
    "GW170817_GWTC-1.hdf5": "https://dcc.ligo.org/public/0157/P1800370/005/GW170817_GWTC-1.hdf5",
    "high_spin_PhenomPNRT_posterior_samples.dat.gz":
        "https://dcc.ligo.org/public/0150/P1800061/011/high_spin_PhenomPNRT_posterior_samples.dat.gz",
    "low_spin_PhenomPNRT_posterior_samples.dat.gz":
        "https://dcc.ligo.org/public/0150/P1800061/011/low_spin_PhenomPNRT_posterior_samples.dat.gz",
    "GW170817_PSDs.dat": "https://dcc.ligo.org/public/0150/P1800061/011/GW170817_PSDs.dat",
    "P1800061_README.md": "https://dcc.ligo.org/public/0150/P1800061/011/README.md",
}
H0_PAPER_BASE = "https://dcc.ligo.org/public/0145/P1700296/005/"
#: The H0 posterior samples behind the paper's Fig. 1 and Extended Data Fig. 2 (the
#: canonical analysis and its flat-in-z and 250 km/s variants).
H0_PAPER_FILES = ("Figure1.csv", "ExtendedDataFigure2.csv")
GBM_BASE = f"https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/2017/{GBM_TRIGGER}/current/"
GBM_DETECTORS = tuple(f"n{i}" for i in "0123456789ab") + ("b0", "b1")
GBM_POSHIST_URL = ("https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/daily/2017/08/17/current/"
                   f"glg_poshist_all_{GBM_DATE}_v01.fit")
#: Small 32 s files GWOSC serves in both HDF5 and GWF: the frame reader is
#: tested by reading the GWF and comparing with the HDF5 copy, sample by sample.
TEST_URLS = {
    f"{ifo[0]}-{ifo}_GWOSC_4KHZ_R1-1187008867-32.{ext}":
        f"https://gwosc.org/eventapi/json/GWTC-1-confident/GW170817/v3/"
        f"{ifo[0]}-{ifo}_GWOSC_4KHZ_R1-1187008867-32.{ext}"
    for ifo in ("H1", "L1", "V1") for ext in ("hdf5", "gwf")
}


@dataclass(frozen=True)
class Item:
    group: str
    url: str
    dest: Path
    md5: str | None = None


# --------------------------------------------------------------------------
# Manifest and checksums
# --------------------------------------------------------------------------

def _load_manifest() -> dict:
    if MANIFEST_PATH.exists():
        return json.loads(MANIFEST_PATH.read_text())
    return {"files": {}}


def _save_manifest(manifest: dict) -> None:
    tmp = MANIFEST_PATH.with_suffix(".tmp")
    tmp.write_text(json.dumps(manifest, indent=2, sort_keys=True))
    tmp.replace(MANIFEST_PATH)


def _digest(path: Path, algo: str) -> str:
    h = hashlib.new(algo)
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# --------------------------------------------------------------------------
# HTTP
# --------------------------------------------------------------------------

def _request(url: str, *, headers=None, method="GET"):
    h = {"User-Agent": USER_AGENT}
    h.update(headers or {})
    return urllib.request.urlopen(urllib.request.Request(url, headers=h, method=method), timeout=120)


def _with_retries(fn, what: str):
    delay = 2.0
    for attempt in range(1, RETRIES + 1):
        try:
            return fn()
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as exc:
            if attempt == RETRIES:
                raise RuntimeError(f"{what}: giving up after {RETRIES} attempts ({exc})") from exc
            time.sleep(delay)
            delay = min(delay * 2, 60.0)


def remote_size(url: str) -> tuple[int, bool]:
    """Size in bytes and whether the server honours byte ranges."""
    def head():
        with _request(url, method="HEAD") as r:
            return int(r.headers.get("Content-Length") or 0), r.headers.get("Accept-Ranges") == "bytes"
    return _with_retries(head, f"HEAD {url}")


def _fetch_range(url: str, start: int, stop: int, dest: Path) -> None:
    """Bytes [start, stop] inclusive into ``dest`` (resumes a partial part)."""
    want = stop - start + 1
    have = dest.stat().st_size if dest.exists() else 0
    if have == want:
        return
    if have > want:
        dest.unlink()
        have = 0

    def get():
        nonlocal have
        with _request(url, headers={"Range": f"bytes={start + have}-{stop}"}) as r:
            if r.status != 206:
                raise ConnectionError(f"server ignored the byte range (HTTP {r.status})")
            with open(dest, "ab") as out:
                for chunk in iter(lambda: r.read(1 << 16), b""):
                    out.write(chunk)
                    have += len(chunk)
        if have != want:
            raise ConnectionError(f"short read {have}/{want}")
    _with_retries(get, f"range {start}-{stop} of {url}")


def download(item: Item, *, quiet: bool = False) -> Path:
    """Fetch one file unless an intact copy is cached. Returns its path."""
    manifest = _load_manifest()
    key = str(item.dest.relative_to(DATA_DIR))
    entry = manifest["files"].get(key)
    if item.dest.exists() and entry and entry.get("bytes") == item.dest.stat().st_size:
        if not quiet:
            print(f"  cached   {key}")
        return item.dest

    item.dest.parent.mkdir(parents=True, exist_ok=True)
    size, ranges = remote_size(item.url)
    t0 = time.time()
    if not quiet:
        print(f"  fetching {key} ({size / 1e6:.1f} MB)", flush=True)
    partial = item.dest.with_name(item.dest.name + ".part")
    if ranges and size > PART_BYTES:
        bounds = [(s, min(s + PART_BYTES, size) - 1) for s in range(0, size, PART_BYTES)]
        parts = [item.dest.with_name(f"{item.dest.name}.part{i:04d}") for i in range(len(bounds))]
        with cf.ThreadPoolExecutor(MAX_PARALLEL_PARTS) as pool:
            futures = [pool.submit(_fetch_range, item.url, a, b, p) for (a, b), p in zip(bounds, parts)]
            for n, fut in enumerate(cf.as_completed(futures), 1):
                fut.result()
                if not quiet and (n % 8 == 0 or n == len(futures)):
                    print(f"           {n}/{len(futures)} parts", flush=True)
        with open(partial, "wb") as out:
            for p in parts:
                with open(p, "rb") as f:
                    for chunk in iter(lambda: f.read(1 << 20), b""):
                        out.write(chunk)
        for p in parts:
            p.unlink()
    else:
        def get():
            with _request(item.url) as r, open(partial, "wb") as out:
                for chunk in iter(lambda: r.read(1 << 16), b""):
                    out.write(chunk)
        _with_retries(get, item.url)

    got = partial.stat().st_size
    if size and got != size:
        partial.unlink()
        raise RuntimeError(f"{key}: expected {size} bytes, got {got}")
    md5 = None
    if item.md5:
        md5 = _digest(partial, "md5")
        if md5 != item.md5:
            partial.unlink()
            raise RuntimeError(f"{key}: md5 {md5} does not match the published {item.md5}")
    partial.replace(item.dest)

    manifest = _load_manifest()
    manifest["files"][key] = {
        "url": item.url,
        "bytes": got,
        "sha256": _digest(item.dest, "sha256"),
        "md5_checked_against_publisher": md5,
        "fetched_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    _save_manifest(manifest)
    if not quiet:
        dt = time.time() - t0
        print(f"           done in {dt:.0f} s ({got / 1e6 / max(dt, 1e-3):.1f} MB/s)", flush=True)
    return item.dest


# --------------------------------------------------------------------------
# What to fetch
# --------------------------------------------------------------------------

def event_record(*, refresh: bool = False) -> dict:
    """GWOSC's record for GW170817 (catalogue values and the strain file URLs)."""
    if EVENT_JSON_PATH.exists() and not refresh:
        return json.loads(EVENT_JSON_PATH.read_text())

    def get():
        with _request(EVENT_API_URL) as r:
            return json.loads(r.read())
    record = _with_retries(get, EVENT_API_URL)
    EVENT_JSON_PATH.write_text(json.dumps(record, indent=1))
    return record


def _c00_md5() -> dict:
    path = STRAIN_DIR / "P1700337_md5.txt"
    if not path.exists():
        def get():
            with _request(C00_BASE + "md5.txt") as r:
                return r.read().decode()
        path.write_text(_with_retries(get, "P1700337 md5.txt"))
    sums = {}
    for line in path.read_text().splitlines():
        parts = line.split()
        if len(parts) == 2:
            sums[parts[1]] = parts[0]
    return sums


def strain_path(version: str, ifo: str) -> Path:
    """Where the 4096 s strain file of one calibration version is cached."""
    if version == "c00":
        return STRAIN_DIR / C00_FILES[ifo]
    if version == "gwtc1":
        return STRAIN_DIR / f"{ifo[0]}-{ifo}_GWOSC_4KHZ_R1-1187006835-4096.hdf5"
    raise ValueError(version)


FRAME_PATH = FRAME_DIR / FRAME_URL.rsplit("/", 1)[1]


def gbm_path(kind: str, det: str = "all", version: str = "v00", ext: str = "fit") -> Path:
    return GBM_DIR / f"glg_{kind}_{det}_{GBM_TRIGGER}_{version}.{ext}"


POSHIST_PATH = GBM_DIR / GBM_POSHIST_URL.rsplit("/", 1)[1]


def items(groups=None) -> list[Item]:
    out: list[Item] = []
    want = set(groups or ("test", "strain_gwtc1", "strain_c00", "frame", "pe", "h0paper", "gbm"))

    if "test" in want:
        for name, url in TEST_URLS.items():
            out.append(Item("test", url, TEST_DIR / name))
    if "strain_gwtc1" in want:
        record = event_record()
        ev = next(iter(record["events"].values()))
        for s in ev["strain"]:
            if s["format"] == "hdf5" and s["duration"] == 4096 and s["sampling_rate"] == 4096 \
                    and s["detector"] in ("H1", "L1", "V1"):
                out.append(Item("strain_gwtc1", s["url"], strain_path("gwtc1", s["detector"])))
    if "strain_c00" in want:
        sums = _c00_md5()
        for ifo, name in C00_FILES.items():
            out.append(Item("strain_c00", C00_BASE + name, STRAIN_DIR / name, sums.get(name)))
    if "frame" in want:
        out.append(Item("frame", FRAME_URL, FRAME_PATH))
    if "pe" in want:
        for name, url in PE_FILES.items():
            out.append(Item("pe", url, PE_DIR / name))
    if "h0paper" in want:
        for name in H0_PAPER_FILES:
            out.append(Item("h0paper", H0_PAPER_BASE + name, H0_PAPER_DIR / name))
    if "gbm" in want:
        for det in GBM_DETECTORS:
            out.append(Item("gbm", GBM_BASE + gbm_path("tte", det).name, gbm_path("tte", det)))
        for kind, version in (("trigdat", "v01"), ("tcat", "v03"), ("bcat", "v01")):
            p = gbm_path(kind, "all", version)
            out.append(Item("gbm", GBM_BASE + p.name, p))
        out.append(Item("gbm", GBM_POSHIST_URL, POSHIST_PATH))
    return out


def fetch_all(groups=None, *, quiet: bool = False) -> list[Path]:
    return [download(it, quiet=quiet) for it in items(groups)]


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("groups", nargs="*", help="test strain_gwtc1 strain_c00 frame pe h0paper gbm")
    parser.add_argument("--list", action="store_true", help="list the files and exit")
    args = parser.parse_args(argv)
    todo = items(args.groups or None)
    if args.list:
        for it in todo:
            print(f"{it.group:13s} {it.dest.relative_to(DATA_DIR)}  <- {it.url}")
        return 0
    for it in todo:
        download(it)
    print(f"{len(todo)} files present under {DATA_DIR.name}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
