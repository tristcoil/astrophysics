"""Download and cache everything the analysis needs (all public).

Groups (``--only`` picks some):

* ``catalog``    GWOSC cumulative event list, GWTC-1 to GWTC-5.0 (0.7 MB).
* ``lvk``        Small files of the LVK population releases: GWTC-5.0 event lists,
                 notebooks and figure PDFs; the GWTC-4.0 O4a list with PE labels;
                 GWTC-3's Table 1. Plus the Zenodo record metadata (~10 MB).
* ``papers``     arXiv sources of the GWTC-5.0 and GWTC-4.0 population papers,
                 for their published numbers and vector figures (~18 MB).
* ``graveyard``  Freire's pulsar-mass table; a snapshot of project I4's black
                 holes weighed by light (if I4 has been run).
* ``pe``         Posterior samples of 294 mergers, read by byte range out of the
                 LVK PE releases (~6 GB transferred, ~0.9 GB kept).
* ``injections`` LVK sensitivity estimates: the O1-O4b (1.14 GB) and O1-O4a
                 (0.62 GB) mixtures and the reference PSDs (25 MB).
* ``answer``     GWTC-4.0's default-model hyperposterior (inside the 352 MB
                 GWTC-4.0-aux archive of the GWTC-5.0 population release).
* ``segments``   GWOSC lists of when each detector was taking data, O3a-O4b
                 (11 small files, 0.6 MB).

Every file lands under ``data/`` with its URL, size, checksum and retrieval
time in ``data/manifest.json``. Nothing cached is fetched twice, so after one
run the whole project works offline. Big files come in parallel 32 MB byte
ranges, resume after interruption and are checked against Zenodo's MD5s.

    python fetch_data.py                   # everything (~8 GB over the network)
    python fetch_data.py --only catalog lvk papers graveyard
    python fetch_data.py --only pe --workers 3
"""

from __future__ import annotations

import argparse
import json
import sys
import tarfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import config as cfg
import remote

_manifest_lock = threading.Lock()


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _manifest() -> dict:
    with _manifest_lock:
        return json.loads(cfg.MANIFEST_PATH.read_text()) if cfg.MANIFEST_PATH.exists() else {}


def record(key: str, entry: dict) -> None:
    with _manifest_lock:
        man = json.loads(cfg.MANIFEST_PATH.read_text()) if cfg.MANIFEST_PATH.exists() else {}
        man[key] = {**entry, "retrieved": entry.get("retrieved", _now())}
        tmp = cfg.MANIFEST_PATH.with_suffix(".json.part")
        tmp.write_text(json.dumps(man, indent=1, sort_keys=True))
        tmp.replace(cfg.MANIFEST_PATH)


def fetch_small(url: str, dest: Path, what: str) -> Path:
    if not dest.exists():
        data = remote.get(url)
        tmp = dest.with_name(dest.name + ".part")
        tmp.write_bytes(data)
        tmp.replace(dest)
        record(str(dest.relative_to(cfg.DATA_DIR)), {
            "url": url, "bytes": dest.stat().st_size, "md5": remote.md5sum(dest), "what": what})
    return dest


def zenodo_file(record_id: str, key: str, dest_dir: Path, what: str, big: bool = False) -> Path:
    import pe_samples

    meta = pe_samples.zenodo_files(record_id)[key]
    dest = dest_dir / key
    rel = str(dest.relative_to(cfg.DATA_DIR))
    if dest.exists() and dest.stat().st_size == meta["size"]:
        if rel not in _manifest():               # finished by an earlier, interrupted run
            got = remote.md5sum(dest)
            if got != meta["md5"]:
                raise IOError(f"{key}: MD5 {got} != {meta['md5']}; delete it and rerun")
            record(rel, {"url": meta["url"], "zenodo_record": record_id, "bytes": meta["size"],
                         "md5": meta["md5"], "what": what})
        return dest
    if big:
        remote.download(meta["url"], dest, meta["size"], meta["md5"], label=key[:50])
    else:
        data = remote.get(meta["url"])
        if len(data) != meta["size"]:
            raise IOError(f"{key}: got {len(data)} bytes, Zenodo lists {meta['size']}")
        dest.write_bytes(data)
        got = remote.md5sum(dest)
        if got != meta["md5"]:
            dest.unlink()
            raise IOError(f"{key}: MD5 {got} != {meta['md5']}")
    record(rel, {"url": meta["url"], "zenodo_record": record_id, "bytes": meta["size"],
                 "md5": meta["md5"], "what": what})
    return dest


def safe_extract(archive: Path, dest: Path, members=None) -> None:
    """Extract a tar archive without letting it write outside ``dest``."""
    dest.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive) as tf:
        names = tf.getmembers() if members is None else [m for m in tf.getmembers()
                                                         if members(m.name)]
        tf.extractall(dest, members=names, filter="data")


# ---------------------------------------------------------------------------
# Groups
# ---------------------------------------------------------------------------


def fetch_catalog() -> None:
    import events
    fetch_small(cfg.GWOSC_URL, events.GWOSC_PATH,
                "GWOSC cumulative event list (all GWTC releases, newest version of each)")


def fetch_lvk() -> None:
    import events
    import pe_samples

    for rec in [r for recs in cfg.PE_RECORDS.values() for r in recs] + [
            cfg.POP5_RECORD, cfg.POP4_RECORD, cfg.POP3_RECORD, cfg.SENS5_RECORD, cfg.SENS4_RECORD]:
        pe_samples.zenodo_record(rec)
        record(f"raw/zenodo_{rec}.json", {"url": cfg.ZENODO_API + rec,
                                          "what": "Zenodo record metadata (files, sizes, MD5s)"})
    raw = cfg.RAW_DIR / "lvk"
    raw.mkdir(exist_ok=True)
    for key, what in (("Event_list.tar.gz", "GWTC-5.0 population event lists"),
                      ("scripts.tar.gz", "GWTC-5.0 population figure notebooks"),
                      ("figures.tar.gz", "GWTC-5.0 population figures (PDF)"),
                      ("README.md", "GWTC-5.0 population release README")):
        p = zenodo_file(cfg.POP5_RECORD, key, raw, what)
        if key.endswith(".tar.gz"):
            safe_extract(p, events.POP5_DIR)
    p = zenodo_file(cfg.POP4_RECORD, "o4a_event_list.tar", raw,
                    "GWTC-4.0 population O4a event list with PE labels")
    safe_extract(p, events.POP4_DIR)
    p = zenodo_file(cfg.POP3_RECORD, "table_data.tar.gz", raw, "GWTC-3 population table data")
    safe_extract(p, events.POP3_DIR)
    for key in ("gwtc-5_o1234ab_sensitivity-estimates.md",):
        zenodo_file(cfg.SENS5_RECORD, key, raw, "GWTC-5.0 sensitivity release README")


def fetch_papers() -> None:
    for tag, arxiv_id in cfg.ARXIV_PAPERS.items():
        dest = cfg.LIT_DIR / f"arxiv_{arxiv_id}.tar.gz"
        fetch_small(cfg.ARXIV_EPRINT + arxiv_id, dest, f"arXiv source of {arxiv_id} ({tag})")
        out = cfg.LIT_DIR / f"arxiv_{arxiv_id}"
        if not out.exists():
            safe_extract(dest, out, members=lambda n: n.endswith((".tex", ".pdf", ".bbl")))


def fetch_graveyard() -> None:
    fetch_small(cfg.FREIRE_URL, cfg.RAW_DIR / "freire_NS_masses.html",
                "Freire's table of neutron-star masses from pulsar timing")
    snap = cfg.RAW_DIR / "i4_black_holes_by_light.json"
    if cfg.I4_RESULTS.exists():
        r = json.loads(cfg.I4_RESULTS.read_text())
        w = r["weighing"]
        keep = {"source": "project I4 (35-x-ray-binaries/data/results.json)",
                "snapshot": _now(),
                # Swift J1727.8-1613 has only a lower mass limit in I4 (m1_min_ours).
                "dynamical": [{"name": s["name"], "common_name": s.get("common_name", ""),
                               "m": s.get("m1_ours"), "m_min": s.get("m1_min_ours"),
                               "in_population": s.get("in_population")}
                              for s in w["systems"]],
                "persistent": [{"name": s["name"], "m": s["m_bh"], "type": s["type"],
                                "ref": s["ref"]} for s in w["persistent"]],
                "gaia": [{"name": s["name"], "m": s["m_bh"], "ref": s["ref"]} for s in w["gaia"]]}
        snap.write_text(json.dumps(keep, indent=1))
        record(str(snap.relative_to(cfg.DATA_DIR)),
               {"url": "local: ../35-x-ray-binaries/data/results.json",
                "what": "black holes weighed by light (I4's own mass posteriors)"})
    elif not snap.exists():
        print("  note: project I4 has not been run; the graveyard will show neutron stars "
              "and gravitational-wave black holes only")


def fetch_injections() -> None:
    zenodo_file(cfg.SENS5_RECORD, cfg.INJ5_FILE, cfg.INJ_DIR,
                "LVK O1-O4b cumulative sensitivity estimates (injections, polar spins)", big=True)
    zenodo_file(cfg.SENS5_RECORD, cfg.PSD5_FILE, cfg.INJ_DIR,
                "LVK reference PSDs O1-O4b")
    zenodo_file(cfg.SENS4_RECORD, cfg.INJ4_FILE, cfg.INJ_DIR,
                "LVK O1-O4a cumulative sensitivity estimates (injections, polar spins)", big=True)


def fetch_segments() -> None:
    cfg.SEGMENT_DIR.mkdir(exist_ok=True)
    for run, (dataset, start, end, ifos) in cfg.SEGMENT_DATASETS.items():
        for ifo in ifos:
            url = cfg.GWOSC_SEGMENTS_URL.format(dataset=dataset, ifo=ifo, start=start,
                                                duration=end - start)
            fetch_small(url, cfg.SEGMENT_DIR / f"{run}_{ifo}_DATA.json",
                        f"GWOSC {ifo} data-present segments, {run}")


def fetch_answer() -> None:
    p = zenodo_file(cfg.POP5_RECORD, cfg.AUX4_FILE, cfg.RAW_DIR / "lvk",
                    "GWTC-4.0 population results (3 popsummary files)", big=True)
    out = cfg.LIT_DIR / "gwtc4_aux"
    if not out.exists():
        safe_extract(p, out)


def fetch_pe(workers: int = 3, limit: int | None = None) -> None:
    import events
    import pe_samples

    index = pe_samples.pe_file_index()
    targets = events.pe_targets(index)
    todo = [(n, p) for n, p in targets if not pe_samples.have_event(n)]
    if limit:
        todo = todo[:limit]
    print(f"  posterior samples: {len(targets)} events wanted, {len(todo)} to fetch", flush=True)
    t0, done = time.time(), 0

    def note(name: str) -> None:
        meta = pe_samples.load_meta(name)
        record(f"pe/{name}.npz", {"url": index[name]["url"], "zenodo_record": index[name]["record"],
                                  "file": index[name]["key"], "file_md5": index[name]["md5"],
                                  "label": meta["label"], "samples_md5": meta["samples_md5"],
                                  "bytes": (cfg.PE_DIR / f"{name}.npz").stat().st_size,
                                  "what": f"posterior samples ({meta['label']}), selected columns"})

    def one(name: str) -> str:
        pe_samples.extract_event(name, index[name])
        note(name)
        return name

    man = _manifest()
    for n, _ in targets:                  # entries written before sizes were recorded
        if pe_samples.have_event(n) and "bytes" not in man.get(f"pe/{n}.npz", {}):
            note(n)

    failures = []
    with ThreadPoolExecutor(workers) as pool:
        futs = {pool.submit(one, n): n for n, _ in todo}
        for fut in as_completed(futs):
            n = futs[fut]
            try:
                fut.result()
                done += 1
                el = time.time() - t0
                print(f"  [{done}/{len(todo)}] {n}  ({remote.STATS['bytes'] / 1e9:.2f} GB, "
                      f"{el / 60:.1f} min, {remote.STATS['bytes'] / max(el, 1) / 1e6:.1f} MB/s)",
                      flush=True)
            except Exception as err:  # noqa: BLE001 - keep going, report at the end
                failures.append((n, repr(err)))
                print(f"  FAILED {n}: {err!r}", flush=True)
    if failures:
        print(f"  {len(failures)} events failed; rerun to retry: {[f[0] for f in failures]}")
        raise SystemExit(1)


GROUPS = {"catalog": fetch_catalog, "lvk": fetch_lvk, "papers": fetch_papers,
          "graveyard": fetch_graveyard, "answer": fetch_answer,
          "injections": fetch_injections, "segments": fetch_segments, "pe": fetch_pe}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--only", nargs="+", choices=list(GROUPS), default=list(GROUPS))
    ap.add_argument("--workers", type=int, default=3, help="parallel events for --only pe")
    ap.add_argument("--limit", type=int, default=None, help="fetch at most N events (testing)")
    args = ap.parse_args(argv)
    t0 = time.time()
    for g in args.only:
        print(f"== {g}", flush=True)
        if g == "pe":
            fetch_pe(args.workers, args.limit)
        else:
            GROUPS[g]()
    print(f"done in {(time.time() - t0) / 60:.1f} min; {remote.STATS['requests']} requests, "
          f"{remote.STATS['bytes'] / 1e9:.2f} GB", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
