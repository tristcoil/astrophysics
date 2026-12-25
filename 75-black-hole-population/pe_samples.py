"""Posterior samples of every merger, read straight out of the LVK releases.

Each LVK parameter-estimation (PE) file is an HDF5 file of 50 MB to 6.6 GB
holding several analyses of one event (one per waveform model) plus PSDs,
calibration envelopes, sky maps and configuration. We need one table from
it: the posterior samples of one chosen analysis. That table is stored
contiguously and uncompressed (in all four releases used here), so we:

1. open the remote file through ``remote.RemoteFile``, letting h5py read only
   the metadata it needs (a few 256 kB blocks);
2. ask h5py where the chosen ``posterior_samples`` dataset's bytes start and
   how long they are, and fetch exactly those bytes in one ranged read;
3. decode them with the dataset's own compound dtype, check the decode
   against rows h5py reads itself, and keep the columns listed in
   ``config.PE_COLUMNS``.

That is 9-50 MB per event instead of the whole file (~90 GB for all of them).
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import numpy as np

import config as cfg
import remote

EVENT_RE = re.compile(r"(GW\d{6}_\d{6})")


def zenodo_record(record_id: str) -> dict:
    """The record's metadata (file names, sizes, checksums, links), cached."""
    path = cfg.RAW_DIR / f"zenodo_{record_id}.json"
    if not path.exists():
        path.write_bytes(remote.get(cfg.ZENODO_API + record_id))
    return json.loads(path.read_text())


def zenodo_files(record_id: str) -> dict[str, dict]:
    rec = zenodo_record(record_id)
    return {f["key"]: {"url": f["links"]["self"], "size": int(f["size"]),
                       "md5": f["checksum"].split(":", 1)[1], "record": record_id}
            for f in rec["files"]}


def pe_file_index() -> dict[str, dict]:
    """event name -> PE file (catalogue, url, size, md5) across the four releases.

    GWTC-2.1/3 ship two files per event; we use the cosmologically reweighted
    one (``*_mixed_cosmo.h5``), whose distance prior is uniform in comoving
    volume and source-frame time like the O4 runs'.
    """
    index: dict[str, dict] = {}
    for catalog, records in cfg.PE_RECORDS.items():
        for rec in records:
            for key, meta in zenodo_files(rec).items():
                m = EVENT_RE.search(key)
                if not m:
                    continue
                if catalog in ("GWTC-2.1", "GWTC-3") and not key.endswith("_mixed_cosmo.h5"):
                    continue
                if not (key.endswith(".h5") or key.endswith(".hdf5")):
                    continue
                index[m.group(1)] = {"catalog": catalog, "key": key, **meta}
    return index


def _match_label(want: str, labels: list[str]) -> str | None:
    """``want`` itself, else the same analysis under another release prefix.

    Labels read "C00:Mixed", "C01:Mixed", ...: the prefix numbers the data
    release. A few O4b files carry only C01 analyses (e.g. GW240925_005809),
    so "C00:Mixed" must also find "C01:Mixed" (latest prefix wins)."""
    if want in labels:
        return want
    suffix = want.split(":", 1)[-1]
    hits = sorted(lab for lab in labels if lab.split(":", 1)[-1] == suffix)
    return hits[-1] if hits else None


def choose_label(event: str, catalog: str, labels: list[str]) -> str:
    """The analysis whose samples we use, following GWTC-5.0 App. A.1."""
    if event in cfg.PE_LABEL_OVERRIDE:
        hit = _match_label(cfg.PE_LABEL_OVERRIDE[event], labels)
        if hit:
            return hit
    for lab in cfg.PE_LABEL_PRIORITY[catalog]:
        hit = _match_label(lab, labels)
        if hit:
            return hit
    # Neutron-star events lack "Mixed" BBH runs; prefer a precessing phenom run.
    for pat in ("IMRPhenomXPHM", "IMRPhenomNSBH", "NRTidal:HighSpin", "IMRPhenom", ""):
        for lab in labels:
            if pat in lab:
                return lab
    raise KeyError(f"{event}: no usable analysis among {labels}")


def _string(ds) -> str:
    try:
        v = ds[()]
        v = v[0] if np.ndim(v) else v
        return v.decode() if isinstance(v, bytes) else str(v)
    except Exception:  # noqa: BLE001 - metadata is optional
        return ""


def extract_event(event: str, info: dict, force: bool = False) -> Path:
    """Fetch one event's chosen posterior samples into data/pe/<event>.npz."""
    import h5py

    out = cfg.PE_DIR / f"{event}.npz"
    meta_path = cfg.PE_DIR / f"{event}.json"
    if out.exists() and meta_path.exists() and not force:
        return out
    rf = remote.RemoteFile(info["url"], info["size"], block=1 << 18)
    with h5py.File(rf, "r") as f:
        labels = [k for k in f if isinstance(f[k], h5py.Group) and "posterior_samples" in f[k]]
        label = choose_label(event, info["catalog"], labels)
        g = f[label]
        ds = g["posterior_samples"]
        offset, nbytes = ds.id.get_offset(), ds.id.get_storage_size()
        if offset is not None and ds.compression is None and ds.chunks is None \
                and nbytes == ds.shape[0] * ds.dtype.itemsize:
            raw = remote.get_range_parallel(info["url"], offset, nbytes)
            arr = np.frombuffer(raw, dtype=ds.dtype)
            # The decode must reproduce what h5py itself reads.
            for sl in (slice(0, 3), slice(ds.shape[0] - 3, ds.shape[0])):
                ref = ds[sl]
                for name in ds.dtype.names:
                    if ds.dtype[name].kind == "f" and not np.array_equal(
                            arr[name][sl], ref[name], equal_nan=True):
                        raise IOError(f"{event}: raw decode disagrees with h5py in {name}")
            digest = hashlib.md5(raw).hexdigest()
            how = "one byte range"
        else:  # chunked/compressed: prefetch the chunks' byte span, h5py decodes
            n_chunks = ds.id.get_num_chunks()
            spans = [ds.id.get_chunk_info(i) for i in range(n_chunks)]
            lo = min(c.byte_offset for c in spans)
            hi = max(c.byte_offset + c.size for c in spans)
            stored = sum(c.size for c in spans)
            if hi - lo < 1.5 * stored + (4 << 20):   # chunks sit (nearly) together
                rf.preload(lo, hi)
            arr = ds[...]
            digest = hashlib.md5(arr.tobytes()).hexdigest()
            how = f"h5py chunks ({n_chunks}, {ds.compression})"
            nbytes = stored
        meta = {
            "event": event, "catalog": info["catalog"], "file": info["key"],
            "record": info["record"], "file_md5": info["md5"], "label": label,
            "labels_available": labels, "n_samples": int(ds.shape[0]),
            "n_fields": len(ds.dtype.names), "bytes": int(nbytes), "samples_md5": digest,
            "read": how, "cosmology": "", "prior_dict": "", "approximant": "",
        }
        for path_ in ("config_file/config/cosmology", "meta_data/meta_data/cosmology",
                      "meta_data/other/command_line_args/cosmology"):
            if path_ in g:
                meta["cosmology"] = _string(g[path_])
                break
        if "config_file/config/prior-dict" in g:
            meta["prior_dict"] = _string(g["config_file/config/prior-dict"])
        if "approximant" in g:
            meta["approximant"] = _string(g["approximant"])
    cols = {c: np.asarray(arr[c], dtype=np.float64) for c in cfg.PE_COLUMNS
            if c in arr.dtype.names}
    meta["columns"] = sorted(cols)
    np.savez_compressed(out, **cols)
    meta_path.write_text(json.dumps(meta, indent=1))
    return out


def load_event(event: str) -> dict[str, np.ndarray]:
    """Posterior samples of one event, with derived columns filled in."""
    with np.load(cfg.PE_DIR / f"{event}.npz") as z:
        d = {k: z[k] for k in z.files}
    if "mass_ratio" not in d:
        d["mass_ratio"] = d["mass_2_source"] / d["mass_1_source"]
    if "cos_tilt_1" not in d and "tilt_1" in d:
        d["cos_tilt_1"], d["cos_tilt_2"] = np.cos(d["tilt_1"]), np.cos(d["tilt_2"])
    if "chirp_mass_source" not in d:
        m1, m2 = d["mass_1_source"], d["mass_2_source"]
        d["chirp_mass_source"] = (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2
    if "chi_eff" not in d:
        q = d["mass_ratio"]
        d["chi_eff"] = (d["a_1"] * d["cos_tilt_1"] + q * d["a_2"] * d["cos_tilt_2"]) / (1 + q)
    return d


def load_meta(event: str) -> dict:
    return json.loads((cfg.PE_DIR / f"{event}.json").read_text())


def have_event(event: str) -> bool:
    return (cfg.PE_DIR / f"{event}.npz").exists() and (cfg.PE_DIR / f"{event}.json").exists()
