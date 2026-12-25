"""Named objects whose spectra J8 shows, and fetching those spectra.

Three sources of targets:

1. JADES DR4's own spectroscopic sample at z > 9.4 with a robust redshift
   (flags A/B/C), including the galaxies the JADES papers named (GS-z14-0,
   GN-z11, ...). Their DR4 x1d spectra come from MAST.
2. Galaxies confirmed outside the JADES fields (MoM-z14, the UNCOVER and GLASS
   galaxies, ...) from ``literature/spectroscopic_z_gt_9p5.csv``.
3. Contaminants that teach something: the z = 4.9 galaxy once taken for z = 16
   (CEERS-93316) and spectroscopically confirmed brown dwarfs
   (``literature/key_objects.csv``, ``literature/brown_dwarfs_jwst_fields.csv``).

Every target is also looked up in the DAWN JWST Archive, which re-reduces all
public NIRSpec data with one pipeline (msaexp): a second, independent reduction
of the JADES spectra, and the only route to the others. Each DJA query answer is
saved, so the selection of files is reproducible offline.
"""

from __future__ import annotations

import csv
import io
import json
import re
import sys
import time
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402
import remote as R  # noqa: E402

DR4_DISPERSERS = {"prism": "clear-prism", "g140m": "f070lp-g140m", "g235m": "f170lp-g235m",
                  "g395m": "f290lp-g395m", "g395h": "f290lp-g395h"}
#: Targets whose medium-resolution grating spectra are fetched too (emission lines).
GRATING_TARGETS = ("GN-z11", "GS-z14-0", "MoM-z14", "GS-z13-1-LA", "GS-z12-0", "CEERS-93316")
SPEC_DIR = C.RAW_DIR / "spectra"


def _slug(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_").lower()


# --- JADES DR4 -----------------------------------------------------------------------------

def dr4_rows() -> list[dict]:
    """Obs_info rows of both DR4 catalogues (strings stripped)."""
    from astropy.io import fits
    rows = []
    for field in C.FIELDS:
        path = C.RAW_DIR / "dr4" / Path(C.dr4_catalog_url(field)).name
        with fits.open(path, memmap=False) as f:
            d = f["Obs_info"].data
            names = d.columns.names
            for rec in d:
                r = {n: (rec[n].strip() if isinstance(rec[n], str) else rec[n]) for n in names}
                r["field"] = field
                rows.append(r)
    return rows


def dr4_highz(zmin: float = 9.4) -> list[dict]:
    return [r for r in dr4_rows() if r["z_Spec_flag"] in ("A", "B", "C")
            and np.isfinite(r["z_Spec"]) and r["z_Spec"] >= zmin]


# --- Target list -----------------------------------------------------------------------------

def _read_csv(name: str) -> list[dict]:
    path = C.LIT_DIR / name
    if not path.exists():
        return []
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _float(x) -> float:
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def load_targets() -> list[dict]:
    """Every object whose spectra we want, merged by position (0.3")."""
    out: list[dict] = []

    def add(t: dict) -> None:
        for o in out:
            dra = (o["ra"] - t["ra"]) * np.cos(np.radians(t["dec"])) * 3600
            if np.hypot(dra, (o["dec"] - t["dec"]) * 3600) < 0.3:
                for k, v in t.items():
                    if o.get(k) in (None, "", "nan") or (isinstance(o.get(k), float)
                                                        and not np.isfinite(o[k])):
                        o[k] = v
                o.setdefault("origins", []).append(t["origin"])
                return
        t.setdefault("origins", [t["origin"]])
        out.append(t)

    for r in sorted(dr4_highz(), key=lambda r: -r["z_Spec"]):
        name = r["z_paper_name"] or f"JADES-{r['Unique_ID']}"
        add({"key": _slug(name), "name": name, "ra": float(r["RA_TARG"]),
             "dec": float(r["DEC_TARG"]), "z_lit": float(r["z_Spec"]),
             "kind": "galaxy", "field": r["field"], "origin": "JADES DR4"})
    for r in _read_csv("spectroscopic_z_gt_9p5.csv"):
        ra, dec = _float(r.get("ra_deg")), _float(r.get("dec_deg"))
        if not (np.isfinite(ra) and np.isfinite(dec)):
            continue
        add({"key": _slug(r["name"]), "name": r["name"], "ra": ra, "dec": dec,
             "z_lit": _float(r.get("z_spec")), "kind": "galaxy",
             "field": r.get("field", ""), "origin": "literature"})
    for r in _read_csv("special_objects.csv"):
        add({"key": _slug(r["name"]), "name": r["name"], "ra": _float(r["ra_deg"]),
             "dec": _float(r["dec_deg"]), "z_lit": _float(r.get("z_spec")),
             "kind": r.get("kind", "interloper"), "field": r.get("field", ""),
             "origin": "literature"})
    for r in _read_csv("brown_dwarfs_jwst_fields.csv"):
        ra, dec = _float(r.get("ra_deg")), _float(r.get("dec_deg"))
        if np.isfinite(ra) and np.isfinite(dec):
            add({"key": _slug(r["name"]), "name": r["name"], "ra": ra, "dec": dec,
                 "z_lit": 0.0, "kind": "brown dwarf", "field": r.get("field", ""),
                 "origin": "literature"})
    return out


# --- Fetching ---------------------------------------------------------------------------------

def _download(url: str, dest: Path, **extra) -> Path | None:
    if dest.exists():
        return dest
    try:
        body = R.http_get(url)
    except Exception as err:  # noqa: BLE001 - recorded and skipped
        print(f"    failed {url}: {err!r}", flush=True)
        return None
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    tmp.write_bytes(body)
    tmp.replace(dest)
    R.record(dest, url, **extra)
    return dest


def fetch_dr4_spectra(zmin: float = 9.4) -> None:
    for r in dr4_highz(zmin):
        name = r["z_paper_name"] or r["Unique_ID"]
        wanted = ["prism"]
        if any(name == g or name.endswith(g) for g in GRATING_TARGETS):
            wanted += ["g140m", "g235m", "g395m", "g395h"]
        for disp in wanted:
            texp = r.get(f"tExp_{'PRISM' if disp == 'prism' else disp.upper()}", 0)
            if not (np.isfinite(texp) and texp > 0):
                continue
            url = C.dr4_spectrum_url(r["field"], r["TIER"].replace(f"{r['field']}-", ""),
                                     r["NIRSpec_ID"], DR4_DISPERSERS[disp])
            dest = SPEC_DIR / "dr4" / Path(url).name
            if _download(url, dest, target=name, dr4_unique_id=r["Unique_ID"]):
                print(f"  DR4 {name:>14} {disp:6s} {dest.name}", flush=True)


def dja_query(t: dict) -> list[dict]:
    """DJA's spectra within C.DJA_RADIUS_ARCSEC of a target (answer cached)."""
    dest = SPEC_DIR / "dja" / "queries" / f"{t['key']}.csv"
    url = (f"{C.DJA_API}/nirspec_extractions?coords={t['ra']:.7f},{t['dec']:.7f}"
           f"&size={C.DJA_RADIUS_ARCSEC}&output=csv")
    if not dest.exists():
        body = R.http_get(url, timeout=180)
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(body)
        R.record(dest, url, target=t["name"])
        time.sleep(1.0)
    text = dest.read_text()
    if not text.startswith("root"):
        return []
    return list(csv.DictReader(io.StringIO(text)))


def fetch_dja_spectra(targets: list[dict]) -> None:
    for t in targets:
        rows = dja_query(t)
        gratings = t["name"] in GRATING_TARGETS or any(t["name"].endswith(g) for g in GRATING_TARGETS)
        for row in rows:
            g = row["grating"].lower()
            if not (g.startswith("prism") or gratings):
                continue
            url = f"{C.DJA_SPECTRA}/{row['root']}/{row['file']}"
            dest = SPEC_DIR / "dja" / row["file"]
            if _download(url, dest, target=t["name"], dja_z=row.get("z", ""),
                         dja_grade=row.get("grade", "")):
                print(f"  DJA {t['name']:>14} {row['file']}", flush=True)


def fetch_all_spectra() -> None:
    fetch_dr4_spectra()
    targets = load_targets()
    (C.DERIVED_DIR / "targets.json").write_text(json.dumps(targets, indent=1, default=float))
    print(f"  {len(targets)} targets", flush=True)
    fetch_dja_spectra(targets)
