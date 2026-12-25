"""Which mergers we use: the GWOSC catalogue and the LVK's own event lists.

* ``gwosc_catalog()``: all 391 candidates of the cumulative GWOSC list
  (GWTC-1 to GWTC-5.0) with their published medians and 90% intervals.
* The LVK's population event lists: GWTC-3's Table 1 (76 O1-O3 events with
  FAR < 1/yr), the GWTC-4.0 O4a list (84, with the PE label used for each),
  and the GWTC-5.0 lists for O4a (86) and O4b (104).
* ``bbh_events(catalog)``: the binary black holes of a population analysis,
  selected as both papers do: FAR < 1/yr in at least one search, no
  neutron star, GW190814 excluded. That is 69 events for O1-O3 (the same
  69 since GWTC-3), 69 + 84 = 153 for GWTC-4.0 and 69 + 86 + 104 = 259 for
  GWTC-5.0, the papers' counts. The papers state the no-neutron-star rule as
  "both masses above 3 Msun at 99% credibility"; applied literally to the
  public samples it would drop two O1-O3 events the LVK keeps (see config).
"""

from __future__ import annotations

import csv
import json
import re

import numpy as np
import pandas as pd

import config as cfg

GWOSC_PATH = cfg.RAW_DIR / "gwosc_GWTC.json"
POP5_DIR = cfg.LIT_DIR / "gwtc5_pop_release"
POP4_DIR = cfg.LIT_DIR / "gwtc4_pop_release"
POP3_DIR = cfg.LIT_DIR / "gwtc3_pop_release"


def gwosc_catalog() -> pd.DataFrame:
    """One row per candidate, newest version, published values (may be NaN)."""
    ev = json.loads(GWOSC_PATH.read_text())["events"]
    rows = []
    for key, e in ev.items():
        row = {"name": e["commonName"], "key_name": key.rsplit("-v", 1)[0],
               "version": e["version"],
               "catalog": e["catalog.shortName"], "gps": e["GPS"]}
        for k in ("mass_1_source", "mass_2_source", "chirp_mass_source", "chirp_mass",
                  "total_mass_source", "final_mass_source", "luminosity_distance",
                  "redshift", "chi_eff", "network_matched_filter_snr", "far", "p_astro"):
            row[k] = e.get(k)
            if k not in ("far", "p_astro", "network_matched_filter_snr"):
                row[k + "_lower"] = e.get(k + "_lower")
                row[k + "_upper"] = e.get(k + "_upper")
        rows.append(row)
    df = pd.DataFrame(rows).astype({"gps": float})
    for c in df.columns:
        if c not in ("name", "key_name", "catalog", "version"):
            df[c] = pd.to_numeric(df[c], errors="coerce")
    df["run"] = [run_of(g) for g in df["gps"]]
    # GWOSC shows 15 early events by short name (GW150914, GW190521, ...); the PE
    # files and LVK lists use full names. The JSON keys carry them except for the
    # GWTC-1 events, which match our PE files by date. (Rebuilding names from the
    # GPS time fails for 5% of events: names carry the trigger second.)
    known = sorted(p.stem for p in cfg.PE_DIR.glob("GW*.npz"))
    df["full_name"] = [k if "_" in k else (match_name(n, known) or n)
                       for k, n in zip(df.pop("key_name"), df["name"])]
    return df.sort_values("gps").reset_index(drop=True)


def gps_from_name(name: str) -> float:
    """Approximate GPS time from an event name (to the second; enough to find its run)."""
    from datetime import datetime, timezone

    m = re.match(r"GW(\d{2})(\d{2})(\d{2})(?:_(\d{2})(\d{2})(\d{2}))?", name)
    if not m:
        raise ValueError(f"not an event name: {name}")
    y, mo, d, hh, mi, ss = (int(g) if g else 0 for g in m.groups())
    t = datetime(2000 + y, mo, d, hh, mi, ss, tzinfo=timezone.utc)
    leap = 16 if t < datetime(2015, 7, 1, tzinfo=timezone.utc) else \
        17 if t < datetime(2017, 1, 1, tzinfo=timezone.utc) else 18
    return (t - datetime(1980, 1, 6, tzinfo=timezone.utc)).total_seconds() + leap


def run_of(gps: float) -> str:
    for run, (a, b) in cfg.RUNS.items():
        if a <= gps <= b:
            return run
    return "other"


def _lines(path) -> list[str]:
    return [x.strip() for x in path.read_text().splitlines() if x.strip() and not x.startswith("#")]


def lvk_lists() -> dict[str, list[str]]:
    """The LVK population papers' event lists (names as in the PE files)."""
    ev5 = POP5_DIR / "Event_list"
    out = {
        "O4a_bbh_gwtc5": _lines(ev5 / "GWTC4.1_BBH.txt"),
        "O4b_bbh_gwtc5": _lines(ev5 / "GWTC5_BBH.txt"),
        "O4a_full_gwtc5": _lines(ev5 / "GWTC4.1_FullSpectrum.txt"),
        "O4b_full_gwtc5": _lines(ev5 / "GWTC5_FullSpectrum.txt"),
    }
    rows = [r.split(",") for r in _lines(POP4_DIR / "events_list_bbh_only.txt")
            if not r.startswith("event,")]
    out["O4a_bbh_gwtc4"] = [r[0] for r in rows]
    out["O4a_bbh_gwtc4_labels"] = [r[1] for r in rows]
    out["O1O3_far1_gwtc3"] = [r["Event name"] for r in gwtc3_table1()]
    return out


def gwtc3_table1() -> list[dict]:
    return list(csv.DictReader(open(POP3_DIR / "table_data" / "gwtc-3_pop_events_table_1.csv")))


def match_name(short: str, candidates: list[str]) -> str | None:
    """'GW190412' or 'GW190412_053044' -> the full name in ``candidates``."""
    if short in candidates:
        return short
    hits = [c for c in candidates if c.startswith(short + "_")]
    if len(hits) == 1:
        return hits[0]
    if re.fullmatch(r"GW\d{6}", short):
        hits = [c for c in candidates if c[:8] == short]
        if len(hits) == 1:
            return hits[0]
    return None


def pe_targets(index: dict) -> list[tuple[str, int]]:
    """(event, priority) pairs to fetch: BBH candidates first, others after."""
    lists = lvk_lists()
    names = list(index)
    o13 = [match_name(n, names) for n in lists["O1O3_far1_gwtc3"]]
    o13 = [n for n in o13 if n is not None]
    o4 = lists["O4a_bbh_gwtc5"] + lists["O4b_bbh_gwtc5"]
    extra = [n for n in lists["O4a_full_gwtc5"] + lists["O4b_full_gwtc5"] if n not in o4]
    out, seen = [], set()
    for pri, group in ((0, o13 + o4), (1, extra)):
        for n in group:
            if n in index and n not in seen:
                out.append((n, pri))
                seen.add(n)
    return out


def bbh_events(catalog: str = "GWTC-5.0") -> tuple[list[str], dict]:
    """The BBH sample of a population analysis, plus a record of each cut.

    O1-O3: GWTC-3's Table 1 (FAR < 1/yr) minus ``config.O1O3_NOT_BBH``
    (69 events). O4: the LVK's published BBH lists. The report also applies
    the papers' stated 99%-credibility rule (m2's 1% quantile >= 3 Msun) to the
    very samples we use, to show where it and the LVK's lists disagree.
    """
    import pe_samples

    lists = lvk_lists()
    index = pe_samples.pe_file_index()
    names = list(index)
    table1 = lists["O1O3_far1_gwtc3"]
    o13 = []
    report = {"o1o3_table1": len(table1), "o1o3_not_bbh": sorted(cfg.O1O3_NOT_BBH)}
    for short in table1:
        full = match_name(short, names)
        if short in cfg.O1O3_NOT_BBH or (full is not None and full in cfg.O1O3_NOT_BBH):
            continue
        if full is None:
            raise FileNotFoundError(f"no PE file for the O1-O3 BBH {short}")
        o13.append(full)
    report["o1o3_bbh"] = len(o13)
    if catalog == "GWTC-4.0":
        o4 = lists["O4a_bbh_gwtc4"]
    elif catalog == "GWTC-5.0":
        o4 = lists["O4a_bbh_gwtc5"] + lists["O4b_bbh_gwtc5"]
    else:
        raise ValueError(catalog)
    report["o4_bbh"] = len(o4)
    events = o13 + o4
    missing = [n for n in events if not pe_samples.have_event(n)]
    if missing:
        raise FileNotFoundError(f"{len(missing)} events lack samples (run fetch_data.py), "
                                f"e.g. {missing[:3]}")
    strict = {}
    for n in events:
        q1 = float(np.quantile(pe_samples.load_event(n)["mass_2_source"],
                               cfg.BBH_M_MIN_QUANTILE))
        if q1 < cfg.BBH_M_MIN:
            strict[n] = round(q1, 3)
    report["kept_although_m2_q01_below_3"] = strict
    report["n_bbh"] = len(events)
    return events, report
