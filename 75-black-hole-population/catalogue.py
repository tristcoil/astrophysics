"""Event-level tables: every merger's masses, spins and distance; the objects weighed by light.

* ``gw_catalogue()``: the GWOSC cumulative list (391 candidates; 282 with
  published source-frame masses), published medians and 90% intervals, with
  flags for the LVK population samples (GWTC-4.0: 153 BBHs, GWTC-5.0: 259).
* ``pe_summary()``: the same quantities recomputed from the posterior samples
  we downloaded (our analysis uses these), plus probabilities that each
  component sits in the lower gap (2.5-5 Msun) or the pair-instability gap
  (50-130 Msun). Cached as ``data/event_summary.csv``.
* ``neutron_stars()``: pulsar-timing masses from Paulo Freire's table (part 1:
  systems with individual neutron-star masses; red entries only), parsed as
  in project I4.
* ``em_black_holes()``: black holes weighed by light, from project I4's own
  fits (X-ray binaries with dynamical masses, persistent high-mass X-ray
  binaries, Gaia BH1-3).
"""

from __future__ import annotations

import html
import json
import re

import numpy as np
import pandas as pd

import config as cfg
import events as ev_mod
import pe_samples

SUMMARY_PATH = cfg.DATA_DIR / "event_summary.csv"
FREIRE_PATH = cfg.RAW_DIR / "freire_NS_masses.html"
I4_SNAPSHOT = cfg.RAW_DIR / "i4_black_holes_by_light.json"

QUANTITIES = {
    "m1": "mass_1_source", "m2": "mass_2_source", "mc": "chirp_mass_source",
    "q": "mass_ratio", "mtot": "total_mass_source", "mf": "final_mass_source",
    "chi_eff": "chi_eff", "chi_p": "chi_p", "a1": "a_1", "a2": "a_2",
    "dl": "luminosity_distance", "z": "redshift", "snr": "network_matched_filter_snr",
}


def population_sets() -> dict[str, set[str]]:
    out = {}
    for cat in ("GWTC-4.0", "GWTC-5.0"):
        try:
            names, _ = ev_mod.bbh_events(cat)
        except FileNotFoundError:
            names = []
        out[cat] = set(names)
    return out


def gw_catalogue() -> pd.DataFrame:
    """GWOSC events with published masses (p_astro >= 0.5 or not listed)."""
    df = ev_mod.gwosc_catalog()
    df = df[df["mass_1_source"].notna() & df["mass_2_source"].notna()].copy()
    df = df[(df["p_astro"].isna()) | (df["p_astro"] >= 0.5)]
    sets = population_sets()
    df["in_gwtc4_bbh"] = df["full_name"].isin(sets["GWTC-4.0"])
    df["in_gwtc5_bbh"] = df["full_name"].isin(sets["GWTC-5.0"])
    df["has_pe"] = [pe_samples.have_event(n) for n in df["full_name"]]
    return df.reset_index(drop=True)


def _stats(x: np.ndarray) -> tuple[float, float, float]:
    x = x[np.isfinite(x)]
    if x.size == 0:
        return (np.nan, np.nan, np.nan)
    return tuple(float(v) for v in np.percentile(x, [50, 5, 95]))


def pe_summary(force: bool = False) -> pd.DataFrame:
    """One row per downloaded event, from its posterior samples (default PE prior)."""
    if SUMMARY_PATH.exists() and not force:
        return pd.read_csv(SUMMARY_PATH)
    gw = ev_mod.gwosc_catalog().set_index("full_name")
    sets = population_sets()
    rows = []
    for path in sorted(cfg.PE_DIR.glob("GW*.npz")):
        name = path.stem
        d = pe_samples.load_event(name)
        meta = pe_samples.load_meta(name)
        if "final_mass_source" not in d and "final_mass_source_non_evolved" in d:
            d["final_mass_source"] = d["final_mass_source_non_evolved"]
        row = {"name": name, "gwosc_name": gw.loc[name, "name"] if name in gw.index else name,
               "catalog": meta["catalog"], "label": meta["label"],
               "n_samples": meta["n_samples"],
               "run": ev_mod.run_of(float(gw.loc[name, "gps"]) if name in gw.index
                                     else ev_mod.gps_from_name(name)),
               "far": float(gw.loc[name, "far"]) if name in gw.index else np.nan,
               "in_gwtc4_bbh": name in sets["GWTC-4.0"], "in_gwtc5_bbh": name in sets["GWTC-5.0"]}
        for short, col in QUANTITIES.items():
            med, lo, hi = _stats(d[col]) if col in d else (np.nan,) * 3
            row[short], row[short + "_p05"], row[short + "_p95"] = med, lo, hi
        m1, m2 = d["mass_1_source"], d["mass_2_source"]
        lo_gap, pi_gap = cfg.LOWER_GAP, cfg.PISN_GAP
        row.update({
            "m2_q01": float(np.quantile(m2, 0.01)),
            "p_m2_below_3": float(np.mean(m2 < 3.0)),
            "p_m1_lower_gap": float(np.mean((m1 > lo_gap[0]) & (m1 < lo_gap[1]))),
            "p_m2_lower_gap": float(np.mean((m2 > lo_gap[0]) & (m2 < lo_gap[1]))),
            "p_m1_pisn_gap": float(np.mean((m1 > pi_gap[0]) & (m1 < pi_gap[1]))),
            "p_m2_pisn_gap": float(np.mean((m2 > pi_gap[0]) & (m2 < pi_gap[1]))),
            "p_m1_above_gap": float(np.mean(m1 > pi_gap[1])),
            "p_chi_eff_negative": float(np.mean(d["chi_eff"] < 0)),
        })
        rows.append(row)
    df = pd.DataFrame(rows).sort_values("name").reset_index(drop=True)
    df.to_csv(SUMMARY_PATH, index=False, float_format="%.6g")
    return df


# ---------------------------------------------------------------------------
# Weighed by light
# ---------------------------------------------------------------------------

_MASS = re.compile(r"^\s*(?P<v>\d+\.\d+)\+?\((?P<a>[^)]*)\)")


def parse_freire_value(text: str):
    """'1.4380(+12/-11)' -> (1.4380, 0.0012, 0.0011); '2.01(4)' -> (2.01, 0.04, 0.04).

    The digits in brackets are the uncertainty in the last digits (as in I4)."""
    text = html.unescape(text).replace("−", "-").replace("–", "-").replace(" ", "")
    m = _MASS.match(text)
    if not m:
        return None
    v, a = m.group("v"), m.group("a")
    scale = 10.0 ** -len(v.split(".")[1])
    if "/" in a:
        up, down = a.split("/")
        return float(v), abs(float(up)) * scale, abs(float(down)) * scale
    return float(v), float(a) * scale, float(a) * scale


def neutron_stars() -> pd.DataFrame:
    """Neutron stars with precise masses from pulsar timing (Freire's part 1, red = NS)."""
    s = FREIRE_PATH.read_text(encoding="utf-8", errors="replace")
    start = s.find('name="part1"')
    end = s.find('name="part2"', start)
    if start < 0 or end < 0:
        raise RuntimeError("Freire's page layout changed: part1/part2 anchors not found")
    rows = []
    for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", s[start:end], re.S):
        cells = re.findall(r"<td[^>]*>(.*?)</td>", tr, re.S)
        if len(cells) < 8:
            continue
        name = html.unescape(re.sub(r"<[^>]+>", "", cells[0])).strip()
        if not re.match(r"^[JB]\d{4}", name):
            continue
        for role, cell in (("pulsar", cells[6]), ("companion", cells[7])):
            reds = re.findall(r'<font color="?#?ff0000"?>(.*?)</font>', cell, re.I | re.S)
            vals = [v for v in (parse_freire_value(r) for r in reds) if v is not None]
            if vals:
                v, up, down = vals[-1]
                rows.append({"name": name + ("" if role == "pulsar" else " companion"),
                             "role": role, "m": v, "plus": up, "minus": down})
    return pd.DataFrame(rows)


def em_black_holes() -> pd.DataFrame:
    """Black holes weighed by light (project I4's posteriors): median and 90% interval."""
    if not I4_SNAPSHOT.exists():
        return pd.DataFrame(columns=["name", "kind", "m", "p05", "p95", "lower_limit"])
    d = json.loads(I4_SNAPSHOT.read_text())
    rows = []
    for s in d["dynamical"]:
        label = s["common_name"] or s["name"]
        if s["m"]:
            rows.append({"name": label, "kind": "X-ray binary (dynamical)", "m": s["m"]["median"],
                         "p05": s["m"]["p05"], "p95": s["m"]["p95"], "lower_limit": False})
        elif s.get("m_min"):
            mm = s["m_min"]
            val = mm["median"] if isinstance(mm, dict) else float(mm)
            rows.append({"name": label, "kind": "X-ray binary (dynamical)", "m": val,
                         "p05": val, "p95": np.nan, "lower_limit": True})
    for s in d["persistent"]:
        rows.append({"name": s["name"], "kind": "high-mass X-ray binary", "m": s["m"]["median"],
                     "p05": s["m"]["p05"], "p95": s["m"]["p95"], "lower_limit": False})
    for s in d["gaia"]:
        rows.append({"name": s["name"], "kind": "Gaia astrometric binary", "m": s["m"]["median"],
                     "p05": s["m"]["p05"], "p95": s["m"]["p95"], "lower_limit": False})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    cat = gw_catalogue()
    print(f"GWOSC events with masses (p_astro >= 0.5 or unlisted): {len(cat)}; "
          f"GWTC-4.0 BBH {int(cat['in_gwtc4_bbh'].sum())}, GWTC-5.0 BBH "
          f"{int(cat['in_gwtc5_bbh'].sum())}")
    ns = neutron_stars()
    bh = em_black_holes()
    print(f"neutron stars from pulsar timing: {len(ns)}; black holes weighed by light: {len(bh)}")
    s = pe_summary(force=True)
    print(f"PE summary: {len(s)} events")
    cols = ["name", "m1", "m1_p05", "m1_p95", "m2", "m2_p05", "m2_p95", "p_m1_pisn_gap",
            "p_m2_pisn_gap", "p_m1_above_gap"]
    print(s.sort_values("m1", ascending=False)[cols].head(8).round(2).to_string(index=False))
    cols = ["name", "m1", "m2", "m2_p05", "p_m1_lower_gap", "p_m2_lower_gap", "in_gwtc5_bbh"]
    print(s[(s["p_m1_lower_gap"] > 0.05) | (s["p_m2_lower_gap"] > 0.05)][cols].round(3)
          .to_string(index=False))
