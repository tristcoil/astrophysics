"""The published JWST luminosity-function points, and how far they sit above the halo model.

``literature/lf_jwst_binned.csv`` holds 326 binned UV luminosity-function points
from 29 papers (README_lf_jwst.md says where each came from). A few rows are
repeats of the same measurement or alternative versions a paper shows for
comparison; ``lf_binned`` drops them and gives every row one central redshift.

``excess_over_halo_model`` asks the "too many, too bright" question in its
simplest form: at a fixed brightness (M_UV ~ -20, where every study has
galaxies), how many times more common are the observed galaxies than the halo
model of ``halo`` predicts when its star-formation efficiency is held at what
z ~ 8 needs?
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402

LIT = C.PROJECT_DIR / "literature"

#: z ranges for the excess summary (the last includes GS-z14-0 and MoM-z14's era)
EXCESS_Z_BINS = ((8.5, 10.5), (10.5, 11.5), (11.5, 13.5), (13.5, 15.5))


def lf_binned():
    """Binned JWST LF points without duplicates, with a central redshift ``zc``."""
    import pandas as pd
    b = pd.read_csv(LIT / "lf_jwst_binned.csv")
    b = b[~b.notes.fillna("").str.startswith("DUPLICATE")]
    # alternative versions a paper shows next to its own result
    b = b[~b.z_label.str.contains("Phi_raw|Case 2|all public analyses", regex=True)]
    zc = b.z_mean.copy()
    zc = zc.fillna((b.z_lo + b.z_hi) / 2)
    for i in zc.index[zc.isna()]:
        m = re.search(r"z\s*[~=]\s*([0-9.]+)", b.at[i, "z_label"])
        zc.at[i] = float(m.group(1)) if m else np.nan
    return b.assign(zc=zc)


def halo_variants():
    """The three halo-model efficiencies of fig12: (eps, sigma_UV, key)."""
    import halo as H
    lf8, _, z8 = H.bouwens21_lf("z~8")
    matched = H.MatchedEfficiency(z8, lf8)
    bursty = H.calibrate_eps(z8, -20.0, float(lf8(np.array([-20.0]))[0]),
                             sigma_uv=H.SIGMA_UV_BURSTY)
    return {"matched": (matched, 0.0), "bursty": (bursty, H.SIGMA_UV_BURSTY), "ceiling": (1.0, 0.0)}


def excess_over_halo_model(muv: float = -20.0, half: float = 0.3, z_bins=EXCESS_Z_BINS) -> dict:
    """phi_observed / phi_model for every published point within ``half`` mag of ``muv``.

    Each point is compared with the model at its own z and M_UV. Upper limits are
    left out. Returns per-bin medians and ranges, for each model variant, and the
    points themselves."""
    import halo as H
    lit = lf_binned()
    sub = lit[(np.abs(lit.muv - muv) <= half) & lit.zc.notna() & lit.limit_type.isna()]
    var = halo_variants()
    pts = []
    for _, r in sub.iterrows():
        row = {"paper": r.paper_key, "z": float(r.zc), "muv": float(r.muv), "phi": float(r.phi)}
        for k, (eps, sig) in var.items():
            row[f"ratio_{k}"] = float(r.phi / H.lf_model([float(r.muv)], float(r.zc), eps, sig)[0])
        pts.append(row)
    bins = []
    for lo, hi in z_bins:
        g = [p for p in pts if lo <= p["z"] < hi]
        if not g:
            continue
        d = {"z_lo": lo, "z_hi": hi, "n_points": len(g), "n_papers": len({p["paper"] for p in g})}
        for k in var:
            r = np.array([p[f"ratio_{k}"] for p in g])
            d[k] = {"median": float(np.median(r)), "min": float(r.min()), "max": float(r.max())}
        bins.append(d)
    return {"muv": muv, "half_width": half, "bins": bins, "points": pts}


#: Bunker et al. (2023) line names, exactly as in literature/gnz11_lines.csv -> ours.
#: C IV is a P Cygni profile in their spectrum (emission plus blueshifted absorption);
#: our single fit of the doublet measures the net, so it is compared with their sum.
BUNKER_MAP = {"Lyman-alpha": "Lya", "NIV] 1486 (G140M)": "NIV]1483,1486",
              "CIV 1548,1550 (emission)": "CIV1548,1550",
              "CIV 1548,1550 (absorption)": "CIV1548,1550",
              "HeII 1640": "HeII1640", "OIII] 1660,1666": "OIII]1661,1666",
              "NIII] 1749-1753 multiplet": "NIII]1750", "CIII] 1907,1909": "CIII]1907,1909",
              "MgII 2795,2802": "MgII2796,2803", "[OII] 3726,3729": "[OII]3726,3729",
              "[NeIII] 3869": "[NeIII]3869", "H-delta": "Hdelta", "H-gamma": "Hgamma",
              "[OIII] 4363": "[OIII]4363"}
#: Lines compared as a net (emission + absorption): no meaningful flux ratio.
BUNKER_NET = ("CIV1548,1550",)


def bunker2023_gnz11_fluxes(extraction: str = "5-pixel") -> dict:
    """GN-z11's grating line fluxes from Bunker et al. (2023) for one extraction width
    ("5-pixel" or "3-pixel"), keyed by our line names: (flux, error) in 1e-20 erg/s/cm2;
    upper limits as (nan, limit). Names must match BUNKER_MAP exactly: a renamed row
    raises instead of silently dropping out of the comparison."""
    import pandas as pd
    t = pd.read_csv(LIT / "gnz11_lines.csv")
    t = t[(t.row_type == "line") & t.disperser.str.contains("grating") &
          t.disperser.str.contains(extraction)]
    missing = sorted(set(BUNKER_MAP) - set(t.line.astype(str).str.strip()))
    if missing:
        raise KeyError(f"Bunker+2023 lines not found in gnz11_lines.csv ({extraction}): {missing}")
    out = {}
    for _, r in t.iterrows():
        key = BUNKER_MAP.get(str(r["line"]).strip())
        if key is None:
            continue
        try:
            f, e = float(r["flux"]) * 10, float(r["flux_err"]) * 10      # 1e-19 -> 1e-20 cgs
        except ValueError:
            m = re.match(r"<\s*([0-9.]+)", str(r["flux"]))
            if not m:
                raise
            f, e = float("nan"), float(m.group(1)) * 10
        if key in out:
            if key not in BUNKER_NET:
                raise KeyError(f"two Bunker+2023 rows for {key} ({extraction})")
            f0, e0 = out[key]
            f, e = f0 + f, float(np.hypot(e0, e))
        out[key] = (f, e)
    return out
