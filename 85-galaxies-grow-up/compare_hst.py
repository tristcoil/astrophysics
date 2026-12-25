"""The same galaxies seen by Hubble and by JWST.

Two questions. Were Hubble's sizes right? (Same galaxies, nearly the same wavelength: F160W
against F150W, through the same fitting code.) And what did Hubble not see at all?
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import catalogs as K  # noqa: E402
import hubble as H  # noqa: E402
import mosaics as M  # noqa: E402
import restframe as F  # noqa: E402

FAINT = 25.5                    # F150W magnitude beyond which Hubble's catalogue starts to miss galaxies


def spread(v) -> tuple[float, float]:
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    m = float(np.median(v))
    return m, float(1.4826 * np.median(np.abs(v - m)))


def pairs() -> pd.DataFrame:
    """Galaxies with a good fit in both telescopes' 1.5-micron images."""
    h = pd.read_csv(C.DERIVED_DIR / "fits_F160W.csv", float_precision="round_trip").set_index("id")
    h = h[(h.status == "ok") & ((h.flag.fillna(99).astype(int) & F.BAD) == 0) & (h.touch < F.TOUCH_MAX)]
    j = F.ours("F150W")
    j = j[j.good]
    t = h[["re", "re_err", "n", "q", "mag", "rff", "snr"]].add_suffix("_hst").join(
        j[["lre", "err", "n", "q", "mag", "rff", "snr"]].add_suffix("_jwst"), how="inner")
    t["re_jwst"] = 10 ** t.lre_jwst
    s = K.sample(9.0).set_index("id")
    return t.join(s[["z", "logm", "quiescent"]], how="left").reset_index()


def size_check(t: pd.DataFrame) -> pd.DataFrame:
    """Hubble minus JWST in log size, log n, q and magnitude, by magnitude."""
    rows = []
    for lo, hi in ((18, 22), (22, 23), (23, 24), (24, 25)):
        k = t[(t.mag_jwst >= lo) & (t.mag_jwst < hi)]
        a, b = spread(np.log10(k.re_hst / k.re_jwst)), spread(np.log10(k.n_hst / k.n_jwst))
        c, d = spread(k.q_hst - k.q_jwst), spread(k.mag_hst - k.mag_jwst)
        rows.append({"mag_lo": lo, "mag_hi": hi, "n": len(k), "dlogre": a[0], "s_logre": a[1], "dlogn": b[0],
                     "s_logn": b[1], "dq": c[0], "s_q": c[1], "dmag": d[0], "s_mag": d[1]})
    return pd.DataFrame(rows)


def missed(mmin: float = 10.0) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Massive galaxies absent from Hubble's H-band catalogue (3D-HST, 1.25 + 1.4 + 1.6 micron
    detection). Returns the galaxies and the share by redshift.

    About 3% of bright galaxies have no counterpart either, because the two catalogues split
    blends differently. A galaxy counts as missed only if it is also faint for JWST at 1.5
    micron."""
    d, h = K.ceers(), K.hst3d()
    off = K.astrometric_offset(d, h)
    s = K.sample(mmin, 0.5, 8.0)
    i, _ = K.match(s.ra, s.dec, h.ra, h.dec, 4.0, shift=-off)
    s = s[i >= 0]                                             # inside Hubble's field
    im = M.mosaic("F150W").data                               # and inside JWST's 1.5-micron image
    s = s[[im[int(round(y)), int(round(x))] != 0 for x, y in zip(s.x, s.y)]]
    m15 = s.mag_f150w.fillna(99.0)                            # no flux at all counts as faint
    lost = ~(s.hst_phot_id > 0) & (m15 > FAINT)
    s = s.assign(missed=lost)
    rows = []
    for lo, hi in ((0.5, 1), (1, 2), (2, 3), (3, 4), (4, 8)):
        k = s[(s.z >= lo) & (s.z < hi)]
        n, m = len(k), int(k.missed.sum())
        # 68% interval of a binomial fraction (Beta quantiles, flat prior)
        from scipy.stats import beta
        rows.append({"z_lo": lo, "z_hi": hi, "n": n, "missed": m, "share": m / max(n, 1),
                     "lo": beta.ppf(0.16, m + 1, n - m + 1), "hi": beta.ppf(0.84, m + 1, n - m + 1),
                     "unmatched": int((~(k.hst_phot_id > 0)).sum())})
    return s[s.missed], pd.DataFrame(rows)


def fetch_missed(n: int = 14) -> pd.DataFrame:
    """Hubble's view of the brightest missed galaxies (brightest at 4.4 micron)."""
    m, _ = missed()
    m = m[(m.z > 2.5)].sort_values("mag_f444w").head(n).assign(kind="galaxy")
    H.cut_stamps(m[["id", "ra", "dec", "kind"]], "F160W", "f160w_missed")
    return m


if __name__ == "__main__":
    g, t = missed()
    print(t.round(3).to_string())
    print(g[["id", "z", "z_type", "logm", "av", "mag_f150w", "mag_f444w"]].sort_values("mag_f444w").head(16).round(2).to_string())
    fetch_missed()
    if (C.DERIVED_DIR / "fits_F150W.csv").exists():
        p = pairs()
        print(len(p), "pairs")
        print(size_check(p).round(3).to_string())
