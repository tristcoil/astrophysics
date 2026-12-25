"""The share of disc galaxies with a bar, from z = 0.5 to 4.

The finder (bars.py) misses some bars and rings for some galaxies that have none, and both
happen at a rate that changes with distance. Two experiments deal with that.

1. The control sample. The massive discs of z = 0.75-1.5 are moved to z = 1.75, 2.5 and 3.5,
   dimmed and searched again (bar_tests.py), once at their own size and once shrunk to the
   size discs had then. That gives the share the finder *would* report if discs had never
   changed, or if they had only been smaller. Only the ratio

       observed share / share expected from the control

   says something about the galaxies. It needs nobody's opinion of what a bar is.

2. The volunteers. Galaxy Zoo's verdicts tell how many of the bars that people see are found
   and how often the finder rings for a galaxy they call unbarred. That sets the absolute
   scale near z = 1.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import beta  # noqa: E402

import bar_profiles as Q  # noqa: E402
import bars as B  # noqa: E402
import calibrate_bars as Cb  # noqa: E402
import restframe as F  # noqa: E402
import sizemass as Z  # noqa: E402

BAND = "F200W"
Z_BINS = ((0.5, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 3.0), (3.0, 4.0))
LOGM_MIN = 10.0
N_MAX, Q_MIN = 2.5, 0.42         # disc-like light profile; tilted by less than 65 degrees (Guo et al. 2025)
ANCHOR = (1.0, 1.5)              # the volunteers' fraction in this bin sets the absolute scale


def interval(k: int, n: int, level: float = 0.68):
    """Central interval of a binomial share (flat prior)."""
    return beta.ppf((1 - level) / 2, k + 1, n - k + 1), beta.ppf((1 + level) / 2, k + 1, n - k + 1)


def discs(band: str = BAND, *, n_max: float = N_MAX, q_min: float = Q_MIN) -> pd.DataFrame:
    """Every galaxy with an ellipse profile, a disc-like light profile and not too much tilt."""
    t = Cb.table(band).set_index("id").join(F.ours("F200W")[["n", "q", "lre"]])
    return t[(t.n < n_max) & (t.q > q_min) & t.fit_ok & (t.e_disc < Cb.E_DISC_MAX)]


def sample(band: str = BAND, **kw) -> pd.DataFrame:
    t = discs(band, **kw)
    return t[(t.logm >= LOGM_MIN) & (t.z >= Z_BINS[0][0]) & (t.z < Z_BINS[-1][1])]


# --- 1. The control sample ------------------------------------------------------------------------------------------

def moved() -> pd.DataFrame:
    """The finder's verdict on every moved copy. A copy without a usable profile counts as "not
    called" and is dropped from the share, exactly like a real galaxy."""
    home = discs()
    fw, rows = Q.fwhm_px(BAND), []
    with open(C.DERIVED_DIR / "bar_moved.jsonl") as f:
        for v in f:
            r = json.loads(v)
            if r["status"] != "ok" or r["id"] not in home.index:
                continue
            h = home.loc[r["id"]]
            c = B.classify(r, fw)
            rows.append({"id": r["id"], "z1": r["z1"], "z2": r["z2"], "copy": r["copy"], "gz": h.gz, "home_bar": bool(h.bar),
                         "logm": h.logm, "used": bool(c["fit_ok"] and c["e_disc"] < Cb.E_DISC_MAX), **c})
    return pd.DataFrame(rows)


def control(m: pd.DataFrame, shrunk: bool = True, n_boot: int = 2000) -> pd.DataFrame:
    """Share called barred after moving the massive discs of z = 0.75-1.5, and at home. Errors by
    drawing whole galaxies again and again (their copies are not independent)."""
    from bar_tests import CONTROL_Z
    home = sample()
    home = home[(home.z >= CONTROL_Z[0]) & (home.z < CONTROL_Z[1])]
    rng = np.random.default_rng([C.RANDOM_SEED, 81])
    rows = [{"z": float(home.z.median()), "share": float(home.bar.mean()), "n": len(home),
             "err": float(np.sqrt(home.bar.mean() * (1 - home.bar.mean()) / len(home))), "usable": 1.0}]
    m = m[m.id.isin(home.index) & ((m["copy"] > 0) == shrunk)]
    for z, g in m.groupby("z2"):
        u = g[g.used]
        s = u.groupby("id").bar.agg(["sum", "size"])
        i = rng.integers(0, len(s), (n_boot, len(s)))
        a, b = s["sum"].to_numpy()[i].sum(1), s["size"].to_numpy()[i].sum(1)
        rows.append({"z": float(z), "share": float(u.bar.mean()), "n": len(s), "err": float((a / b).std()),
                     "usable": float(g.used.mean())})
    return pd.DataFrame(rows)


def evolution(s: pd.DataFrame, c: pd.DataFrame, n_draw: int = 20000) -> pd.DataFrame:
    """Observed share, share expected from the control and their ratio (1 = no evolution).
    ``attrs`` holds the ratio of everything beyond z = 2 together."""
    rng = np.random.default_rng([C.RANDOM_SEED, 82])
    x = np.log(1 + c.z)
    draws = rng.normal(c.share, c.err, (n_draw, len(c))).clip(0.005)
    rows, ratio = [], []
    for lo, hi in Z_BINS:
        g = s[(s.z >= lo) & (s.z < hi)]
        n, k, zm = len(g), int(g.bar.sum()), float(g.z.median())
        want = float(np.interp(np.log(1 + zm), x, c.share))
        w = np.array([np.interp(np.log(1 + zm), x, d) for d in draws])
        ratio.append(rng.beta(k + 1, n - k + 1, n_draw) / w)
        a, b = interval(k, n)
        length = g[g.bar].a_face * 0.04 * Z.kpc_per_arcsec(g[g.bar].z)
        rows.append({"z_lo": lo, "z_hi": hi, "z": zm, "n": n, "bars": k, "raw": k / n, "raw_lo": a, "raw_hi": b, "expected": want,
                     "expected_err": float(w.std()), "ratio": k / n / want, "bar_kpc": float(length.median()) if k else np.nan})
    t = pd.DataFrame(rows)
    for j, d in enumerate(ratio):
        t.loc[j, ["ratio_lo", "ratio_hi"]] = np.percentile(d, [16, 84])
    k = t.z_lo >= 2
    seen, n = int(t.bars[k].sum()), int(t.n[k].sum())
    w = np.average([[np.interp(np.log(1 + zm), x, d) for d in draws] for zm in t.z[k]], axis=0, weights=t.n[k])
    late = rng.beta(seen + 1, n - seen + 1, n_draw) / w
    t.attrs.update(n=n, bars=seen, observed=seen / n, expected=float(np.average(t.expected[k], weights=t.n[k])),
                   ratio=float(seen / n / np.average(t.expected[k], weights=t.n[k])), ratio_lo=float(np.percentile(late, 16)),
                   ratio_hi=float(np.percentile(late, 84)), p_no_drop=float((late >= 1).mean()))
    return t


def trend(s: pd.DataFrame) -> dict:
    """Is the drop of the raw share significant? Logistic regression on log(1 + z)."""
    x = np.log10(1 + s.z.to_numpy()) - np.log10(2)
    y = s.bar.to_numpy(float)
    b, a = np.zeros(2), np.stack([np.ones_like(x), x])
    for _ in range(50):
        p = 1 / (1 + np.exp(-(b @ a)))
        step = np.linalg.solve((a * p * (1 - p)) @ a.T, a @ (y - p))
        b += step
        if np.abs(step).max() < 1e-9:
            break
    e = np.sqrt(np.diag(np.linalg.inv((a * p * (1 - p)) @ a.T)))
    at = lambda z: float(1 / (1 + np.exp(-(b[0] + b[1] * (np.log10(1 + z) - np.log10(2))))))         # noqa: E731
    return {"slope": float(b[1]), "err": float(e[1]), "sigma": float(-b[1] / e[1]), "raw_z1": at(1.0), "raw_z3": at(3.0)}


# --- 2. The volunteers ------------------------------------------------------------------------------------------------

def error_rates(m: pd.DataFrame) -> pd.DataFrame:
    """Share of the volunteers' bars that is found and of their unbarred galaxies that is called
    barred: at home and after moving and shrinking."""
    from bar_tests import SOURCE_LOGM, SOURCE_Z
    d = discs()
    home = d[(d.gz != "") & (d.logm >= SOURCE_LOGM) & (d.z >= SOURCE_Z[0]) & (d.z < SOURCE_Z[1])]
    m = m[(m["copy"] > 0) & m.used & (m.gz != "")]
    rows = []
    for z, t in [(float(home.z.median()), home.assign(id=home.index))] + list(m.groupby("z2")):
        b = t.gz != "No"
        rows.append({"z": z, "found": float(t.bar[b].mean()), "n_bar": int(t.id[b].nunique()), "false": float(t.bar[~b].mean()),
                     "n_no": int(t.id[~b].nunique())})
    return pd.DataFrame(rows)


def volunteers() -> pd.DataFrame:
    """Galaxy Zoo's fractions: as counted, and as recommended (corrected for resolution and for
    discs too smooth to be judged)."""
    g = pd.read_csv(C.RAW_DIR / "gz_ceers" / "geron25_bar_fractions.csv")
    return g[["z_low", "z_high", "z_med", "n_bars", "sample_size", "fbar_raw", "fbar_raw_ll", "fbar_raw_ul", "fbar_fd_zcorr",
              "fbar_fd_zcorr_ll", "fbar_fd_zcorr_ul"]]


def main() -> dict:
    s, m = sample(), moved()
    c, same = control(m), control(m, shrunk=False)
    t, u = evolution(s, c), evolution(s, same)
    g = volunteers()
    anchor = float(g.fbar_fd_zcorr[g.z_low == ANCHOR[0]].iloc[0])
    r0 = float(t.ratio[t.z_lo == ANCHOR[0]].iloc[0])
    for k in ("", "_lo", "_hi"):                                 # absolute scale from the volunteers
        t["f" + k] = anchor * t["ratio" + k] / r0
    for k in ("expected", "ratio", "ratio_lo", "ratio_hi"):
        t[k + "_same_size"] = u[k]
    out = {"n_sample": len(s), "bins": t.to_dict("records"), "control": c.to_dict("records"), "control_same_size": same.to_dict("records"),
           "beyond_z2": dict(t.attrs), "beyond_z2_same_size": dict(u.attrs), "rates": error_rates(m).to_dict("records"),
           "trend": trend(s), "anchor": anchor}
    for name, kw in (("n < 4", {"n_max": 4.0}), ("q > 0.55", {"q_min": 0.55})):
        v = sample(**kw)
        out[name] = [{"n": int(k.sum()), "bars": int(v.bar[k].sum()), "raw": float(v.bar[k].mean())}
                     for lo, hi in Z_BINS for k in [(v.z >= lo) & (v.z < hi)]]
    return out


if __name__ == "__main__":
    o = main()
    pd.set_option("display.width", 250)
    for k in ("control", "control_same_size", "rates", "bins", "n < 4", "q > 0.55"):
        print(k)
        print(pd.DataFrame(o[k]).round(3).to_string())
    for k in ("n_sample", "beyond_z2", "beyond_z2_same_size", "trend", "anchor"):
        print(k, o[k])
