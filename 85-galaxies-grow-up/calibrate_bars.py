"""Tune the bar finder on Galaxy Zoo's volunteers and measure its mistakes.

    python calibrate_bars.py F200W

Galaxy Zoo CEERS (Geron et al. 2025) classified 668 CEERS galaxies as having a strong bar, a
weak bar or none. If the finder catches a share T of the volunteers' bars and wrongly rings
for a share F of the rest, a sample with a true bar fraction f gives p = f T + (1 - f) F, and
turning p back into f multiplies the counting error by 1 / (T - F). The thresholds are the
ones with the smallest final error for f = 0.2.

Numbers tuned on a sample look too good on that same sample, so the rates that are quoted
come from cross-validation: thresholds chosen on nine tenths of the galaxies and tested on
the last tenth.
"""

from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import bar_profiles as Q  # noqa: E402
import bars as B  # noqa: E402
import catalogs as K  # noqa: E402

GZ_SAMPLE = C.RAW_DIR / "gz_ceers" / "geron25_sample.csv"
E_DISC_MAX = 0.55                 # outline of the disc: tilted by less than about 65 degrees
GRID = {"e_sky": (0.25, 0.30, 0.35, 0.40, 0.45), "e_face": (0.20, 0.25, 0.30, 0.35, 0.40, 0.45),
        "bend": (15.0, 20.0, 30.0, 90.0), "excess": (-9.0, 0.0, 0.05, 0.10), "drop": (0.10, 0.15, 0.20)}


def table(band: str) -> pd.DataFrame:
    """The best bar candidate of every galaxy with a profile, and the volunteers' verdict."""
    s = K.sample(8.5).set_index("id")
    gz = pd.read_csv(GZ_SAMPLE)
    fw = Q.fwhm_px(band)
    rows = []
    for r in Q.run(band):
        if r["status"] != "ok" or r["id"] not in s.index:
            continue
        g = s.loc[r["id"]]
        kind = gz.bar_type.iloc[int(g.gz_row)] if g.gz_row >= 0 else ""
        rows.append({"id": r["id"], "z": g.z, "logm": g.logm, "quiescent": bool(g.quiescent), "gz": kind,
                     **B.classify(r, fw)})
    return pd.DataFrame(rows)


def verdicts(t: pd.DataFrame, **rules) -> np.ndarray:
    """judge() for a whole table."""
    r = {**B.RULES, **rules}
    with np.errstate(invalid="ignore"):
        return ((t.cand == True) & (t.e_sky >= r["e_sky"]) & (t.e_face >= r["e_face"])        # noqa: E712
                & (t["drop"] >= r["drop"]) & (t.bend <= r["bend"]) & (t.wander <= r["wander"])
                & ~(t.excess < r["excess"])).to_numpy()


def answer_key(t: pd.DataFrame) -> pd.DataFrame:
    return t[(t.gz != "") & t.fit_ok & (t.e_disc < E_DISC_MAX) & (t.z > 0.4) & (t.z < 4.5)].reset_index(drop=True)


def cost(found, false, f: float = 0.2):
    """Statistical error of a corrected bar fraction, for one galaxy."""
    p = f * found + (1 - f) * false
    return np.sqrt(np.maximum(p * (1 - p), 1e-4)) / np.maximum(found - false, 1e-3)


def tune(v: np.ndarray, barred: np.ndarray) -> int:
    """Index of the best rule set."""
    return int(np.argmin(cost(v[:, barred].mean(1), v[:, ~barred].mean(1))))


def calibrate(band: str, n_rep: int = 20) -> dict:
    g = answer_key(table(band))
    barred = (g.gz != "No").to_numpy()
    rules = [dict(zip(GRID, c)) for c in itertools.product(*GRID.values())]
    v = np.array([verdicts(g, **r) for r in rules])
    best = rules[tune(v, barred)]
    rng = np.random.default_rng(C.RANDOM_SEED)
    out = np.zeros((n_rep, len(g)), bool)
    for rep in range(n_rep):
        fold = rng.permutation(len(g)) % 10
        for f in range(10):
            test = fold == f
            out[rep, test] = v[tune(v[:, ~test], barred[~test])][test]
    rate = out.mean(0)
    now = verdicts(g)
    c = cost(v[:, barred].mean(1), v[:, ~barred].mean(1))
    res = {"band": band, "n": g.gz.value_counts().to_dict(), "best": best, "cost_best": float(c.min()),
           "cost_used": float(cost(now[barred].mean(), now[~barred].mean())),
           "near_best": [rules[i] for i in np.argsort(c)[:5]]}
    for name, k in (("Strong", g.gz == "Strong"), ("Weak", g.gz == "Weak"), ("bar", barred), ("No", ~barred)):
        k = np.asarray(k)
        res[name] = {"n": int(k.sum()), "in_sample": float(now[k].mean()), "cross_validated": float(rate[k].mean()),
                     "err": float(np.sqrt(rate[k].mean() * (1 - rate[k].mean()) / k.sum()))}
    for lo, hi in ((0.4, 1.0), (1.0, 1.5), (1.5, 2.5), (2.5, 4.5)):
        k = ((g.z >= lo) & (g.z < hi)).to_numpy()
        res[f"z{lo}-{hi}"] = {"n_bar": int((k & barred).sum()), "found": float(now[k & barred].mean()),
                              "n_no": int((k & ~barred).sum()), "false": float(now[k & ~barred].mean())}
    return res


def leconte() -> dict:
    """A second, independent list: the bars that Le Conte et al. (2024) found by eye in this
    field. How many does the finder catch, and how many do the volunteers call barred?"""
    lc = pd.read_csv(C.LIT_DIR / "bars_leconte24.csv", comment="#").rename(columns={"bar": "strength"})
    gz = pd.read_csv(GZ_SAMPLE).reset_index().rename(columns={"index": "gz_row"})[["gz_row", "candels_id"]]
    s = K.sample(8.5)[["id", "gz_row"]]
    m = lc.rename(columns={"id": "candels_id"}).merge(gz, on="candels_id").merge(s, on="gz_row")
    out = {"listed": len(lc), "judged_by_volunteers": int(lc.id.isin(gz.candels_id).sum())}
    for band in ("F200W", "F444W"):
        t = m.merge(table(band)[["id", "bar", "fit_ok", "gz"]], on="id")
        t = t[t.fit_ok.astype(bool)]
        hit = t.bar.astype(bool)
        strong = t.strength == "Strong"
        out[band] = {"n": len(t), "found": int(hit.sum()), "strong": int(strong.sum()), "found_strong": int((hit & strong).sum()),
                     "volunteers": int((t.gz != "No").sum())}
    return out


if __name__ == "__main__":
    for b in sys.argv[1:] or ("F200W",):
        print(json.dumps(calibrate(b), indent=1))
