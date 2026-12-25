"""Replicate Read, Lackey, Owen & Friedman (2009) Table III with our TOV solver.

Read et al. fitted 34 candidate equations of state with four-parameter
piecewise polytropes and tabulated, for both the original tables and the
fits, the maximum mass, the maximum redshift, the moment of inertia of a
1.338 Msun star (the mass of the pulsar J0737-3039A), the radius of a 1.4 Msun
star and the largest sound speed. Doing the same here checks three things at
once: our reading of the LALSuite tables, our piecewise-polytrope construction
(which is LALSuite's), and the TOV solver itself.

Columns of the table: ``*_tab`` is Read et al.'s value from the tabulated EOS,
``*_ours`` ours from the same LALSuite table, ``*_fit`` Read et al.'s value for
their polytrope fit (``tab x (1 + pct/100)``) and ``*_ppours`` ours from their
fit parameters. Read et al.'s rotation frequency f_max needs a rotating-star
code and is not repeated.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

import config as cfg
import eos as E
import tov

#: Read et al. footnote 1: these tables stop below the centre of the heaviest
#: star and were extrapolated; the speed of sound is then taken only up to the
#: last tabulated point.
EXTRAPOLATED = ("GS1", "GS2", "H6")
#: Central pseudo-enthalpy may run this factor beyond the table top for them.
EXTRAPOLATE_FACTOR = 1.6

M_J0737A = 1.338


def observables(eos: E.EOS, extrapolate: float = 1.0, vs_h_max: float | None = None) -> dict:
    fam = tov.family(eos, extrapolate=extrapolate)
    d = tov.dense(fam)
    c = fam.m_max * E.MSUN_KM / fam.r_at_mmax
    h_top = min(fam.hc_mmax, vs_h_max or fam.hc_mmax)
    hs = np.linspace(1e-4, h_top, 4000)
    cs2 = np.array([E.eos_eval(h, eos.kind, eos.par)[2] for h in hs])
    return dict(
        mmax=fam.m_max,
        zmax=1.0 / np.sqrt(1.0 - 2.0 * c) - 1.0,
        vs=float(np.sqrt(cs2.max())),
        i1338=d.at_mass(M_J0737A, "i45"),
        r14=d.at_mass(1.4, "r"),
        hc_mmax=fam.hc_mmax,
        table_top_h=eos.meta.get("table_top_h", np.nan),
    )


def replicate() -> pd.DataFrame:
    table = E.read2009_table()
    rows = []
    for name, ref in table.items():
        lal = cfg.READ2009_LAL[name]
        tab = E.make_lalsuite(lal, label=name)
        extra = name in EXTRAPOLATED
        ours = observables(tab, extrapolate=EXTRAPOLATE_FACTOR if extra else 1.0,
                           vs_h_max=tab.h_max if extra else None)
        pp = E.make_pp(ref["logp1"], ref["g1"], ref["g2"], ref["g3"], name=f"{name} PP")
        ppo = observables(pp)
        row = dict(eos=name, lal=lal, crust_attached=tab.meta["sly_crust_attached"],
                   extrapolated=bool(extra and ours["hc_mmax"] > tab.h_max),
                   logp1=ref["logp1"], g1=ref["g1"], g2=ref["g2"], g3=ref["g3"],
                   joined=pp.meta["joined"])
        for q in ("mmax", "zmax", "vs", "i1338", "r14"):
            row[f"{q}_tab"] = ref[q]
            row[f"{q}_fit"] = ref[q] * (1.0 + ref[f"{q}_pct"] / 100.0)
            row[f"{q}_ours"] = ours[q]
            row[f"{q}_ppours"] = ppo[q]
        rows.append(row)
    df = pd.DataFrame(rows)
    for q in ("mmax", "zmax", "vs", "i1338", "r14"):
        df[f"{q}_dtab_pct"] = 100 * (df[f"{q}_ours"] / df[f"{q}_tab"] - 1)
        df[f"{q}_dfit_pct"] = 100 * (df[f"{q}_ppours"] / df[f"{q}_fit"] - 1)
    return df


def summary(df: pd.DataFrame) -> dict:
    """Median and largest |difference| per observable, excluding the rows
    where the published tables differ from LALSuite's (listed separately)."""
    out = {}
    for q in ("mmax", "zmax", "vs", "i1338", "r14"):
        for kind in ("dtab", "dfit"):
            col = df[f"{q}_{kind}_pct"].dropna()
            out[f"{q}_{kind}_median_pct"] = float(col.median())
            out[f"{q}_{kind}_max_abs_pct"] = float(col.abs().max())
            out[f"{q}_{kind}_worst"] = str(df.loc[col.abs().idxmax(), "eos"])
    return out


if __name__ == "__main__":
    pd.set_option("display.width", 200)
    df = replicate()
    cols = ["eos", "crust_attached", "extrapolated"] + [
        f"{q}_{k}" for q in ("mmax", "r14", "i1338", "zmax", "vs") for k in ("dtab_pct", "dfit_pct")]
    print(df[cols].round(2).to_string(index=False))
    out = cfg.DERIVED_DIR / "read2009_table3_check.csv"
    df.to_csv(out, index=False, float_format="%.6g")
    print("saved", out)
