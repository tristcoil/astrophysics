"""Named equations of state against every constraint: which survive?

Each EOS here is a published model of dense matter (nucleons only, nucleons
with hyperons, quark cores, pion condensates), taken as tabulated in LALSuite,
plus Oppenheimer & Volkoff's 1939 free neutron gas. For each we compute its
stars and ask:

* **heaviest pulsar**: is M_TOV above PSR J0740+6620's mass? (excluded if the
  probability that J0740 is lighter than M_TOV is below 5%);
* **GW170817**: is its Lambda_tilde at the event's chirp mass inside the
  flat-prior 90% interval (70-720, Abbott et al. 2019)?
* **NICER**: does its M-R curve pass through each pulsar's 95% region, for
  each analysis team?
* **causality**: does sound stay slower than light inside its heaviest star?

It also gives each EOS's full log-likelihood under the inference scenarios,
so the models can be ranked by Bayes factors, not just passed or failed.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

import config as cfg
import eos as E
import gw170817
import inference
import masses
import nicer
import tov

#: NICER analyses checked one by one (both teams where both exist).
NICER_CHECK = ["J0030_riley19", "J0030_miller19", "J0030_kini26", "J0740_salmi24",
               "J0740_dittmann24", "J0437_choudhury24", "J0437_miller26", "J0437_stammler26",
               "J0614_mauviard25", "J0614_miller26", "J1614_mauviard26"]
LT_HPD90 = (70.0, 720.0)  # Abbott et al. 2019 (PRX 9, 011001), low spin, flat prior
Q_GW = 0.87  # roughly the median mass ratio of GW170817 (low-spin prior)


def named_eos() -> list[tuple[str, str, str, E.EOS]]:
    out = [("FERMI", "Free neutrons (OV 1939)", "ideal neutron Fermi gas", E.make_fermi_gas())]
    for key, d in cfg.NAMED_EOS.items():
        out.append((key, d["label"], d["kind"], E.make_lalsuite(key, label=d["label"])))
    for key, d in cfg.MODERN_EOS.items():
        out.append((key, d["label"], d["kind"], E.make_lalsuite(key, label=d["label"])))
    return out


def curve_in_region(kde: nicer.KDE, m, r, m_max, prob=0.954) -> bool:
    lvl = kde.hpd_levels((prob,))[0]
    mg = np.linspace(max(kde.m_axis[0], m[0]), min(kde.m_axis[-1], m_max), 600)
    if mg.size == 0 or mg[-1] <= mg[0]:
        return False
    rg = np.interp(mg, m, r)
    return bool(np.any(kde.pdf(mg, rg) >= lvl))


def evaluate() -> pd.DataFrame:
    gw = gw170817.GWLikelihood()
    j0740 = masses.MassLikelihood(["J0740_fonseca21"])
    likes = {sc: inference.Likelihood(sc) for sc in ("gw_j0740", "xpsi_now", "im_now")}
    rows = []
    for key, label, kind, eos in named_eos():
        fam = tov.family(eos, n=80)
        d = tov.dense(fam, n=400)
        cs2_max = tov.cs2_peak(eos, fam.hc_mmax, n=800)
        row = dict(key=key, label=label, kind=kind, m_max=fam.m_max, r_max=fam.r_at_mmax,
                   r14=d.at_mass(1.4, "r"), r20=d.at_mass(2.0, "r"),
                   lam14=d.at_mass(1.4, "lam"), i1338=d.at_mass(1.338, "i45"),
                   crust14=d.at_mass(1.4, "crust_frac"), cs_max=float(np.sqrt(cs2_max)),
                   causal=bool(fam.causal), crust_attached=eos.meta.get("sly_crust_attached"))
        m1, m2 = gw170817.masses_from_mc_q(gw.mc, np.array([1.0, Q_GW]))
        lt = []
        for a, b in zip(m1, m2):
            if a <= fam.m_max and b >= d.m[0]:
                la = np.exp(np.interp(a, d.m, np.log(d.lam)))
                lb = np.exp(np.interp(b, d.m, np.log(d.lam)))
                lt.append(float(gw170817.lambda_tilde(a, b, la, lb)))
            else:
                lt.append(np.nan)
        row["lt_q1"], row["lt_q087"] = lt
        row["p_j0740_lighter"] = float(np.exp(j0740.loglike(fam.m_max)))
        row["pass_mass"] = row["p_j0740_lighter"] >= 0.05
        row["pass_gw"] = bool(np.isfinite(lt[1]) and LT_HPD90[0] <= lt[1] <= LT_HPD90[1])
        for nk in NICER_CHECK:
            row[f"in95_{nk}"] = curve_in_region(nicer.posterior(nk).kde, d.m, d.r, fam.m_max)
        star = inference.Star(True, m=d.m, r=d.r, lam=d.lam, m_max=fam.m_max)
        row["logl_gw2d"] = gw.loglike(d.m, d.lam, fam.m_max)
        for sc, like in likes.items():
            row[f"logl_{sc}"] = like.of_star(star) if fam.causal else -np.inf
            row[f"logl_{sc}_ignoring_causality"] = like.of_star(star)
        rows.append(row)
    df = pd.DataFrame(rows)
    for sc in likes:
        col = f"logl_{sc}_ignoring_causality"
        df[f"dlogl_{sc}"] = df[col] - df[col].max()
    return df


if __name__ == "__main__":
    pd.set_option("display.width", 250)
    df = evaluate()
    cols = ["label", "m_max", "r14", "lam14", "lt_q087", "cs_max", "causal", "pass_mass",
            "pass_gw", "dlogl_gw_j0740", "dlogl_xpsi_now", "dlogl_im_now"]
    print(df[cols].round(3).to_string(index=False))
    df.to_csv(cfg.DERIVED_DIR / "scorecard.csv", index=False, float_format="%.6g")
