"""Published LVK numbers, used only as answer keys at the end.

* GWTC-5.0 population paper (arXiv:2605.27226): its LaTeX source carries the
  paper's numbers as JSON dumps inside macro definitions
  (``macros_from_json.tex``); we parse them rather than retype them.
* GWTC-4.0 population paper (arXiv:2508.18083): same, plus the full
  hyperposterior of its default model from the GWTC-4.0 auxiliary archive in
  the GWTC-5.0 population release (``gwtc4_hyperposterior()``).
"""

from __future__ import annotations

import json
import re

import numpy as np

import config as cfg

PAPER_DIRS = {"GWTC-5.0": cfg.LIT_DIR / "arxiv_2605.27226",
              "GWTC-4.0": cfg.LIT_DIR / "arxiv_2508.18083"}


def parse_json_macros(path) -> dict:
    """All ``\\def\\X@out{ \\{ ... \\} }`` JSON dumps in a macros file, merged into one dict."""
    text = path.read_text()
    out = {}
    # each group's "all" dump: \def\Group@out{%  \{% ... \}}%  (closing brace of \def last)
    for m in re.finditer(r"\\def\\([A-Za-z]+)@out\{%\n(\s*\\\{%\n.*?\n\s*\\\})\}%\n", text,
                         re.S):
        body = m.group(2)
        body = re.sub(r"%\s*$", "", body, flags=re.M)
        body = body.replace("\\{", "{").replace("\\}", "}").replace("{-}", "-")
        body = body.replace("\\_", "_")
        try:
            out[m.group(1)] = json.loads(body)
        except json.JSONDecodeError as err:
            raise ValueError(f"{path.name}: could not parse {m.group(1)}: {err}") from err
    return out


def macros(paper: str = "GWTC-5.0") -> dict:
    """{group: {key: value-or-dict}} for one paper (cached as JSON)."""
    cache = cfg.CACHE_DIR / f"macros_{paper}.json"
    if cache.exists():
        return json.loads(cache.read_text())
    d = parse_json_macros(PAPER_DIRS[paper] / "macros_from_json.tex")
    cache.write_text(json.dumps(d, indent=1))
    return d


def flat_macros(paper: str = "GWTC-5.0") -> dict:
    out = {}
    for group, vals in macros(paper).items():
        for k, v in vals.items():
            out[k] = v
    return out


def gwtc5_answer() -> dict:
    """The GWTC-5.0 default-model (BrokenPowerLaw + 2 Peaks) numbers we compare with, and
    the non-parametric PixelPop model's description of the ~35 Msun feature, the decline
    above it (sections 7 and 8 of the paper) and the lower gap (FullPop's depth A)."""
    f = flat_macros("GWTC-5.0")
    keys = {"alpha_1": "bkpl2pk_alpha_1", "alpha_2": "bkpl2pk_alpha_2", "m_break": "break_mass",
            "beta_q": "beta_q", "kappa": "bkpl2pk_kappa_z", "rate_z02": "bkpl2pk_bbh_rates",
            "frac_m1_8_15": "bkpl2pk_10msun_fracs", "frac_aligned": "bkpl2pk_aligned_fracs",
            "frac_a_below_half": "bkpl2pk_aleq_half_fracs",
            "pixelpop_rate_z02": "pp_bbh_rates", "pixelpop_frac_m1_8_15": "pp_10msun_fracs",
            "analysis_time_yr": "totalAnalysisTimeYears", "alpha_2_steeper_percent":
            "alpha_2_steepness",
            "pixelpop_m1_peak_25_40": "m1_peak_25_40",
            "pixelpop_m1_rate_ratio_30_over_25": "m1_rate_ratio_30_over_25",
            "pixelpop_m1_rate_ratio_30_over_40": "m1_rate_ratio_30_over_40",
            "pixelpop_m1_log_slope_40_60": "m1_40_60Msun_slope",
            "pixelpop_m2_log_slope_40_60": "m2_40_60Msun_slope",
            "pixelpop_m2_999th_percentile": "99.9th_percentile_m2_dist",
            "fullpop_lower_gap_depth": "fullpop_gap_depth",
            # the paper's two models that fit chi_eff itself: share of binaries below zero
            "frac_chi_eff_negative_skewnormal": "bsn_neg_chieff_frac",
            "pixelpop_frac_chi_eff_negative": "pp_neg_chieff_frac",
            # the primary mass above which some binaries have a broad, uniform chi_eff (its
            # section on hierarchical mergers), and that distribution's half-width
            "chi_eff_transition_mass_high": "triple_transition_m_t_high",
            "chi_eff_uniform_halfwidth_high": "triple_transistion_uniform_halfwidth_high"}
    return {k: f.get(v) for k, v in keys.items()}


if __name__ == "__main__":
    print(json.dumps(gwtc5_answer(), indent=1))


# ---------------------------------------------------------------------------
# GWTC-4.0 default-model hyperposterior (LVK popsummary file)
# ---------------------------------------------------------------------------

GWTC4_BP2P = (cfg.LIT_DIR / "gwtc4_aux" / "o4a_dr" /
              "BBHMassSpinRedshift_BrokenPowerLawTwoPeaks_GaussianComponentSpins_PowerLawRedshift.h5")

#: our parameter name -> the LVK's (gwpopulation) name
LVK_NAMES = {
    "alpha_1": "alpha_1", "alpha_2": "alpha_2", "m_break": "break_mass", "mu_1": "mpp_1",
    "sigma_1": "sigpp_1", "mu_2": "mpp_2", "sigma_2": "sigpp_2", "m1_low": "mlow_1",
    "delta_m1": "delta_m_1", "lambda_0": "lam_0", "lambda_1": "lam_1", "beta_q": "beta",
    "m2_low": "mlow_2", "delta_m2": "delta_m_2", "mu_chi": "mu_chi", "sigma_chi": "sigma_chi",
    "mu_t": "mu_spin", "sigma_t": "sigma_spin", "zeta": "xi_spin", "kappa": "lamb",
}


def gwtc4_hyperposterior() -> dict:
    """LVK GWTC-4.0 BrokenPowerLaw + 2 Peaks samples, in our parameter order.

    Returns x (n, 20), the LVK's own log_likelihood, variance, selection (xi),
    rate (R at z = 0), per-event variances and ln Bayes factors, the event
    list with PE labels, and the LVK's population curves on grids.
    """
    import h5py

    import population as pop

    with h5py.File(GWTC4_BP2P, "r") as f:
        names = [n.decode() if isinstance(n, bytes) else str(n) for n in f.attrs["hyperparameters"]]
        hs = f["posterior/hyperparameter_samples"][:]
        col = {n: hs[:, i] for i, n in enumerate(names)}
        events = [e.decode() if isinstance(e, bytes) else str(e) for e in f.attrs["events"]]
        labels = [e.decode() if isinstance(e, bytes) else str(e)
                  for e in f.attrs["event_sample_IDs"]]
        grids = {}
        for k in f["posterior/rates_on_grids"]:
            g = f["posterior/rates_on_grids"][k]
            grids[k] = {"x": g["positions"][0], "rates": g["rates"][:]}
    x = np.column_stack([col[LVK_NAMES[n]] for n in pop.NAMES])
    n_ev = len(events)
    return {"x": x, "log_likelihood": col["log_likelihood"], "log_prior": col["log_prior"],
            "variance": col["variance"], "selection": col["selection"],
            "selection_variance": col["selection_variance"], "rate_z0": col["rate"],
            "pdet_n_effective": col["pdet_n_effective"],
            "var_ev": np.column_stack([col[f"var_{i}"] for i in range(n_ev)]),
            "ln_bf": np.column_stack([col[f"ln_bf_{i}"] for i in range(n_ev)]),
            "events": events, "labels": labels, "grids": grids}
