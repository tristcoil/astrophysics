"""Write the interactive GW170817 explorer (an offline HTML page).

Three instruments, all fed by this project's own products in data/:

- the Hubble constant: pick whose distance samples to use (ours, or the
  LIGO/Virgo releases), the galaxy's velocity model, and whether to add the
  jet's viewing angle; the curves are the ones siren.py computed;
- Virgo's blind spot: the SNR each detector should have seen (posterior
  predictive, analysis.py) against what the matched filter found;
- the speed of gravity: the bound on (v_GW - v_EM)/v_EM and on the Shapiro
  delay difference, recomputed in the page from the measured delay as the
  emission window and distance are changed (the same formulas as
  fundamental.py, which the page's numbers are checked against).

    python explorer.py      # writes figures/merger_explorer.html (one self-contained page)
"""

from __future__ import annotations

import json

import numpy as np

import config
import fundamental

TEMPLATE = config.PROJECT_DIR / "explorer_template.html"
OUT = config.FIGURE_DIR / "merger_explorer.html"
D = config.DERIVED_DIR

SETS = [  # key, label in the menu, short label
    ("ours_amp", "this project (TaylorF2, distances ÷ 1.028)", "this project"),
    ("ours", "this project, raw TaylorF2 distances", "this project (raw)"),
    ("prx_high_spin", "PRX 2019, PhenomPNRT high spin", "PRX high spin"),
    ("prx_low_spin", "PRX 2019, PhenomPNRT low spin", "PRX low spin"),
    ("gwtc1_high_spin", "GWTC-1, PhenomPv2NRT high spin", "GWTC-1 high spin"),
    ("gwtc1_low_spin", "GWTC-1, PhenomPv2NRT low spin", "GWTC-1 low spin"),
]
SET_NOTES = {
    "ours_amp": "Our nested-sampling posterior (sky fixed to the kilonova, low-spin TaylorF2), with distances "
                "divided by 1.028 to remove TaylorF2's amplitude offset from the papers' waveform models.",
    "ours": "Our posterior as sampled: TaylorF2's leading-order amplitude puts the source 2.8% farther, so "
            "H₀ comes out about 3% low.",
    "prx_high_spin": "The 2019 properties paper's samples with the sky fixed; Hotokezaka et al. (2019) used "
                     "this high-spin set.",
    "prx_low_spin": "The 2019 properties paper's samples with the sky fixed, spins below 0.05.",
    "gwtc1_high_spin": "The GWTC-1 catalogue's samples (final calibration).",
    "gwtc1_low_spin": "The GWTC-1 catalogue's samples (final calibration), spins below 0.05.",
}
VARIANTS = [  # key, menu label, label for the curve
    ("canonical", "Abbott 2017: ⟨v_p⟩ = 310 ± 150 km/s", "GW + galaxy velocity"),
    ("vp250", "peculiar velocity uncertain by 250 km/s", "wider peculiar velocity"),
    ("carrick_2mpp", "2M++ flow model: Hubble velocity 3047 ± 150", "2M++ velocity"),
    ("no_peculiar", "no peculiar-velocity correction", "no v_p correction"),
    ("flat_z", "distance prior flat in redshift", "flat-in-z prior"),
]
VARIANT_NOTES = {
    "vp250": "A wider peculiar-velocity uncertainty, as in the paper's robustness test.",
    "carrick_2mpp": "The Hubble-flow velocity taken from the 2M++ velocity-field reconstruction instead.",
    "no_peculiar": "Ignoring NGC 4993's ~300 km/s peculiar motion (about 10% of its velocity) biases H₀ high.",
    "flat_z": "A distance prior flat in redshift instead of uniform in volume: the paper's second variant.",
}
GRID = (30.0, 160.0, 0.5)


def _summary(q):
    keys = ("map", "map_plus_68", "map_minus_68", "median", "median_plus_68", "median_minus_68")
    return {k: round(float(q[k]), 3) for k in keys}


def h0_block():
    si = json.loads((D / "siren.json").read_text())
    cur = np.load(D / "siren_curves.npz")
    g = cur["h0_grid"]
    x = np.arange(GRID[0], GRID[1] + 1e-9, GRID[2])
    idx = np.searchsorted(g, x - 1e-9)
    curves, cdfs = {}, {}
    for key in cur.files:
        if key == "h0_grid":
            continue
        y = cur[key]
        c = np.concatenate([[0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(g))])
        c /= c[-1]
        curves[key] = [float(f"{v:.5g}") for v in y[idx]]
        cdfs[key] = [round(float(v), 4) for v in c[idx]]
    sets = [s for s in SETS if s[0] in si["sets"]]
    summary = {k: {v: _summary(si["sets"][k]["h0"][v]) for v in [*(vv[0] for vv in VARIANTS), "jet"]}
               for k, _l, _s in sets}
    preference = {k: {v: round(float(si["sets"][k]["band_preference"][v]["bayes_factor_D1_over_D3"]), 3)
                      for v in ("canonical", "jet")} for k, _l, _s in sets}
    paper = {v: _summary(si["paper_samples"][v]) for v in ("canonical", "flat_z", "vp250")}
    return dict(x=x.tolist(), dx=GRID[2], sets=[[k, lab] for k, lab, _s in sets],
                setShort={k: s for k, _l, s in sets}, setNote={k: SET_NOTES[k] for k, _l, _s in sets},
                variants=[[k, lab] for k, lab, _c in VARIANTS], variantNote=VARIANT_NOTES,
                mainLabel={k: c for k, _l, c in VARIANTS}, curves=curves, cdfs=cdfs, summary=summary,
                paper=paper, preference=preference), si


def build() -> dict:
    res = json.loads(config.RESULTS_PATH.read_text())
    h0, si = h0_block()
    bands = {k: dict(value=round(b["value"], 3), error=round(b["error"], 3),
                     short={"D1": "Cepheids + SNe", "D3": "CMB"}[k]) for k, b in si["comparison_bands"].items()}
    srch = res["search"]["clean"]
    ps = res["pe_summary"]
    oa = si["sets"]["ours_amp"]["h0"]["canonical"]
    dly = res["fundamental"]["cases"]["time_pe__distance_pe"]
    sky = res.get("sky_localisation", {})
    tiles = [
        dict(label="Network signal-to-noise", value=f"{srch['network_snr']:.1f}", unit="",
             ref=f"published {config.PRL['network_snr']} (PRL)"),
        dict(label="Chirp mass (detector frame)", value=f"{ps['mchirp'][0]:.4f}", unit="M☉",
             ref=f"published {config.PRX['mchirp_det_low_spin'][0]:.4f} (PRX)"),
        dict(label="Gamma rays after the merger", value=f"{dly['delay_s']:.2f} ± {dly['delay_err_s']:.2f}",
             unit="s", ref=f"published {config.GRB_PAPER['delay_s']} ± {config.GRB_PAPER['delay_err_s']}"),
        dict(label="Hubble constant", value=f"{oa['map']:.0f} <small>+{oa['map_plus_68']:.0f}/−"
             f"{oa['map_minus_68']:.0f}</small>", unit="km/s/Mpc", ref="published 70 +12/−8 (Nature)"),
        dict(label="Sky area with Virgo (90%)",
             value=f"{sky['free_sky']['area_90_deg2']:.0f}" if "free_sky" in sky else "—", unit="deg²",
             ref=f"published {config.PRL['area_lalinf_deg2']:.0f} (PRL)"),
    ]
    resp = res["response_at_source"]
    exp = res["expected_snr"]
    names = {"H1": "LIGO Hanford", "L1": "LIGO Livingston", "V1": "Virgo"}
    virgo = dict(detectors=[dict(key=i, name=names[i], observed=round(srch["detectors"][i]["snr"], 3),
                                 expected=[round(v, 3) for v in exp[i]["optimal_90"]],
                                 F=round(resp[i]["response"], 4), worse=round(resp[i]["fraction_of_sky_worse"], 4))
                            for i in config.DETECTORS],
                 sky_rms=round(resp["V1"]["sky_rms"], 4),
                 area_hlv=sky.get("free_sky", {}).get("area_90_deg2"),
                 area_hl=sky.get("free_sky_hl", {}).get("area_90_deg2"))
    speed = dict(delays={"ours": dict(label="this project", value=round(dly["delay_s"], 4),
                                      error=round(dly["delay_err_s"], 4)),
                         "paper": dict(label="Abbott et al. 2017", value=config.GRB_PAPER["delay_s"],
                                       error=config.GRB_PAPER["delay_err_s"])},
                 d5_ours=round(dly["distance_mpc"], 2), mpc_m=fundamental.MPC_M, c=fundamental.C_SI,
                 gm_s=config.SHAPIRO_MW_MASS_MSUN * fundamental.GM_SUN_S, r_min_kpc=config.SHAPIRO_R_MIN_KPC)
    data = dict(tiles=tiles, h0=h0, bands=bands, virgo=virgo, speed=speed)
    tpl = TEMPLATE.read_text()
    page = tpl.replace("/*__DATA__*/", "const DATA = " + json.dumps(data, separators=(",", ":")) + ";")
    _head, frag = page.split("<!--FRAGMENT-->", 1)
    full = ("<!doctype html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n"
            "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1, viewport-fit=cover\">\n"
            + frag.replace("<!--BODY-->", "</head>\n<body>", 1) + "\n</body>\n</html>\n")
    OUT.write_text(full)
    return data


def verify(data=None) -> dict:
    """The page's bound formulas against fundamental.py, at the papers' inputs."""
    data = data or build()
    sp = data["speed"]
    dsec = 26.0 * sp["mpc_m"] / sp["c"]
    up, lo = (1.74 + 0.05) / dsec, -(10.0 - (1.74 - 0.05)) / dsec
    k = sp["gm_s"] * np.log(26.0 * 1000 / sp["r_min_kpc"])
    ref_v = fundamental.speed_bounds(1.74, 0.05, 26.0)
    ref_g = fundamental.shapiro_bounds(1.74, 0.05, 26.0)
    return dict(dv_rel_diff=max(abs(lo / ref_v[0] - 1), abs(up / ref_v[1] - 1)),
                dgamma_rel_diff=max(abs(-(1.74 + 0.05) / k / ref_g[0] - 1),
                                    abs((10.0 - 1.69) / k / ref_g[1] - 1)))


if __name__ == "__main__":
    d = build()
    print("verify:", verify(d))
    print(f"wrote {OUT.relative_to(config.PROJECT_DIR)} ({OUT.stat().st_size / 1e3:.0f} kB)")
