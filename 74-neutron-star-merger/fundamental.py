"""Fundamental physics from a 1.7-second delay.

The gamma rays of GRB 170817A reached the Earth 1.7 s after the gravitational
waves of GW170817, after a journey of ~130 million years. Some of that delay
is astrophysical: the jet has to be launched and the gamma rays have to escape.
Whatever the speeds of gravity and light are, the delay is

    observed delay = emission delay + (light travel time - GW travel time).

The emission delay is unknown but sensible models put it between 0 and 10 s
(Abbott et al. 2017, ApJL 848, L13, Sect. 4.1). That brackets the travel-time
difference, and with the distance it brackets the speed difference:

    Δv / v = (t_light - t_GW) c / D,

with D the *lower* end of the 90% credible distance range, which gives the
most conservative bound (26 Mpc in L13).

Shapiro delay: gravitational waves and light both slow down in the Milky
Way's potential well. In the parametrized post-Newtonian form, a signal
passing a mass M is delayed by (1 + γ) GM/c^3 ln(...), with γ = 1 in general
relativity. If gravity and light had different γ, the Milky Way alone would
pull the arrivals apart by Δγ (GM/c^3) ln(D / r). L13 counted only the mass
beyond 100 kpc, 2.5e11 Msun (a 95% lower bound), so the bound is
conservative.

Run: python fundamental.py  (needs gbm.json from gbm.py; uses pe_fixed_sky.npz
for our own merger time and distance when present)
"""

from __future__ import annotations

import json

import numpy as np

import config
import detectors as dets

C_SI = 299792458.0
MPC_M = 3.0856775814913673e22
KPC_M = MPC_M / 1e3
GM_SUN_S = 4.925490947641267e-06       # G Msun / c^3 in seconds (IAU nominal)
YEAR_S = 365.25 * 86400.0

OUT_JSON = config.DERIVED_DIR / "fundamental.json"


def speed_bounds(delay_s, delay_err_s, distance_mpc, emission_delay=config.EMISSION_DELAY_RANGE_S):
    """(lower, upper) bound on (v_GW - v_EM) / v_EM.

    Upper: everything left at once, so the whole delay (at its largest) is
    gravity outrunning light. Lower: the gamma rays left as late as allowed, so
    gravity must have lagged by the remainder (with the delay at its smallest)."""
    d = distance_mpc * MPC_M
    upper = C_SI * (delay_s + delay_err_s - emission_delay[0]) / d
    lower = -C_SI * (emission_delay[1] - (delay_s - delay_err_s)) / d
    return lower, upper


def shapiro_lever_arm_s(distance_mpc, mass_msun=config.SHAPIRO_MW_MASS_MSUN,
                        r_min_kpc=config.SHAPIRO_R_MIN_KPC):
    """GM/c^3 ln(D / r_min): the Shapiro delay per unit of γ for a point mass
    seen along the path from r_min out to the source."""
    return mass_msun * GM_SUN_S * np.log(distance_mpc * MPC_M / (r_min_kpc * KPC_M))


def shapiro_bounds(delay_s, delay_err_s, distance_mpc, emission_delay=config.EMISSION_DELAY_RANGE_S,
                   **kw):
    """(lower, upper) bound on γ_GW - γ_EM from
    observed delay = emission delay - Δγ K, i.e. Δγ = (emission delay - observed) / K."""
    k = shapiro_lever_arm_s(distance_mpc, **kw)
    lower = (emission_delay[0] - (delay_s + delay_err_s)) / k
    upper = (emission_delay[1] - (delay_s - delay_err_s)) / k
    return lower, upper


def our_gw_time_and_distance():
    """Merger time at the Earth's centre and the 5th-percentile distance from our
    own parameter estimation (sky fixed to the kilonova); None if not run."""
    path = config.DERIVED_DIR / "pe_fixed_sky.npz"
    if not path.exists():
        return None
    z = np.load(path)
    t = z["t_geocentre_gps"]
    d = z["distance"]
    return dict(t_geocentre_gps=float(np.median(t)), t_geocentre_sd_s=float(np.std(t)),
                distance_p05_mpc=float(np.percentile(d, 5)),
                distance_median_mpc=float(np.median(d)),
                distance_p95_mpc=float(np.percentile(d, 95)))


def search_gw_time():
    """Merger time at the Earth's centre from the matched-filter peaks alone:
    each LIGO detector's time minus its light-travel delay from the geocentre
    for the kilonova's position, averaged (weighted by SNR^2)."""
    s = json.loads((config.DERIVED_DIR / "search.json").read_text())["clean"]
    gmst = dets.gmst(config.EVENT_GPS)
    ra, dec = np.radians(config.SOURCE_RA_DEG), np.radians(config.SOURCE_DEC_DEG)
    ts, ws = [], []
    for ifo in ("H1", "L1"):
        d = s["detectors"][ifo]
        ts.append(d["gps"] - dets.time_delay_from_geocenter(ifo, ra, dec, gmst))
        ws.append(d["snr"] ** 2)
    return float(np.average(ts, weights=ws)), [float(t) for t in ts]


def analyse():
    import gbm
    g = gbm.load()
    onset = g["onset"]["50-300keV"]
    res = dict(inputs=dict(emission_delay_s=list(config.EMISSION_DELAY_RANGE_S),
                           paper_distance_mpc=config.SPEED_TEST_DISTANCE_MPC,
                           mw_mass_msun=config.SHAPIRO_MW_MASS_MSUN,
                           mw_r_min_kpc=config.SHAPIRO_R_MIN_KPC,
                           gamma_onset_geocentre_gps=onset["onset_geocentre_gps"],
                           gamma_onset_err_s=onset["onset_err_s"]))
    t_search, t_each = search_gw_time()
    gw_times = {"paper": (config.GRB_PAPER["t0_gw_gps"], config.GRB_PAPER["t0_gw_err"]),
                "search": (t_search, 0.0)}
    ours = our_gw_time_and_distance()
    if ours:
        gw_times["pe"] = (ours["t_geocentre_gps"], ours["t_geocentre_sd_s"])
        res["pe"] = ours
    res["search_geocentre_times_gps"] = dict(H1=t_each[0], L1=t_each[1], combined=t_search)
    res["cases"] = {}
    distances = {"paper": config.SPEED_TEST_DISTANCE_MPC}
    if ours:
        distances["pe"] = ours["distance_p05_mpc"]
    for tk, (t0, t0_err) in gw_times.items():
        delay = gbm.delays_after(g, t0, t0_err)["50-300keV"]
        for dk, dist in distances.items():
            lo, hi = speed_bounds(delay["delay_s"], delay["delay_err_s"], dist)
            glo, ghi = shapiro_bounds(delay["delay_s"], delay["delay_err_s"], dist)
            res["cases"][f"time_{tk}__distance_{dk}"] = dict(
                gw_time_gps=t0, gw_time_err_s=t0_err, delay_s=delay["delay_s"],
                delay_err_s=delay["delay_err_s"], distance_mpc=dist,
                light_travel_time_myr=dist * MPC_M / C_SI / YEAR_S / 1e6,
                dv_over_v=(lo, hi), shapiro_lever_arm_s=float(shapiro_lever_arm_s(dist)),
                delta_gamma=(glo, ghi))
    res["paper"] = dict(delay_s=config.GRB_PAPER["delay_s"], delay_err_s=config.GRB_PAPER["delay_err_s"],
                        dv_over_v=(config.GRB_PAPER["dv_lower"], config.GRB_PAPER["dv_upper"]),
                        delta_gamma=(config.GRB_PAPER["dgamma_lower"], config.GRB_PAPER["dgamma_upper"]))
    # the paper's own inputs through our formulae: checks the arithmetic
    lo, hi = speed_bounds(config.GRB_PAPER["delay_s"], config.GRB_PAPER["delay_err_s"],
                          config.SPEED_TEST_DISTANCE_MPC)
    glo, ghi = shapiro_bounds(config.GRB_PAPER["delay_s"], config.GRB_PAPER["delay_err_s"],
                              config.SPEED_TEST_DISTANCE_MPC)
    res["paper_inputs_our_formulae"] = dict(dv_over_v=(lo, hi), delta_gamma=(glo, ghi))
    OUT_JSON.write_text(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    r = analyse()
    p = r["paper_inputs_our_formulae"]
    print(f"  paper inputs (1.74 +/- 0.05 s, 26 Mpc): dv/v in [{p['dv_over_v'][0]:.2e}, {p['dv_over_v'][1]:.2e}],"
          f" dgamma in [{p['delta_gamma'][0]:.2e}, {p['delta_gamma'][1]:.2e}]"
          f"   [paper: -3e-15..+7e-16; -2.6e-7..+1.2e-6]")
    for k, c in r["cases"].items():
        print(f"  {k:32s} delay {c['delay_s']:.3f} +/- {c['delay_err_s']:.3f} s, D {c['distance_mpc']:.1f} Mpc:"
              f" dv/v [{c['dv_over_v'][0]:.2e}, {c['dv_over_v'][1]:.2e}],"
              f" dgamma [{c['delta_gamma'][0]:.2e}, {c['delta_gamma'][1]:.2e}]")
