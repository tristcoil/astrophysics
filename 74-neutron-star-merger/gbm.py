"""Fermi GBM: when did the gamma rays of GRB 170817A start?

The Gamma-ray Burst Monitor on the Fermi satellite records every photon its
twelve sodium-iodide (NaI) and two bismuth-germanate (BGO) detectors absorb,
with its arrival time and energy channel ("time-tagged events", TTE). GBM
triggered at 12:41:06.47 UTC on 17 August 2017, two seconds after the merger.

What we measure here:

1. The geometry. The spacecraft attitude (a quaternion every second) and
   position give the angle between each detector's axis and NGC 4993, and how
   much earlier the gamma rays reached Fermi than the Earth's centre.
2. The light curve: photons from the three NaI detectors facing the source
   (n1, n2, n5), 50-300 keV, background modelled by a polynomial fitted
   either side of the burst.
3. The pulse: the main spike fitted with a Norris et al. (1996) pulse,
   I(t) = A exp(-[(t_peak - t)/s_rise]^2) before the peak and
   A exp(-[(t - t_peak)/s_decay]^2) after it, by Poisson maximum likelihood
   and an MCMC for the uncertainties. The burst "starts" where the pulse
   reaches 10% of its peak: t_start = t_peak - s_rise sqrt(ln 10).
   This is Goldstein et al. (2017, ApJL 848, L14) section 4.5.
4. The delay between the merger and the burst, both referred to the Earth's
   centre: Delta t = T0_GBM + t_start + (Fermi's lead) - T0_GW.

GBM times are "mission elapsed time" (MET): SI seconds since 2001-01-01 00:00:00
UTC, counting leap seconds, like GPS time. So GPS = MET + 662342413 exactly.
"""

from __future__ import annotations

import json

import emcee
import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.optimize import minimize

import config
import detectors as dets
import fetch_data

#: GPS time of MET 0 (2001-01-01 00:00:00 UTC = MJD 51910 + 64.184 s in TT).
MET_TO_GPS = 662342413.0
OUT_JSON = config.DERIVED_DIR / "gbm.json"

#: NaI detector axes in spacecraft coordinates (azimuth, zenith; degrees),
#: from the GBM instrument paper (Meegan et al. 2009, ApJ 702, 791, Table 1).
NAI_AXES_DEG = {
    "n0": (45.89, 20.58), "n1": (45.11, 45.31), "n2": (58.44, 90.21),
    "n3": (314.87, 45.24), "n4": (303.15, 90.27), "n5": (3.35, 89.79),
    "n6": (224.93, 20.43), "n7": (224.62, 46.18), "n8": (236.61, 89.97),
    "n9": (135.19, 45.55), "na": (123.73, 90.42), "nb": (183.74, 90.32),
    "b0": (0.0, 90.0), "b1": (180.0, 90.0),
}

SEED = 170817


def check_met_offset():
    gps0 = Time(51910 + 0.0007428703703703703, format="mjd", scale="tt").gps
    assert abs(gps0 - MET_TO_GPS) < 1e-6, gps0
    return gps0


# --------------------------------------------------------------------------- data

def tte_path(det):
    return fetch_data.gbm_path("tte", det, "v00")


def read_tte(det):
    """Photon arrival times (MET), energy channels, and channel energy bounds."""
    with fits.open(tte_path(det)) as h:
        ev = h["EVENTS"].data
        eb = h["EBOUNDS"].data
        trig = float(h[0].header["TRIGTIME"])
        return (np.asarray(ev["TIME"], float), np.asarray(ev["PHA"], int),
                np.asarray(eb["E_MIN"], float), np.asarray(eb["E_MAX"], float), trig)


def channel_mask(e_min, e_max, band):
    """Channels whose centre lies in the band (each NaI channel is ~4-40 keV wide)."""
    centre = 0.5 * (e_min + e_max)
    return (centre >= band[0]) & (centre < band[1])


def event_times(dets_used, band):
    """Event times relative to the trigger (s) of the chosen detectors in a band."""
    out = []
    trig = None
    for det in dets_used:
        t, pha, e_lo, e_hi, trig = read_tte(det)
        keep = channel_mask(e_lo, e_hi, band)[pha]
        out.append(t[keep] - trig)
    return np.sort(np.concatenate(out)), trig


def light_curve(times, t_lo, t_hi, bin_s):
    edges = np.arange(t_lo, t_hi + bin_s / 2, bin_s)
    counts, _ = np.histogram(times, edges)
    return edges, counts


# --------------------------------------------------------------------------- geometry

def quaternion_matrix(q):
    """Rotation matrix taking spacecraft-frame vectors to J2000 (q = x, y, z, w)."""
    x, y, z, w = q
    return np.array([
        [x * x - y * y - z * z + w * w, 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), -x * x + y * y - z * z + w * w, 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), -x * x - y * y + z * z + w * w],
    ])


def radec_vector(ra_deg, dec_deg):
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def vector_radec(v):
    v = v / np.linalg.norm(v)
    return float(np.degrees(np.arctan2(v[1], v[0])) % 360), float(np.degrees(np.arcsin(v[2])))


def spacecraft_state(met):
    """Attitude matrix (sc -> J2000) and position (m, J2000) at a MET, interpolated."""
    with fits.open(fetch_data.POSHIST_PATH) as h:
        d = h[1].data
        t = np.asarray(d["SCLK_UTC"], float)
        i = int(np.searchsorted(t, met)) - 1
        f = (met - t[i]) / (t[i + 1] - t[i])
        q = np.array([(1 - f) * d[f"QSJ_{k}"][i] + f * d[f"QSJ_{k}"][i + 1] for k in range(1, 5)])
        q /= np.linalg.norm(q)
        pos = np.array([(1 - f) * float(d[f"POS_{c}"][i]) + f * float(d[f"POS_{c}"][i + 1])
                        for c in "XYZ"])
    return quaternion_matrix(q), pos


def fermi_lead(met):
    """How much earlier light from NGC 4993 reaches Fermi than the Earth's centre (s)."""
    _, pos = spacecraft_state(met)
    return float(pos @ radec_vector(config.SOURCE_RA_DEG, config.SOURCE_DEC_DEG) / dets.C_SI)


def geometry(trig_met):
    rot, pos = spacecraft_state(trig_met)
    src = radec_vector(config.SOURCE_RA_DEG, config.SOURCE_DEC_DEG)
    src_sc = rot.T @ src
    theta = float(np.degrees(np.arccos(src_sc[2])))
    phi = float(np.degrees(np.arctan2(src_sc[1], src_sc[0])) % 360)
    angles = {}
    for det, (az, zen) in NAI_AXES_DEG.items():
        a, z = np.radians(az), np.radians(zen)
        axis = np.array([np.sin(z) * np.cos(a), np.sin(z) * np.sin(a), np.cos(z)])
        angles[det] = float(np.degrees(np.arccos(np.clip(axis @ src_sc, -1, 1))))
    earth_dir = -pos / np.linalg.norm(pos)
    r_earth = 6378.137e3
    earth_radius_deg = float(np.degrees(np.arcsin(r_earth / np.linalg.norm(pos))))
    source_from_earth_deg = float(np.degrees(np.arccos(earth_dir @ src)))
    with fits.open(fetch_data.gbm_path("tcat", "all", "v03")) as h:
        hd = h[0].header
        tcat = {k: hd.get(k) for k in ("RA_SCX", "DEC_SCX", "RA_SCZ", "DEC_SCZ", "THETA", "PHI")}
    return dict(
        sc_z_radec=vector_radec(rot[:, 2]), sc_x_radec=vector_radec(rot[:, 0]),
        source_theta_deg=theta, source_phi_deg=phi, detector_angles_deg=angles,
        altitude_km=float(np.linalg.norm(pos) / 1e3 - 6371.0),
        earth_angular_radius_deg=earth_radius_deg,
        source_angle_from_earth_centre_deg=source_from_earth_deg,
        source_occulted=bool(source_from_earth_deg < earth_radius_deg),
        # light reaches Fermi (r.n)/c before it reaches the Earth's centre; Fermi
        # moves ~7.5 km/s along the line of sight, so this drifts 25 us per second
        fermi_lead_at_trigger_s=float(pos @ src / dets.C_SI),
        fermi_lead_at_gw_time_s=fermi_lead(config.GRB_PAPER["t0_gw_gps"] - MET_TO_GPS),
        tcat=tcat,
    )


# --------------------------------------------------------------------------- fits

def fit_background(edges, counts, windows, order):
    """Poisson maximum-likelihood polynomial background rate (counts/s) in t."""
    centres = 0.5 * (edges[1:] + edges[:-1])
    width = np.diff(edges)
    sel = np.zeros(len(centres), bool)
    for lo, hi in windows:
        sel |= (centres >= lo) & (centres < hi)
    x, n, w = centres[sel], counts[sel], width[sel]
    scale = 40.0
    coeffs0 = np.zeros(order + 1)
    coeffs0[0] = n.sum() / w.sum()

    def rate(c, t):
        return np.polynomial.polynomial.polyval(t / scale, c)

    def nll(c):
        mu = rate(c, x) * w
        if np.any(mu <= 0):
            return 1e30
        return float(np.sum(mu - n * np.log(mu)))

    r = minimize(nll, coeffs0, method="Nelder-Mead",
                 options=dict(xatol=1e-8, fatol=1e-8, maxiter=20000, maxfev=20000))
    c = r.x
    return lambda t: rate(c, np.asarray(t, float)), c


def norris(t, amp, t_peak, s_rise, s_decay, nu=config.GBM_PULSE_NU):
    t = np.asarray(t, float)
    before = t < t_peak
    out = np.empty_like(t)
    out[before] = np.exp(-(((t_peak - t[before]) / s_rise) ** nu))
    out[~before] = np.exp(-(((t[~before] - t_peak) / s_decay) ** nu))
    return amp * out


def onset_time(t_peak, s_rise, nu=config.GBM_PULSE_NU, fraction=config.GBM_ONSET_FRACTION):
    """Time the rising pulse reaches ``fraction`` of its peak."""
    return t_peak - s_rise * np.log(1.0 / fraction) ** (1.0 / nu)


class PulseLikelihood:
    """Poisson likelihood of binned counts for background + Norris pulse."""

    SUB = 8   # sub-samples per bin for the model integral

    def __init__(self, edges, counts, bkg_rate):
        self.edges = edges
        self.counts = counts
        w = np.diff(edges)
        self.width = w
        sub = (np.arange(self.SUB) + 0.5) / self.SUB
        self.t_sub = edges[:-1, None] + w[:, None] * sub[None, :]
        self.bkg = bkg_rate(0.5 * (edges[1:] + edges[:-1])) * w

    def model(self, p):
        amp, t_peak, s_rise, s_decay = p
        pulse = norris(self.t_sub.ravel(), amp, t_peak, s_rise, s_decay).reshape(self.t_sub.shape)
        return self.bkg + pulse.mean(axis=1) * self.width

    def log_prob(self, p):
        amp, t_peak, s_rise, s_decay = p
        if amp <= 0 or not (-1.5 < t_peak < 1.5) or not (0.005 < s_rise < 2.0) \
                or not (0.005 < s_decay < 2.0):
            return -np.inf
        mu = self.model(p)
        return float(np.sum(self.counts * np.log(mu) - mu))


def fit_pulse(times, band_label, *, n_walkers=32, n_steps=6000, burn=2000):
    lo, hi = config.GBM_FIT_WINDOW_S
    # background from 1.024 s bins either side of the burst
    edges_b, counts_b = light_curve(times, -45.0, 45.0, 1.024)
    bkg_rate, bkg_coeffs = fit_background(edges_b, counts_b, config.GBM_BKG_WINDOWS_S,
                                          config.GBM_BKG_ORDER)
    edges, counts = light_curve(times, lo, hi, config.GBM_PULSE_BIN_S)
    like = PulseLikelihood(edges, counts, bkg_rate)
    p0 = np.array([np.max(counts - like.bkg) / config.GBM_PULSE_BIN_S, -0.1, 0.13, 0.3])
    r = minimize(lambda p: -like.log_prob(p), p0, method="Nelder-Mead",
                 options=dict(xatol=1e-6, fatol=1e-6, maxiter=20000))
    best = r.x
    # chi-squared of the best fit (Pearson, as a goodness-of-fit summary)
    mu = like.model(best)
    chi2 = float(np.sum((counts - mu) ** 2 / mu))
    dof = len(counts) - 4

    rng = np.random.default_rng(SEED)
    start = best * (1 + 1e-3 * rng.standard_normal((n_walkers, 4)))
    sampler = emcee.EnsembleSampler(n_walkers, 4, like.log_prob)
    sampler.random_state = np.random.RandomState(SEED).get_state()
    sampler.run_mcmc(start, n_steps, progress=False)
    chain = sampler.get_chain(discard=burn, flat=True)
    t_start = onset_time(chain[:, 1], chain[:, 2])

    def summary(x):
        q16, q50, q84 = np.percentile(x, [16, 50, 84])
        return dict(median=float(q50), lo=float(q50 - q16), hi=float(q84 - q50),
                    mean=float(np.mean(x)), std=float(np.std(x)))

    # significance of the pulse: likelihood ratio against background only
    ll_bkg = float(np.sum(counts * np.log(like.bkg) - like.bkg))
    ts = 2.0 * (like.log_prob(best) - ll_bkg)
    return dict(
        band=band_label, best=dict(amp=best[0], t_peak=best[1], s_rise=best[2], s_decay=best[3],
                                   t_start=float(onset_time(best[1], best[2]))),
        chi2=chi2, dof=dof,
        t_peak=summary(chain[:, 1]), s_rise=summary(chain[:, 2]), s_decay=summary(chain[:, 3]),
        amp=summary(chain[:, 0]), t_start=summary(t_start),
        acceptance=float(np.mean(sampler.acceptance_fraction)),
        likelihood_ratio_ts=ts,
        background_coeffs=bkg_coeffs.tolist(),
        _chain=chain[::20], _edges=edges, _counts=counts, _bkg=like.bkg,
        _model=mu)


def analyse(gw_geocentre_gps=None):
    check_met_offset()
    out = {}
    curves = {}
    times_50_300, trig = event_times(config.GBM_NAI, config.GBM_BAND_KEV)
    out["trigger_met"] = trig
    out["trigger_gps"] = trig + MET_TO_GPS
    out["trigger_utc"] = Time(out["trigger_gps"], format="gps").utc.isot
    out["geometry"] = geometry(trig)
    fits_ = {}
    for label, band in (("50-300keV", config.GBM_BAND_KEV), ("10-300keV", config.GBM_WIDE_BAND_KEV)):
        times, _ = event_times(config.GBM_NAI, band)
        f = fit_pulse(times, label)
        for k in ("_chain", "_edges", "_counts", "_bkg", "_model"):
            curves[f"{label}{k}"] = f.pop(k)
        fits_[label] = f
        print(f"  GBM {label}: t_peak {f['t_peak']['median'] * 1e3:+.0f} ms,"
              f" s_rise {f['s_rise']['median'] * 1e3:.0f}, s_decay {f['s_decay']['median'] * 1e3:.0f},"
              f" t_start {f['t_start']['median'] * 1e3:+.0f} +{f['t_start']['hi'] * 1e3:.0f}"
              f" -{f['t_start']['lo'] * 1e3:.0f} ms; chi2 {f['chi2']:.0f}/{f['dof']}")
    out["pulse"] = fits_
    # display light curves (256 ms) in three bands, with their backgrounds
    for label, band in (("50-300keV", config.GBM_BAND_KEV), ("10-50keV", config.GBM_SOFT_BAND_KEV),
                        ("10-300keV", config.GBM_WIDE_BAND_KEV)):
        times, _ = event_times(config.GBM_NAI, band)
        edges, counts = light_curve(times, -10.0, 10.0, config.GBM_DISPLAY_BIN_S)
        eb, cb = light_curve(times, -45.0, 45.0, 1.024)
        bkg_rate, _ = fit_background(eb, cb, config.GBM_BKG_WINDOWS_S, config.GBM_BKG_ORDER)
        curves[f"display_{label}_edges"] = edges
        curves[f"display_{label}_counts"] = counts
        curves[f"display_{label}_bkg"] = bkg_rate(0.5 * (edges[1:] + edges[:-1])) * np.diff(edges)

    # the onset referred to the Earth's centre (Fermi's lead taken when the
    # gamma rays arrived, i.e. at the onset), then the delay after the merger
    onsets = {}
    for label, f in fits_.items():
        onset_gps = out["trigger_gps"] + f["t_start"]["median"]
        lead = fermi_lead(onset_gps - MET_TO_GPS)
        onsets[label] = dict(fermi_lead_s=lead, onset_fermi_gps=onset_gps,
                             onset_geocentre_gps=onset_gps + lead,
                             onset_err_s=0.5 * (f["t_start"]["lo"] + f["t_start"]["hi"]))
    out["onset"] = onsets
    if gw_geocentre_gps is None:
        gw_geocentre_gps, gw_err = config.GRB_PAPER["t0_gw_gps"], config.GRB_PAPER["t0_gw_err"]
    else:
        gw_err = 0.0
    out["gw_geocentre_gps_used"] = gw_geocentre_gps
    out["delay"] = delays_after(out, gw_geocentre_gps, gw_err)
    np.savez_compressed(config.DERIVED_DIR / "gbm_curves.npz", **curves)
    OUT_JSON.write_text(json.dumps(out, indent=1, default=float))
    return out


def delays_after(res, t0_gw_gps, t0_gw_err_s=0.0):
    """Gamma-ray onset (at the Earth's centre) minus the GW merger time, per band."""
    return {label: dict(delay_s=o["onset_geocentre_gps"] - t0_gw_gps,
                        delay_err_s=float(np.hypot(o["onset_err_s"], t0_gw_err_s)))
            for label, o in res["onset"].items()}


def load():
    """The saved result of analyse() (run it first)."""
    return json.loads(OUT_JSON.read_text())


if __name__ == "__main__":
    res = analyse()
    print(json.dumps({k: v for k, v in res.items() if k != "pulse"}, indent=1, default=float))
