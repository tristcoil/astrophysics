"""Measurements for the figures and the results file.

- Time-frequency maps (Q-transforms) of the three detectors around the merger,
  and of Livingston before and after the glitch was subtracted.
- The Livingston glitch as a time series: the data, BayesWave's glitch model
  and the gate the 2017 searches used instead.
- Detector responses at NGC 4993: Virgo's blind spot in numbers, and sky maps
  of each detector's sensitivity at the moment of the merger.
- Expected (optimal) and matched-filter SNR in each detector, drawn from the
  parameter-estimation posterior.
- Sky areas from the free-sky parameter estimation with and without Virgo.
- Tidal deformability with the papers' flat prior on Lambda-tilde.
- results.json: every number, each next to the published value it is checked
  against.

Run: python analysis.py   (after search.py, pe.py, gbm.py, siren.py, fundamental.py)
"""

from __future__ import annotations

import json
import time

import numpy as np

import config
import detectors as dets
import search
import signal_processing as sp
import strain

QT_PATH = config.DERIVED_DIR / "qtransforms.npz"
GLITCH_PATH = config.DERIVED_DIR / "glitch_timeseries.npz"
SKYRESP_PATH = config.DERIVED_DIR / "sky_response.npz"
SNR_PATH = config.DERIVED_DIR / "expected_snr.npz"
SKYMAP_PATH = config.DERIVED_DIR / "skymaps.npz"

RA0 = np.radians(config.SOURCE_RA_DEG)
DEC0 = np.radians(config.SOURCE_DEC_DEG)


def _search():
    return json.loads((config.DERIVED_DIR / "search.json").read_text())


def merger_times():
    """Each detector's merger (template coalescence) time from the search."""
    s = _search()["clean"]["detectors"]
    return {ifo: s[ifo]["gps"] for ifo in config.DETECTORS}


# --------------------------------------------------------------------------- time-frequency

def _whitened(version, ifo, gps0, duration):
    s = strain.load(version, ifo)
    x = np.asarray(s.segment(gps0, duration), float)
    f, p, _ = strain.psd(version, ifo)
    return sp.whiten(x, s.fs, f, p, taper_alpha=config.FILTER_TAPER_ALPHA), s.fs


def qtransform_maps():
    """Q-transforms: the chirp in each detector (cleaned data), Livingston with
    the glitch still in (GWTC-1 release, same calibration), and a short-window
    zoom on the glitch with a lower Q, which suits a short burst."""
    t_m = merger_times()
    gps0 = search.SEGMENT_GPS
    dur = search.SEGMENT_S
    out = {}
    jobs = [("H1", "clean", "H1", config.Q_VALUE, config.Q_FREQ_RANGE_HZ, config.Q_WINDOW_S),
            ("L1", "clean", "L1", config.Q_VALUE, config.Q_FREQ_RANGE_HZ, config.Q_WINDOW_S),
            ("V1", "clean", "V1", config.Q_VALUE, config.Q_FREQ_RANGE_HZ, config.Q_WINDOW_S),
            ("L1_glitch", "gwtc1", "L1", config.Q_VALUE, config.Q_FREQ_RANGE_HZ, config.Q_WINDOW_S),
            ("L1_glitch_zoom", "gwtc1", "L1", 8.0, (24.0, 1024.0), (-3.0, 0.5)),
            ("L1_clean_zoom", "clean", "L1", 8.0, (24.0, 1024.0), (-3.0, 0.5))]
    cache = {}
    for key, version, ifo, q, fr, win in jobs:
        if (version, ifo) not in cache:
            cache[(version, ifo)] = _whitened(version, ifo, gps0, dur)
        white, fs = cache[(version, ifo)]
        plane = sp.q_transform(white, fs, q=q, f_range=fr, mismatch=config.Q_MISMATCH,
                               time_step=1e-2 if win[1] - win[0] > 10 else 2e-3,
                               t_ref=t_m[ifo] - gps0, out_window=win)
        out[f"{key}_t"] = plane.times.astype(np.float32)
        out[f"{key}_f"] = plane.frequencies.astype(np.float32)
        out[f"{key}_e"] = plane.energy.astype(np.float32)
        out[f"{key}_q"] = np.float32(q)
    np.savez_compressed(QT_PATH, **out)
    return out


def glitch_timeseries(half_window=(-2.5, 0.6)):
    """Livingston around the glitch, band-passed 30 Hz - 2 kHz as in the PRL's
    Figure 2: the GWTC-1 strain (glitch in), BayesWave's glitch model, the
    cleaned strain, and the 2017 searches' inverse-Tukey gate."""
    t_l1 = merger_times()["L1"]
    raw = strain.load("gwtc1", "L1")
    clean = strain.load("clean", "L1")
    g0, glitch = strain.glitch_model_4k()
    fs = raw.fs
    pad = 8.0
    a, b = t_l1 + half_window[0] - pad, t_l1 + half_window[1] + pad
    n = int(round((b - a) * fs))

    def cut(x, x0):
        i = int(round((a - x0) * fs))
        return np.asarray(x[i:i + n], float)

    lo, hi = config.FIG2_BAND_HZ
    hi = min(hi, 0.45 * fs)
    seg_raw = sp.bandpass(cut(raw.x, raw.gps_start), fs, lo, hi)
    seg_clean = sp.bandpass(cut(clean.x, clean.gps_start), fs, lo, hi)
    seg_glitch = sp.bandpass(cut(glitch, g0), fs, lo, hi)
    t = a + np.arange(n) / fs - t_l1
    gate = sp.inverse_tukey(n, fs, (config.GLITCH_GPS - a) * fs, config.GATE_ZERO_HALF_S,
                            config.GATE_TAPER_S)
    keep = (t >= half_window[0]) & (t <= half_window[1])
    out = dict(t=t[keep], raw=seg_raw[keep], clean=seg_clean[keep], glitch=seg_glitch[keep],
               gate=gate[keep], glitch_gps=config.GLITCH_GPS, t_l1=t_l1, band=(lo, hi))
    np.savez_compressed(GLITCH_PATH, **out)
    return out


# --------------------------------------------------------------------------- detector responses

def response_at_source():
    """|F| = sqrt(F+^2 + Fx^2) (independent of polarization angle) for each
    detector at NGC 4993 at the moment of the merger, compared with the sky
    average, and the fraction of the sky where each detector does worse."""
    gmst = dets.gmst(config.EVENT_GPS)
    ra = np.linspace(0, 2 * np.pi, 721)
    dec = np.arcsin(np.linspace(-1, 1, 361))          # equal-area rows
    rr, dd = np.meshgrid(ra, dec)
    out, maps = {}, {}
    for ifo in config.DETECTORS:
        fp, fc = dets.antenna_pattern(ifo, RA0, DEC0, 0.0, gmst)
        amp = float(np.hypot(fp, fc))
        mp, mc = dets.antenna_pattern(ifo, rr, dd, 0.0, gmst)
        m = np.hypot(mp, mc)
        maps[ifo] = m.astype(np.float32)
        out[ifo] = dict(f_plus_psi0=float(fp), f_cross_psi0=float(fc), response=amp,
                        sky_rms=float(np.sqrt(np.mean(m ** 2))),
                        fraction_of_sky_worse=float(np.mean(m < amp)),
                        time_delay_from_geocentre_ms=1e3 * float(
                            dets.time_delay_from_geocenter(ifo, RA0, DEC0, gmst)))
    np.savez_compressed(SKYRESP_PATH, ra=ra, dec=dec, **maps)
    out["sky_rms_theory"] = float(np.sqrt(2.0 / 5.0))
    return out


def expected_snrs(n=400, seed=7):
    """Posterior-predictive SNRs: for posterior samples of the fixed-sky run,
    the optimal SNR sqrt(<h,h>) each detector should have seen, and the
    matched-filter SNR |<d,h>|/sqrt(<h,h>) it did see."""
    import pe

    path = config.DERIVED_DIR / "pe_fixed_sky.npz"
    if not path.exists():
        return None
    z = np.load(path)
    fj = json.loads((config.DERIVED_DIR / "pe_fiducial.json").read_text())
    model = pe.Model("clean")
    model.fiducial = {"t_l1_seg": fj["t_l1_seg"]}
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(z["mchirp"]), size=min(n, len(z["mchirp"])), replace=False)
    names = pe.PARAMS_FIXED_SKY
    opt = {ifo: [] for ifo in model.fds}
    mf = {ifo: [] for ifo in model.fds}
    for i in idx:
        th = np.array([z[k][i] for k in names])
        hs = model.strains(th, model.freqs)
        for ifo, fd in model.fds.items():
            h = hs[ifo]
            hh = 4 * fd.df * np.sum((h.real ** 2 + h.imag ** 2) * fd.inv_psd)
            dh = 4 * fd.df * np.sum(fd.data_fd * np.conj(h) * fd.inv_psd)
            opt[ifo].append(np.sqrt(hh))
            mf[ifo].append(abs(dh) / np.sqrt(hh))
    arrays = {f"{k}_optimal": np.array(v) for k, v in opt.items()}
    arrays.update({f"{k}_matched": np.array(v) for k, v in mf.items()})
    np.savez_compressed(SNR_PATH, **arrays)
    summ = {}
    for ifo in model.fds:
        o, m = np.array(opt[ifo]), np.array(mf[ifo])
        summ[ifo] = dict(optimal_median=float(np.median(o)), optimal_90=[float(x) for x in np.percentile(o, [5, 95])],
                         matched_median=float(np.median(m)), matched_90=[float(x) for x in np.percentile(m, [5, 95])])
    net = np.sqrt(sum(np.array(opt[i]) ** 2 for i in model.fds))
    summ["network_optimal_median"] = float(np.median(net))
    summ["n_samples"] = int(len(idx))
    return summ


# --------------------------------------------------------------------------- sky localisation

def credible_areas(ra, dec, *, nside=128, smooth_deg=0.5, levels=(0.5, 0.9)):
    """Credible areas (deg^2) from sky samples: a HEALPix histogram smoothed
    with a Gaussian beam of ``smooth_deg``, then the smallest set of pixels
    holding each probability. Also where AT 2017gfo falls: the probability
    enclosed by pixels denser than its own (its credible level) and the
    area searched before reaching it."""
    import healpy as hp

    npix = hp.nside2npix(nside)
    pix = hp.ang2pix(nside, 0.5 * np.pi - np.asarray(dec), np.asarray(ra))
    m = np.bincount(pix, minlength=npix).astype(float)
    m = hp.smoothing(m, sigma=np.radians(smooth_deg))
    m = np.clip(m, 0.0, None)
    m /= m.sum()
    order = np.argsort(m)[::-1]
    cum = np.cumsum(m[order])
    pix_area = hp.nside2pixarea(nside, degrees=True)
    areas = {f"area_{int(100 * lv)}_deg2": float((np.searchsorted(cum, lv) + 1) * pix_area) for lv in levels}
    src = hp.ang2pix(nside, 0.5 * np.pi - DEC0, RA0)
    rank = int(np.nonzero(order == src)[0][0])
    areas["source_credible_level"] = float(cum[rank])
    areas["source_searched_area_deg2"] = float((rank + 1) * pix_area)
    areas["nside"], areas["smooth_deg"] = nside, smooth_deg
    return areas, m.astype(np.float32)


def sky_localisation():
    out, maps = {}, {}
    for tag in ("free_sky", "free_sky_hl"):
        path = config.DERIVED_DIR / f"pe_{tag}.npz"
        if not path.exists():
            continue
        z = np.load(path)
        a, m = credible_areas(z["ra"], z["dec"])
        a["n_samples"] = int(len(z["ra"]))
        a["distance_median_mpc"] = float(np.median(z["distance"]))
        out[tag] = a
        maps[tag] = m
    if maps:
        np.savez_compressed(SKYMAP_PATH, **maps)
    return out


# --------------------------------------------------------------------------- tides

def lambda_tilde_prior_density(lt, m1, m2, lam_max):
    """Prior density of Lambda-tilde induced by Lambda1, Lambda2 ~ U[0, lam_max]
    at fixed masses. Lambda-tilde = A Lambda1 + B Lambda2 exactly (Flanagan &
    Hinderer 2008; Favata 2014), so its density is the convolution of two
    uniform densities: a trapezoid rising linearly from zero."""
    mt = m1 + m2
    a = 16.0 / 13.0 * (m1 + 12 * m2) * m1 ** 4 / mt ** 5
    b = 16.0 / 13.0 * (m2 + 12 * m1) * m2 ** 4 / mt ** 5
    lo, hi = np.minimum(a, b) * lam_max, np.maximum(a, b) * lam_max
    top = (a + b) * lam_max
    x = np.asarray(lt, float)
    norm = a * b * lam_max ** 2
    return np.where(x < lo, x / norm, np.where(x < hi, lo / norm, np.clip(top - x, 0, None) / norm))


def lambda_tilde_flat_prior():
    """Lambda-tilde with the papers' convention: the posterior from flat
    (Lambda1, Lambda2) priors divided by the Lambda-tilde prior those induce,
    which falls to zero at Lambda-tilde = 0 (PRX 9, 011001, Sec. III D)."""
    path = config.DERIVED_DIR / "pe_fixed_sky.npz"
    if not path.exists():
        return None
    import pe

    z = np.load(path)
    lt = z["lambda_tilde"]
    w = 1.0 / lambda_tilde_prior_density(lt, z["m1_det"], z["m2_det"], pe.LAMBDA_MAX)
    w /= w.sum()
    order = np.argsort(lt)
    cw = np.cumsum(w[order])
    q = lambda p: float(lt[order][np.searchsorted(cw, p)])
    # 90% HPD from a weighted histogram on a fine grid
    grid = np.linspace(0, 3000, 3001)
    h, _ = np.histogram(lt, bins=np.append(grid, 3001), weights=w)
    from scipy.ndimage import gaussian_filter1d
    h = gaussian_filter1d(h, 25)
    o = np.argsort(h)[::-1]
    c = np.cumsum(h[o]) / h.sum()
    inside = o[:np.searchsorted(c, 0.9) + 1]
    return dict(median=q(0.5), symmetric_90=(q(0.05), q(0.95)),
                hpd_90=(float(grid[inside].min()), float(grid[inside].max())),
                upper_90=q(0.9),
                flat_lambda12_median=float(np.median(lt)),
                flat_lambda12_upper_90=float(np.percentile(lt, 90)))


def psd_comparison():
    """Our median-Welch noise spectra against LIGO/Virgo's own: the BayesWave
    on-source median PSDs released with PRX 9, 011001 (LIGO-P1800061).

    For a TaylorF2 signal (|h(f)|^2 ~ f^-7/3 up to the ISCO) the optimal SNR is
    proportional to sqrt(integral f^-7/3 / S(f) df), so the ratio of those
    integrals says how much our SNRs would change with the papers' spectra. The
    search's matched-filter SNRs are then rescaled detector by detector.
    """
    path = config.PE_DIR / "GW170817_PSDs.dat"
    if not path.exists():
        return None
    import waveforms as W

    with open(path) as fh:
        header = fh.readline()
    cols = {"H1": "LIGO_Hanford", "L1": "LIGO_Livingston", "V1": "Virgo"}
    names = [c.strip() for c in header.lstrip("#").split("\t")]
    bw = np.loadtxt(path, comments="#")
    fb = bw[:, 0]
    srch = _search()["clean"]
    m1, m2 = W.masses_from_mchirp_eta(srch["best_template"]["mchirp"], srch["best_template"]["eta"])
    f_isco = float(W.f_isco(m1 + m2))
    w = fb ** (-7.0 / 3.0)
    bands = {"23 Hz-ISCO": (config.F_LOW_HZ, f_isco), "23-100 Hz": (config.F_LOW_HZ, 100.0),
             "100-500 Hz": (100.0, 500.0), "500 Hz-ISCO": (500.0, f_isco)}
    ratio, rescaled = {}, {}
    for ifo in config.DETECTORS:
        k = next(i for i, n in enumerate(names) if n.startswith(cols[ifo]))
        f, p, _ = strain.psd("clean", ifo)
        ours = np.interp(fb, f, p)
        ratio[ifo] = {}
        for name, (lo, hi) in bands.items():
            s = (fb >= lo) & (fb <= hi)
            ratio[ifo][name] = float(np.sqrt(np.trapezoid(w[s] / ours[s], fb[s])
                                             / np.trapezoid(w[s] / bw[s, k], fb[s])))
        rescaled[ifo] = srch["detectors"][ifo]["snr"] / ratio[ifo]["23 Hz-ISCO"]
    return dict(source="LIGO-P1800061, GW170817_PSDs.dat (BayesWave on-source median PSDs)",
                f_isco_hz=f_isco, snr_ratio_ours_over_bayeswave=ratio, search_snr_rescaled=rescaled,
                network_snr_rescaled=float(np.sqrt(sum(v ** 2 for v in rescaled.values()))))


# --------------------------------------------------------------------------- results

def _check(name, ours, published, ok, note=""):
    return dict(quantity=name, ours=ours, published=published, agrees=bool(ok), note=note)


def _interval(x, lo=5, hi=95):
    q = np.percentile(x, [lo, 50, hi])
    return [float(q[1]), float(q[2] - q[1]), float(q[1] - q[0])]


def assemble(extra):
    """Collect every stage's output into data/results.json with the checks."""
    d = config.DERIVED_DIR
    srch = _search()
    gbm = json.loads((d / "gbm.json").read_text())
    siren = json.loads((d / "siren.json").read_text())
    fund = json.loads((d / "fundamental.json").read_text())
    psd_h = {}
    for version in config.STRAIN_VERSIONS:
        for ifo in config.DETECTORS:
            f, p, nseg = strain.psd(version, ifo)
            psd_h[f"{version}_{ifo}"] = float(sp.horizon_distance_mpc(f, p, 1.4, 1.4, f_low=10.0))
    res = dict(event=config.EVENT_NAME, generated=time.strftime("%Y-%m-%d"), horizons_mpc=psd_h,
               search=srch, gbm={k: v for k, v in gbm.items() if k != "pulse"},
               gbm_pulse=gbm["pulse"], siren=siren, fundamental=fund, **extra)
    for name in ("pe_fixed_sky", "pe_free_sky", "pe_free_sky_hl", "frame_validation", "crosscheck_lal"):
        p = d / f"{name}.json"
        if p.exists():
            res[name] = json.loads(p.read_text())
    pe_path = d / "pe_fixed_sky.npz"
    if pe_path.exists():
        z = np.load(pe_path)
        res["pe_summary"] = {k: _interval(z[k]) for k in
                             ("mchirp", "q", "m1_det", "m2_det", "chi_eff", "lambda_tilde", "distance",
                              "cos_iota")}
        res["pe_summary"]["theta_jn_deg"] = _interval(np.degrees(np.arccos(z["cos_iota"])))
        res["pe_summary"]["q_lower_90"] = float(np.percentile(z["q"], 10))
        res["pe_summary"]["t_geocentre_gps"] = [float(np.median(z["t_geocentre_gps"])),
                                                float(np.std(z["t_geocentre_gps"]))]

    # -------------------------------------------------- checks against the papers
    c = []
    cl = srch["clean"]
    c.append(_check("network SNR (cleaned data)", round(cl["network_snr"], 2), config.PRL["network_snr"],
                    abs(cl["network_snr"] - config.PRL["network_snr"]) < 1.5,
                    "GWTC-1 pipelines: GstLAL 33.0, PyCBC 30.9"))
    for ifo in config.DETECTORS:
        c.append(_check(f"{ifo} SNR (cleaned data)", round(cl["detectors"][ifo]["snr"], 2),
                        config.PRL["snr"][ifo], abs(cl["detectors"][ifo]["snr"] - config.PRL["snr"][ifo]) < 1.5))
    pc = res.get("psd_comparison")
    if pc:
        c.append(_check("network SNR with LIGO/Virgo's noise spectra", round(pc["network_snr_rescaled"], 2),
                        config.PRL["network_snr"], abs(pc["network_snr_rescaled"] - config.PRL["network_snr"]) < 1.0,
                        "our SNRs rescaled to the BayesWave PSDs of PRX 9, 011001"))
    c.append(_check("detector-frame chirp mass, search (Msun)", round(cl["best_template"]["mchirp"], 5),
                    config.PRL["mchirp_det"], abs(cl["best_template"]["mchirp"] - config.PRL["mchirp_det"]) < 0.0008,
                    "PRL: 1.1977 +0.0008 -0.0003 (90%)"))
    if "pe_summary" in res:
        ps = res["pe_summary"]
        c.append(_check("detector-frame chirp mass, PE (Msun)", [round(x, 5) for x in ps["mchirp"]],
                        list(config.PRX["mchirp_det_low_spin"]),
                        abs(ps["mchirp"][0] - config.PRX["mchirp_det_low_spin"][0]) < 0.0002,
                        "median, +95%, -5%; PRX low spin"))
        c.append(_check("inclination theta_JN (deg)", [round(x, 1) for x in ps["theta_jn_deg"]],
                        list(config.PRX["theta_jn_low_spin_deg"]),
                        abs(ps["theta_jn_deg"][0] - config.PRX["theta_jn_low_spin_deg"][0]) < 5, "low spin"))
        c.append(_check("luminosity distance (Mpc)", [round(x, 1) for x in ps["distance"]],
                        list(config.PRX["distance_low_spin"]),
                        abs(ps["distance"][0] - config.PRX["distance_low_spin"][0]) < 4,
                        "TaylorF2 amplitude puts it ~2.8% farther than PhenomPNRT (crosscheck_lal.py)"))
        c.append(_check("mass ratio q, 90% lower bound", round(ps["q_lower_90"], 3),
                        config.PRX["q_low_spin_range"][0],
                        abs(ps["q_lower_90"] - config.PRX["q_low_spin_range"][0]) < 0.05))
    hz = res["horizons_mpc"]
    for ifo in config.DETECTORS:
        c.append(_check(f"{ifo} horizon, August 2017 calibration (Mpc)", round(hz[f"c00_{ifo}"], 1),
                        config.PRL["horizon_mpc"][ifo],
                        abs(hz[f"c00_{ifo}"] / config.PRL["horizon_mpc"][ifo] - 1) < 0.05))
    gain = hz["gwtc1_H1"] / hz["c00_H1"] - 1
    c.append(_check("H1 range gain from noise subtraction", round(gain, 3), config.PRL["h1_cleaning_gain"],
                    abs(gain - config.PRL["h1_cleaning_gain"]) < 0.03))
    p50 = gbm["pulse"]["50-300keV"]
    c.append(_check("GBM pulse start, 50-300 keV (ms from trigger)", round(1e3 * p50["t_start"]["median"]),
                    config.GBM_PAPER["t_start_ms"][0],
                    abs(1e3 * p50["t_start"]["median"] - config.GBM_PAPER["t_start_ms"][0]) < config.GBM_PAPER["t_start_ms"][1]))
    dl = fund["cases"]["time_paper__distance_paper"]
    c.append(_check("gamma-ray delay after the merger (s)", [round(dl["delay_s"], 3), round(dl["delay_err_s"], 3)],
                    [config.GRB_PAPER["delay_s"], config.GRB_PAPER["delay_err_s"]],
                    abs(dl["delay_s"] - config.GRB_PAPER["delay_s"]) < config.GRB_PAPER["delay_err_s"]))
    c.append(_check("Fermi ahead of the geocentre at the GW time (ms)",
                    round(1e3 * gbm["geometry"]["fermi_lead_at_gw_time_s"], 3),
                    1e3 * config.GRB_PAPER["fermi_ahead_of_geocentre_s"],
                    abs(gbm["geometry"]["fermi_lead_at_gw_time_s"] - config.GRB_PAPER["fermi_ahead_of_geocentre_s"]) < 1e-5))
    dv = fund["cases"]["time_pe__distance_paper" if "time_pe__distance_paper" in fund["cases"]
                      else "time_paper__distance_paper"]["dv_over_v"]
    c.append(_check("speed of gravity minus light, (v_GW - v_EM)/v_EM", [float(f"{x:.2g}") for x in dv],
                    [config.GRB_PAPER["dv_lower"], config.GRB_PAPER["dv_upper"]],
                    abs(dv[0] / config.GRB_PAPER["dv_lower"] - 1) < 0.1 and abs(dv[1] / config.GRB_PAPER["dv_upper"] - 1) < 0.1))
    dg = fund["cases"]["time_paper__distance_paper"]["delta_gamma"]
    c.append(_check("Shapiro delay, gamma_GW - gamma_EM", [float(f"{x:.2g}") for x in dg],
                    [config.GRB_PAPER["dgamma_lower"], config.GRB_PAPER["dgamma_upper"]],
                    abs(dg[0] / config.GRB_PAPER["dgamma_lower"] - 1) < 0.1 and abs(dg[1] / config.GRB_PAPER["dgamma_upper"] - 1) < 0.1))
    ps0 = siren["paper_samples"]["canonical"]
    c.append(_check("H0 from the paper's own samples, MAP (km/s/Mpc)",
                    [round(ps0["map"], 1), round(ps0["map_plus_68"], 1), round(ps0["map_minus_68"], 1)],
                    [config.H0_PAPER["h0_map"], config.H0_PAPER["h0_plus"], config.H0_PAPER["h0_minus"]],
                    abs(ps0["map"] - config.H0_PAPER["h0_map"]) < 1.0, "MAP from a kernel density estimate"))
    hs = siren["sets"]["prx_high_spin"]["h0"]
    c.append(_check("H0 recipe on PRX high-spin samples, median (km/s/Mpc)",
                    [round(hs["canonical"]["median"], 1), round(hs["canonical"]["median_plus_68"], 1),
                     round(hs["canonical"]["median_minus_68"], 1)],
                    list(config.JET_PAPER["h0_gw_only_high_spin"]),
                    abs(hs["canonical"]["median"] - config.JET_PAPER["h0_gw_only_high_spin"][0]) < 1.0,
                    "Hotokezaka et al. 2019, GW only"))
    c.append(_check("H0 with the jet's viewing angle, PRX high spin (km/s/Mpc)",
                    [round(hs["jet"]["median"], 1), round(hs["jet"]["median_plus_68"], 1),
                     round(hs["jet"]["median_minus_68"], 1)],
                    list(config.JET_PAPER["h0_hydro_jet"]),
                    abs(hs["jet"]["median"] - config.JET_PAPER["h0_hydro_jet"][0]) < 1.0,
                    "Hotokezaka et al. 2019, hydrodynamic-jet band"))
    if "ours" in siren["sets"]:
        oa = siren["sets"]["ours_amp"]["h0"]["canonical"]
        c.append(_check("H0 from our own PE, MAP (km/s/Mpc)",
                        [round(oa["map"], 1), round(oa["map_plus_68"], 1), round(oa["map_minus_68"], 1)],
                        [config.H0_PAPER["h0_map"], config.H0_PAPER["h0_plus"], config.H0_PAPER["h0_minus"]],
                        abs(oa["map"] - config.H0_PAPER["h0_map"]) < 3.0,
                        "low-spin TaylorF2, distances / amplitude factor; the paper used high-spin precessing samples"))
    sky = res.get("sky_localisation", {})
    if "free_sky" in sky:
        c.append(_check("90% sky area, H1+L1+V1 (deg2)", round(sky["free_sky"]["area_90_deg2"], 1),
                        config.PRL["area_lalinf_deg2"], sky["free_sky"]["area_90_deg2"] < 60,
                        "PRL: 28 (LALInference), 31 (BAYESTAR); GWTC-1: 16 with final Virgo calibration"))
    if "free_sky_hl" in sky:
        c.append(_check("90% sky area, H1+L1 only (deg2)", round(sky["free_sky_hl"]["area_90_deg2"], 1),
                        config.PRL["area_hl_deg2"], 0.5 < sky["free_sky_hl"]["area_90_deg2"] / config.PRL["area_hl_deg2"] < 2,
                        "PRL: 190 (BAYESTAR, rapid localization)"))
    res["checks"] = c
    config.RESULTS_PATH.write_text(json.dumps(res, indent=1, default=float))
    return res


def main():
    t0 = time.time()
    qtransform_maps()
    print(f"  Q-transforms ({time.time() - t0:.0f} s)")
    glitch_timeseries()
    extra = dict(response_at_source=response_at_source())
    for ifo in config.DETECTORS:
        r = extra["response_at_source"][ifo]
        print(f"  {ifo}: |F| at NGC 4993 = {r['response']:.3f} (sky rms {r['sky_rms']:.3f});"
              f" {100 * r['fraction_of_sky_worse']:.0f}% of the sky is worse")
    snr = expected_snrs()
    if snr:
        extra["expected_snr"] = snr
        print("  expected SNR (optimal, median): " + ", ".join(
            f"{i} {snr[i]['optimal_median']:.1f}" for i in config.DETECTORS))
    extra["sky_localisation"] = sky_localisation()
    for k, v in extra["sky_localisation"].items():
        print(f"  {k}: 90% area {v['area_90_deg2']:.0f} deg2, 50% {v['area_50_deg2']:.0f} deg2;"
              f" AT 2017gfo at the {100 * v['source_credible_level']:.0f}% level")
    pc = psd_comparison()
    if pc:
        extra["psd_comparison"] = pc
        print("  SNR with our PSDs / with BayesWave's: " + ", ".join(
            f"{i} {pc['snr_ratio_ours_over_bayeswave'][i]['23 Hz-ISCO']:.3f}" for i in config.DETECTORS)
            + f"; network SNR rescaled {pc['network_snr_rescaled']:.2f}")
    lt = lambda_tilde_flat_prior()
    if lt:
        extra["lambda_tilde_flat_prior"] = lt
        print(f"  Lambda-tilde (flat prior): {lt['median']:.0f}, HPD90 {lt['hpd_90'][0]:.0f}-{lt['hpd_90'][1]:.0f}")
    res = assemble(extra)
    bad = [x for x in res["checks"] if not x["agrees"]]
    print(f"  checks: {len(res['checks']) - len(bad)}/{len(res['checks'])} agree"
          + "".join(f"\n    DIFFERS: {x['quantity']}: ours {x['ours']} vs {x['published']}" for x in bad))
    return res


if __name__ == "__main__":
    main()
