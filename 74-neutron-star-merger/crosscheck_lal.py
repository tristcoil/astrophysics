"""Cross-check this project's own code against LALSuite, the LIGO/Virgo library.

The pipeline itself never imports LALSuite: waveforms, detector responses and
the frame-file reader are written out here from the published formulas. This
script is the independent test that they are right. It needs a Python with
``lalsuite`` installed (``pip install lalsuite``), kept apart from the project's
environment, e.g.::

    python -m venv ~/.cache/c4-lal-venv --system-site-packages
    ~/.cache/c4-lal-venv/bin/pip install lalsuite
    ~/.cache/c4-lal-venv/bin/python crosscheck_lal.py

Checks (each is skipped if its input is missing):

1. TaylorF2 phase coefficients for 3000 random binaries, every spin and tidal
   order, against XLALSimInspiralTaylorF2AlignedPhasing.
2. Whole TaylorF2 waveforms (XLALSimInspiralTaylorF2 and ChooseFDWaveform
   polarizations) including PN-order truncation, reference phase/frequency,
   tides with the universal-relation quadrupole and contact-frequency cutoff.
3. Detector geometry: antenna patterns F+, Fx and arrival-time delays for
   random skies and times, and Greenwich sidereal time
   (XLALComputeDetAMResponse, XLALTimeDelayFromEarthCenter, XLALGreenwichMeanSiderealTime).
4. The GWF frame reader: every channel of the cleaned L1 frame and the 32 s
   GWOSC test frames, read with ``gwf.py`` and with LALFrame.
5. A systematic, not a bug test: TaylorF2 has only the leading-order
   ("Newtonian") amplitude. Fitting LAL's TaylorF2 to IMRPhenomPv2_NRTidal and
   IMRPhenomD_NRTidal signals (whose amplitudes include higher-order terms)
   with our noise spectra measures how much farther TaylorF2 places the source.

Results go to data/derived/crosscheck_lal.json.
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np

import config
import waveforms as wf

try:
    import lal
    import lalsimulation as lalsim
except ImportError:  # pragma: no cover
    sys.exit("crosscheck_lal.py needs LALSuite: run it with a Python that has `lalsuite` installed")

RESULTS = config.DERIVED_DIR / "crosscheck_lal.json"
RNG = np.random.default_rng(20170817)

SPIN_ORDERS = {0: lalsim.SIM_INSPIRAL_SPIN_ORDER_0PN, 3: lalsim.SIM_INSPIRAL_SPIN_ORDER_15PN,
               4: lalsim.SIM_INSPIRAL_SPIN_ORDER_2PN, 5: lalsim.SIM_INSPIRAL_SPIN_ORDER_25PN,
               6: lalsim.SIM_INSPIRAL_SPIN_ORDER_3PN, 7: lalsim.SIM_INSPIRAL_SPIN_ORDER_ALL}
TIDAL_ORDERS = {0: lalsim.SIM_INSPIRAL_TIDAL_ORDER_0PN, 10: lalsim.SIM_INSPIRAL_TIDAL_ORDER_5PN,
                12: lalsim.SIM_INSPIRAL_TIDAL_ORDER_6PN, 13: lalsim.SIM_INSPIRAL_TIDAL_ORDER_65PN,
                14: lalsim.SIM_INSPIRAL_TIDAL_ORDER_7PN, 15: lalsim.SIM_INSPIRAL_TIDAL_ORDER_75PN}


def lal_dict(lam1=0.0, lam2=0.0, *, tidal_order=12, spin_order=7, pn_order=7, kappa1=None,
             kappa2=None):
    d = lal.CreateDict()
    lalsim.SimInspiralWaveformParamsInsertTidalLambda1(d, lam1)
    lalsim.SimInspiralWaveformParamsInsertTidalLambda2(d, lam2)
    lalsim.SimInspiralWaveformParamsInsertPNTidalOrder(d, TIDAL_ORDERS[tidal_order])
    lalsim.SimInspiralWaveformParamsInsertPNSpinOrder(d, SPIN_ORDERS[spin_order])
    lalsim.SimInspiralWaveformParamsInsertPNPhaseOrder(d, pn_order)
    if kappa1 is not None:
        lalsim.SimInspiralWaveformParamsInsertdQuadMon1(d, kappa1 - 1.0)
    if kappa2 is not None:
        lalsim.SimInspiralWaveformParamsInsertdQuadMon2(d, kappa2 - 1.0)
    return d


def random_binary(rng, *, bns=True):
    if bns or rng.random() < 0.5:
        m1, m2 = sorted(rng.uniform(1.0, 2.5, 2), reverse=True)
    else:
        m1, m2 = sorted(rng.uniform(1.0, 40.0, 2), reverse=True)
    chi1, chi2 = rng.uniform(-0.9, 0.9, 2)
    lam1, lam2 = rng.uniform(0.0, 5000.0, 2)
    return float(m1), float(m2), float(chi1), float(chi2), float(lam1), float(lam2)


# ---------------------------------------------------------------------------- 1. phasing

def check_phasing(n=3000):
    worst = 0.0
    worst_case = None
    t0 = time.time()
    for i in range(n):
        m1, m2, chi1, chi2, lam1, lam2 = random_binary(RNG, bns=False)
        spin_order = list(SPIN_ORDERS)[i % len(SPIN_ORDERS)]
        tidal_order = list(TIDAL_ORDERS)[(i // len(SPIN_ORDERS)) % len(TIDAL_ORDERS)]
        kappa1, kappa2 = (1.0, 1.0) if i % 3 == 0 else tuple(RNG.uniform(1.0, 20.0, 2))
        pfa = lalsim.SimInspiralTaylorF2AlignedPhasing(
            m1, m2, chi1, chi2,
            lal_dict(lam1, lam2, tidal_order=tidal_order, spin_order=spin_order,
                     kappa1=kappa1, kappa2=kappa2))
        a, b = wf.phasing_coefficients(m1, m2, chi1, chi2, lam1, lam2, spin_order=spin_order,
                                       tidal_order=tidal_order, kappa1=kappa1, kappa2=kappa2)
        la = np.array(pfa.v)[:wf.N_COEFF]
        lb = np.array(pfa.vlogv)[:wf.N_COEFF]
        assert not np.any(np.array(pfa.vlogvsq)), "LAL used a log^2 term we do not model"
        assert not np.any(np.array(pfa.v)[wf.N_COEFF:]), "LAL used a power beyond v^15"
        scale = np.maximum(np.abs(la), 1e-300)
        rel = np.max(np.where(la != 0, np.abs(a - la) / scale, np.abs(a)))
        relb = np.max(np.where(lb != 0, np.abs(b - lb) / np.maximum(np.abs(lb), 1e-300), np.abs(b)))
        r = max(rel, relb)
        if r > worst:
            worst = r
            worst_case = dict(m1=m1, m2=m2, chi1=chi1, chi2=chi2, lam1=lam1, lam2=lam2,
                              spin_order=spin_order, tidal_order=tidal_order,
                              kappa1=kappa1, kappa2=kappa2)
    out = dict(n_binaries=n, max_relative_difference=worst, worst_case=worst_case,
               passed=bool(worst < 1e-12), seconds=round(time.time() - t0, 2))
    print(f"[phasing] {n} binaries: max relative difference {worst:.2e}"
          f" -> {'PASS' if out['passed'] else 'FAIL'}")
    return out


# ---------------------------------------------------------------------------- 2. waveforms

def lal_taylorf2(m1, m2, chi1, chi2, lam1, lam2, *, phi_ref, delta_f, f_min, f_max, f_ref,
                 distance_mpc, **orders):
    d = lal_dict(lam1, lam2, **orders)
    h = lalsim.SimInspiralTaylorF2(phi_ref, delta_f, m1 * lal.MSUN_SI, m2 * lal.MSUN_SI, chi1,
                                   chi2, f_min, f_max, f_ref, distance_mpc * 1e6 * lal.PC_SI, d)
    return np.arange(h.data.length) * h.deltaF, h.data.data.copy(), float(h.epoch)


def compare(ours, theirs):
    big = np.max(np.abs(theirs))
    nz = np.abs(theirs) > 1e-6 * big
    damp = float(np.max(np.abs(ours - theirs)) / big)
    dphi = float(np.max(np.abs(np.angle(ours[nz] / theirs[nz])))) if nz.any() else 0.0
    support = bool(np.array_equal(ours != 0, theirs != 0))
    return damp, dphi, support


def check_waveforms(n=200):
    rows = []
    t0 = time.time()
    for i in range(n):
        m1, m2, chi1, chi2, lam1, lam2 = random_binary(RNG)
        chi1, chi2 = 0.1 * chi1, 0.1 * chi2      # neutron-star-like spins
        pn_order = (7, 7, 7, 6, 5, 4, 3, 2, 0)[i % 9]
        spin_order = (7, 4, 3, 0)[i % 4]
        tidal_order = (12, 0, 10, 13, 14, 15, 12)[i % 7]
        phi_ref = float(RNG.uniform(0, 2 * np.pi))
        f_ref = (0.0, 30.0, 100.0)[i % 3]
        delta_f = (1 / 64, 1 / 128, 1 / 32)[i % 3]
        f_min = (20.0, 23.0, 30.0)[i % 3]
        distance = float(RNG.uniform(10, 200))
        use_lal_cutoff = i % 2 == 0
        orders = dict(pn_order=pn_order, spin_order=spin_order, tidal_order=tidal_order)
        # f_max = 0 asks LAL for its own cutoff (ISCO, or min(ISCO, contact) with tides)
        f_end = 0.0 if use_lal_cutoff else float(RNG.uniform(500, 1500))
        freqs, h_lal, epoch = lal_taylorf2(m1, m2, chi1, chi2, lam1, lam2, phi_ref=phi_ref,
                                           delta_f=delta_f, f_min=f_min, f_max=f_end, f_ref=f_ref,
                                           distance_mpc=distance, **orders)
        f_max = (wf.frequency_cutoff(m1, m2, lam1, lam2, rule="lal", tidal_order=tidal_order)
                 if use_lal_cutoff else f_end)
        kappa = "universal"      # what XLALSimInspiralTaylorF2 does when Lambda > 0
        hp, _ = wf.polarizations(freqs, m1, m2, chi1, chi2, lam1, lam2, distance_mpc=distance,
                                 phi_ref=phi_ref, f_ref=f_ref, f_min=f_min, f_max=f_max,
                                 tc=epoch, kappa1=kappa, kappa2=kappa, **orders)
        damp, dphi, support = compare(hp, h_lal)
        rows.append(dict(i=i, damp=damp, dphi=dphi, support=support, n=len(freqs)))
    damp = max(r["damp"] for r in rows)
    dphi = max(r["dphi"] for r in rows)
    support = all(r["support"] for r in rows)
    out = dict(n_waveforms=n, max_abs_difference_over_peak=damp, max_phase_difference_rad=dphi,
               same_frequency_support=support,
               passed=bool(damp < 1e-9 and dphi < 1e-8 and support),
               seconds=round(time.time() - t0, 2))
    print(f"[TaylorF2] {n} waveforms: max |dh|/max|h| {damp:.1e}, max phase diff {dphi:.1e} rad,"
          f" same support {support} -> {'PASS' if out['passed'] else 'FAIL'}")
    return out


def check_polarizations(n=40):
    worst = 0.0
    for i in range(n):
        m1, m2, chi1, chi2, lam1, lam2 = random_binary(RNG)
        chi1, chi2 = 0.05 * chi1, 0.05 * chi2
        iota = float(RNG.uniform(0, np.pi))
        phi_ref = float(RNG.uniform(0, 2 * np.pi))
        distance = float(RNG.uniform(10, 200))
        delta_f, f_min, f_ref = 1 / 64, 23.0, 0.0
        d = lal_dict(lam1, lam2, tidal_order=12)
        hp_l, hc_l = lalsim.SimInspiralChooseFDWaveform(
            m1 * lal.MSUN_SI, m2 * lal.MSUN_SI, 0, 0, chi1, 0, 0, chi2,
            distance * 1e6 * lal.PC_SI, iota, phi_ref, 0.0, 0.0, 0.0,
            delta_f, f_min, 0.0, f_ref, d, lalsim.TaylorF2)
        freqs = np.arange(hp_l.data.length) * delta_f
        hp, hc = wf.polarizations(freqs, m1, m2, chi1, chi2, lam1, lam2, distance_mpc=distance,
                                  cos_iota=np.cos(iota), phi_ref=phi_ref, f_min=f_min,
                                  f_max=wf.frequency_cutoff(m1, m2, lam1, lam2, rule="lal"),
                                  tc=float(hp_l.epoch), kappa1="universal",
                                  kappa2="universal", tidal_order=12)
        for ours, theirs in ((hp, hp_l.data.data), (hc, hc_l.data.data)):
            big = np.max(np.abs(theirs))
            worst = max(worst, float(np.max(np.abs(ours - theirs)) / big))
    out = dict(n_waveforms=n, max_abs_difference_over_peak=worst, passed=bool(worst < 1e-9))
    print(f"[ChooseFDWaveform h+, hx] {n} binaries, random inclinations: max |dh|/max|h|"
          f" {worst:.1e} -> {'PASS' if out['passed'] else 'FAIL'}")
    return out


def check_amplitude_formula():
    """Our amplitude against the textbook sqrt(5/24) pi^(-2/3) Mc^(5/6) f^(-7/6) c / D."""
    m1, m2, d = 1.46, 1.27, 40.0
    f = np.geomspace(20, 1500, 50)
    mc, _ = wf.mchirp_eta(m1, m2)
    textbook = (np.sqrt(5 / 24) * np.pi ** (-2 / 3) * (mc * wf.MTSUN_SI) ** (5 / 6)
                * f ** (-7 / 6) * wf.C_SI / (d * wf.MPC_SI))
    rel = float(np.max(np.abs(wf.amplitude(f, m1, m2, d) / textbook - 1)))
    print(f"[amplitude] against sqrt(5/24) pi^-2/3 Mc^5/6 f^-7/6 c/D: {rel:.1e}")
    return dict(max_relative_difference=rel, passed=bool(rel < 1e-13))


# ---------------------------------------------------------------------------- 3. detectors

LAL_DETECTORS = {"H1": (lal.LHO_4K_DETECTOR, "LHO_4K"), "L1": (lal.LLO_4K_DETECTOR, "LLO_4K"),
                 "V1": (lal.VIRGO_DETECTOR, "VIRGO")}


def check_detectors(n=20000):
    import detectors as dets

    out = {}
    # site geometry against the precomputed constants in LALDetectors.h
    for ifo, (index, stem) in LAL_DETECTORS.items():
        det = dets.DETECTORS[ifo]
        lal_vertex = np.array([getattr(lal, f"{stem}_VERTEX_LOCATION_{c}_SI") for c in "XYZ"])
        lal_x = np.array([getattr(lal, f"{stem}_ARM_X_DIRECTION_{c}") for c in "XYZ"])
        lal_y = np.array([getattr(lal, f"{stem}_ARM_Y_DIRECTION_{c}") for c in "XYZ"])
        out[f"{ifo}_vertex_difference_m"] = float(np.max(np.abs(det.vertex - lal_vertex)))
        out[f"{ifo}_arm_difference"] = float(max(np.max(np.abs(det.arm("x") - lal_x)),
                                                 np.max(np.abs(det.arm("y") - lal_y))))
        # LAL's cached response tensor is single precision (REAL4)
        out[f"{ifo}_tensor_difference"] = float(np.max(np.abs(
            det.tensor - np.array(lal.CachedDetectors[index].response, float))))

    gps = RNG.uniform(1.10e9, 1.45e9, n)          # 2014 to 2026
    gps[:9] = [config.EVENT_GPS, 1167264017.0, 1167264016.999, 1167264017.5, 1167264018.0,
               1119744016.0, 1119744016.7, 1126259462.4, 1187008882.0]
    ra = RNG.uniform(0, 2 * np.pi, n)
    dec = np.arcsin(RNG.uniform(-1, 1, n))
    psi = RNG.uniform(0, np.pi, n)
    ours_gmst = dets.gmst(gps)
    lal_gmst = np.array([lal.GreenwichMeanSiderealTime(lal.LIGOTimeGPS(float(g))) for g in gps])
    out["gmst_max_difference_rad"] = float(np.max(np.abs(np.angle(np.exp(1j * (ours_gmst - lal_gmst))))))

    worst_f, worst_f64, worst_dt = 0.0, 0.0, 0.0
    for ifo, (index, _) in LAL_DETECTORS.items():
        det = dets.DETECTORS[ifo]
        lal_det = lal.CachedDetectors[index]
        fp, fc = dets.antenna_pattern(det, ra, dec, psi, lal_gmst)
        # with LAL's own (REAL4) tensor: isolates the formula from the tensor's rounding
        fp32, fc32 = dets.antenna_pattern(det, ra, dec, psi, lal_gmst,
                                          tensor=np.array(lal_det.response, float))
        dt = dets.time_delay_from_geocenter(det, ra, dec, lal_gmst)
        for i in range(n):
            lfp, lfc = lal.ComputeDetAMResponse(lal_det.response, ra[i], dec[i], psi[i], lal_gmst[i])
            worst_f = max(worst_f, abs(fp[i] - lfp), abs(fc[i] - lfc))
            worst_f64 = max(worst_f64, abs(fp32[i] - lfp), abs(fc32[i] - lfc))
            ldt = lal.TimeDelayFromEarthCenter(lal_det.location, ra[i], dec[i],
                                               lal.LIGOTimeGPS(float(gps[i])))
            worst_dt = max(worst_dt, abs(dt[i] - ldt))
    out.update(n_random_skies=n, antenna_max_difference=float(worst_f),
               antenna_max_difference_same_tensor=float(worst_f64),
               delay_max_difference_s=float(worst_dt))
    # GMST is ~4e4 rad before reduction mod 2 pi: double rounding alone is ~1e-11 rad
    out["passed"] = bool(out["gmst_max_difference_rad"] < 1e-10 and worst_f < 1e-6
                         and worst_f64 < 1e-12 and worst_dt < 1e-12
                         # LALDetectors.h vertices differ from the WGS-84 conversion of
                         # its own site constants by ~0.25 mm (< 1e-12 s of light travel)
                         and max(out[f"{i}_vertex_difference_m"] for i in LAL_DETECTORS) < 1e-3
                         and max(out[f"{i}_arm_difference"] for i in LAL_DETECTORS) < 1e-10)
    print(f"[detectors] vertices within {max(out[f'{i}_vertex_difference_m'] for i in LAL_DETECTORS):.1e} m,"
          f" arms within {max(out[f'{i}_arm_difference'] for i in LAL_DETECTORS):.1e};"
          f" GMST {out['gmst_max_difference_rad']:.1e} rad; F+,Fx {worst_f:.1e}"
          f" (same REAL4 tensor: {worst_f64:.1e}); delays {worst_dt:.1e} s"
          f" -> {'PASS' if out['passed'] else 'FAIL'}")
    return out


# ---------------------------------------------------------------------------- 4. frames

def check_frames():
    import gc

    import gwf
    from lalframe import frread

    files = sorted(config.TEST_DIR.glob("*.gwf"))
    frame_path = config.FRAME_DIR / "L-L1_CLEANED_HOFT_C02_T1700406_v3-1187008667-4096.gwf"
    if frame_path.exists():
        files.append(frame_path)
    rows = []
    for path in files:
        index = gwf.scan(path)
        for name in index.channels:
            t0 = time.time()
            g0, dt, ours = gwf.read_channel(path, name, index=index)
            t_ours = time.time() - t0
            t0 = time.time()
            ts = frread.read_timeseries(str(path), name)
            t_lal = time.time() - t0
            theirs = ts.data.data
            same = bool(ours.dtype == theirs.dtype and np.array_equal(ours, theirs))
            rows.append(dict(file=path.name, channel=name, n=int(ours.size),
                             gps_start_ours=g0, gps_start_lal=float(ts.epoch),
                             dt_ours=dt, dt_lal=ts.deltaT, dtype=str(ours.dtype),
                             identical=same and g0 == float(ts.epoch) and dt == ts.deltaT,
                             seconds_ours=round(t_ours, 2), seconds_lal=round(t_lal, 2)))
            print(f"[frames] {path.name} {name}: {ours.size} samples,"
                  f" identical to LALFrame: {rows[-1]['identical']}"
                  f" ({t_ours:.1f} s ours, {t_lal:.1f} s LAL)")
            del ours, theirs, ts
            gc.collect()
    return dict(channels=rows, passed=bool(rows and all(r["identical"] for r in rows)))


# ---------------------------------------------------------------------------- amplitude model

def _fd_waveform(approx, m1, m2, lam1, lam2, iota, *, delta_f, f_min, f_max):
    p = lal.CreateDict()
    lalsim.SimInspiralWaveformParamsInsertTidalLambda1(p, lam1)
    lalsim.SimInspiralWaveformParamsInsertTidalLambda2(p, lam2)
    hp, hc = lalsim.SimInspiralChooseFDWaveform(
        m1 * lal.MSUN_SI, m2 * lal.MSUN_SI, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        40.0e6 * lal.PC_SI, iota, 0.0, 0.0, 0.0, 0.0, delta_f, f_min, f_max, f_min, p,
        getattr(lalsim, approx))
    return hp.data.data.copy(), hc.data.data.copy()


def check_amplitude_model(f_top=1600.0, delta_f=1.0 / 256.0):
    """Best-fit amplitude of LAL's TaylorF2 (ending at ISCO, as in pe.py) for a
    signal made with a model that includes higher-order amplitude terms, per
    detector with our noise spectra, maximised over time and phase. A < 1:
    TaylorF2 needs a smaller amplitude, i.e. puts the source 1/A farther away."""
    import detectors as dets

    pe_path = config.DERIVED_DIR / "pe_fixed_sky.npz"
    if pe_path.exists():
        z = np.load(pe_path)
        m1, m2 = float(np.median(z["m1_det"])), float(np.median(z["m2_det"]))
        lam = float(np.median(z["lambda_tilde"]))
        iota = float(np.median(np.arccos(z["cos_iota"])))
        psi = float(np.median(z["psi"]))
    else:
        m1, m2, lam, iota, psi = 1.53, 1.24, 300.0, np.radians(146.0), 1.8
    gmst = dets.gmst(config.EVENT_GPS)
    ra, dec = np.radians(config.SOURCE_RA_DEG), np.radians(config.SOURCE_DEC_DEG)
    out = dict(m1_det=m1, m2_det=m2, lambda1=lam, lambda2=lam, iota_deg=float(np.degrees(iota)),
               band_hz=[config.F_LOW_HZ, f_top], models={})
    hp_t, hc_t = _fd_waveform("TaylorF2", m1, m2, lam, lam, iota, delta_f=delta_f,
                              f_min=config.F_LOW_HZ, f_max=0.0)
    for approx in ("IMRPhenomPv2_NRTidal", "IMRPhenomD_NRTidal"):
        hp_r, hc_r = _fd_waveform(approx, m1, m2, lam, lam, iota, delta_f=delta_f,
                                  f_min=config.F_LOW_HZ, f_max=2048.0)
        n = min(len(hp_t), len(hp_r))
        f = np.arange(n) * delta_f
        rows = {}
        num = den = 0.0
        for ifo in config.DETECTORS:
            path = config.DERIVED_DIR / f"psd_clean_{ifo}.npz"
            if not path.exists():
                continue
            ps = np.load(path)
            s_f = np.interp(f, ps["freqs"], ps["psd"])
            w = np.where((f >= config.F_LOW_HZ) & (f <= f_top), 1.0 / s_f, 0.0)
            fp, fc = dets.antenna_pattern(ifo, ra, dec, psi, gmst)
            ht = fp * hp_t[:n] + fc * hc_t[:n]
            hr = fp * hp_r[:n] + fc * hc_r[:n]
            hh_t = 4 * delta_f * np.sum(np.abs(ht) ** 2 * w)
            hh_r = 4 * delta_f * np.sum(np.abs(hr) ** 2 * w)
            m = 8 * 2 * n                          # zero-padded: sub-sample time steps
            zt = np.fft.ifft(np.concatenate([4 * delta_f * hr * np.conj(ht) * w,
                                             np.zeros(m - n)])) * m
            zmax = float(np.abs(zt).max())
            rows[ifo] = dict(best_fit_amplitude=zmax / hh_t, match=zmax / np.sqrt(hh_t * hh_r),
                             snr_weight=float(hh_t))
            num += zmax
            den += hh_t
        a_net = num / den
        out["models"][approx] = dict(detectors=rows, network_best_fit_amplitude=a_net,
                                     taylorf2_distance_factor=1.0 / a_net)
        print(f"  amplitude model vs {approx}: TaylorF2 distance x{1.0 / a_net:.4f} "
              + ", ".join(f"{k} A={v['best_fit_amplitude']:.4f} (match {v['match']:.4f})"
                          for k, v in rows.items()))
    return out


# ---------------------------------------------------------------------------- main

def main():
    config.DERIVED_DIR.mkdir(parents=True, exist_ok=True)
    results = json.loads(RESULTS.read_text()) if RESULTS.exists() else {}
    results["lal_versions"] = dict(lal=lal.__version__, lalsimulation=lalsim.__version__)
    want = set(sys.argv[1:]) or {"waveforms", "detectors", "frames", "amplitude_model"}
    if "waveforms" in want:
        results["phasing"] = check_phasing()
        results["taylorf2"] = check_waveforms()
        results["polarizations"] = check_polarizations()
        results["amplitude"] = check_amplitude_formula()
    if "detectors" in want:
        results["detectors"] = check_detectors()
    if "frames" in want:
        results["frames"] = check_frames()
    if "amplitude_model" in want:
        results["amplitude_model"] = check_amplitude_model()
    RESULTS.write_text(json.dumps(results, indent=2))
    print(f"wrote {RESULTS}")


if __name__ == "__main__":
    main()
