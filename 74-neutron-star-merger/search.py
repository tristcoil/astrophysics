"""Matched-filter search with our own TaylorF2 template bank.

Matched filtering correlates the data with the waveform general relativity
predicts, weighting each frequency by how quiet the detector is there; it is
the optimal detector for a known signal in Gaussian noise. GW170817 lasted
~100 s in band and ~3000 cycles, so a template must keep in step with the
signal for thousands of cycles: a chirp-mass error of 1e-4 Msun already costs
2.5% of the signal-to-noise ratio (SNR).

Two stages, as real searches effectively do:

1. **Coarse bank**: 2400 equal-mass, non-spinning templates spaced evenly in
   the Newtonian chirp time over Mc = 1.0-1.5 Msun, filtered over 40-512 Hz
   (fast, and still ~99% of the template match), on a 256 s stretch of
   Hanford and Livingston data. The loudest coincident template locates the
   signal in time and chirp mass.
2. **Refinement**: starting from it, maximise the network SNR over chirp mass,
   mass ratio and an aligned spin with the full 23 Hz - f_ISCO band (Nelder-Mead).
   Each detector's SNR peak gives its own merger time; Virgo's SNR is read at
   the time the source's sky position implies, because by itself Virgo's peak
   would just be the loudest noise fluctuation.

Run on two versions of the data:

- "2017": the low-latency C00 data, with Livingston's glitch blanked by the
  same inverse-Tukey gate the 2017 searches used. Comparable to the PRL's
  SNRs (18.8 H1, 26.4 L1, 2.0 V1, network 32.4).
- "clean": GWTC-1's final data with the glitch model subtracted (and Hanford's
  extra noise removed), the input to the final parameter estimation.

Also: the same templates at every post-Newtonian order (0PN to 3.5PN), to
show how the chirp mass a low-order template returns drifts from the truth.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import time

import numpy as np
from scipy.optimize import minimize

import config
import detectors as dets
import signal_processing as sp
import strain
import waveforms as wf

#: The stretch every detector is filtered on: 200 s before to 56 s after the
#: merger (the glitch-subtracted frame starts 215 s before the merger).
SEGMENT_GPS = 1187008682.0
SEGMENT_S = 256.0

COARSE_BAND_HZ = (40.0, 512.0)
COARSE_DMC_AT_1P2 = 2e-4        # chirp-mass step at Mc = 1.2 (scaled as Mc^(8/3))
COINCIDENCE_S = 0.015           # H1-L1 light travel time (10 ms) plus slop
CHISQ_BINS = 16

RA = np.radians(config.SOURCE_RA_DEG)
DEC = np.radians(config.SOURCE_DEC_DEG)


# --------------------------------------------------------------------------- data

def filter_data(version: str, ifo: str, *, gate: bool | None = None) -> sp.FilterData:
    """One detector's 256 s stretch, Fourier transformed, with its noise PSD.

    version "2017" = C00 data (Livingston gated like the 2017 searches unless
    gate=False); "clean" = the final, glitch-subtracted data.
    """
    file_version = "c00" if version == "2017" else version
    s = strain.load(file_version, ifo)
    x = np.array(s.segment(SEGMENT_GPS, SEGMENT_S), dtype=float)
    if gate is None:
        gate = version == "2017" and ifo == "L1"
    if gate:
        n = len(x)
        centre = (config.GLITCH_GPS - SEGMENT_GPS) * s.fs
        x *= sp.inverse_tukey(n, s.fs, centre, config.GATE_ZERO_HALF_S, config.GATE_TAPER_S)
    f, p, _ = strain.psd(file_version, ifo)
    return sp.prepare_filter_data(ifo, x, SEGMENT_GPS, s.fs, f, p, f_low=config.F_LOW_HZ,
                                  f_high=config.F_HIGH_HZ, taper_alpha=config.FILTER_TAPER_ALPHA)


def template(fd: sp.FilterData, mc, eta, chi=0.0, *, f_low=config.F_LOW_HZ, f_high=None,
             pn_order=wf.MAX_PN):
    """TaylorF2 (no tides) on the data's frequency grid, coalescing at t = 0."""
    m1, m2 = wf.masses_from_mchirp_eta(mc, eta)
    m1, m2 = float(m1), float(m2)
    f_max = wf.f_isco(m1 + m2) if f_high is None else min(f_high, float(wf.f_isco(m1 + m2)))
    hp, _ = wf.polarizations(fd.freqs, m1, m2, chi, chi, f_min=f_low, f_max=float(f_max),
                             pn_order=pn_order, tidal_order=0)
    return hp


def valid_window(fd: sp.FilterData, mc, eta, f_low):
    """Coalescence times (s into the segment) at which the whole template fits."""
    m1, m2 = wf.masses_from_mchirp_eta(mc, eta)
    dur = float(wf.time_to_merger(f_low, float(m1), float(m2), tidal_order=0))
    taper = config.FILTER_TAPER_ALPHA * fd.duration / 2
    return dur + taper, fd.duration - taper


# --------------------------------------------------------------------------- coarse bank

def coarse_bank():
    """Chirp masses spaced evenly in Newtonian chirp time tau0 ~ Mc^(-5/3)."""
    lo, hi = config.BANK_MCHIRP_RANGE
    # d(tau0)/tau0 = -(5/3) dMc/Mc; step chosen so dMc = COARSE_DMC_AT_1P2 at Mc = 1.2
    u_lo, u_hi = hi ** (-5 / 3), lo ** (-5 / 3)
    du = (5 / 3) * 1.2 ** (-5 / 3) * COARSE_DMC_AT_1P2 / 1.2
    u = np.arange(u_lo, u_hi + du, du)
    return np.sort(u ** (-3 / 5))


class _CoarseFilter:
    """Fast low-bandwidth filtering: the output is sampled at 2 x 512 Hz."""

    def __init__(self, fd: sp.FilterData):
        lo, hi = COARSE_BAND_HZ
        k_hi = int(np.floor(hi * fd.duration))
        self.freqs = fd.freqs[: k_hi + 1]
        self.weights = np.where(self.freqs >= lo, fd.inv_psd[: k_hi + 1], 0.0)
        self.dw = fd.data_fd[: k_hi + 1] * self.weights
        self.n_out = 2 * k_hi
        self.df = fd.df
        self.fs_out = self.n_out / fd.duration
        self.fd = fd

    def snr_series(self, mc):
        m1, m2 = wf.masses_from_mchirp_eta(mc, 0.25)
        m1, m2 = float(m1), float(m2)
        h, _ = wf.polarizations(self.freqs, m1, m2, f_min=COARSE_BAND_HZ[0],
                                f_max=COARSE_BAND_HZ[1], tidal_order=0)
        q = np.zeros(self.n_out, complex)
        q[: len(self.freqs)] = self.dw * np.conj(h)
        z = np.fft.ifft(q) * (4.0 * self.n_out * self.df)
        sigma = np.sqrt(4.0 * self.df * np.sum((h.real ** 2 + h.imag ** 2) * self.weights))
        return np.abs(z) / sigma


_WORKER = {}


def _coarse_worker(mc):
    out = []
    for cf in _WORKER["filters"]:
        rho = cf.snr_series(mc)
        lo, hi = valid_window(cf.fd, mc, 0.25, COARSE_BAND_HZ[0])
        t = np.arange(cf.n_out) / cf.fs_out
        rho = np.where((t >= lo) & (t <= hi), rho, 0.0)
        out.append(rho)
    # coincidence: L1 peak, H1 within +/- COINCIDENCE_S of it
    h1, l1 = out
    cf = _WORKER["filters"][0]
    k = int(np.argmax(l1))
    w = int(np.ceil(COINCIDENCE_S * cf.fs_out))
    h_peak = float(np.max(h1[max(k - w, 0): k + w + 1]))
    return mc, float(l1[k]), h_peak, k / cf.fs_out


def run_coarse(version: str, n_proc: int = 8):
    fds = [filter_data(version, ifo) for ifo in ("H1", "L1")]
    bank = coarse_bank()
    _WORKER["filters"] = [_CoarseFilter(fd) for fd in fds]
    t0 = time.time()
    ctx = mp.get_context("fork")
    with ctx.Pool(n_proc) as pool:
        rows = pool.map(_coarse_worker, bank, chunksize=16)
    rows = np.array(rows)
    net = np.hypot(rows[:, 1], rows[:, 2])
    best = int(np.argmax(net))
    return dict(version=version, n_templates=len(bank), seconds=round(time.time() - t0, 1),
                best_mchirp=float(rows[best, 0]), best_network_snr=float(net[best]),
                best_l1_snr=float(rows[best, 1]), best_h1_snr=float(rows[best, 2]),
                best_time_in_segment=float(rows[best, 3]),
                best_gps=SEGMENT_GPS + float(rows[best, 3]),
                curve=dict(mchirp=rows[:, 0].tolist(), network_snr=net.tolist()))


# --------------------------------------------------------------------------- refinement

def network_statistic(fds, mc, eta, chi, *, pn_order=wf.MAX_PN, details=False):
    """Coincident network SNR of one template.

    L1 (the loudest) sets the time; H1 is maximised within the light-travel
    window; V1 is read at the time implied by L1's peak and the known sky
    position. Returns rho_net, or a dict of per-detector details.
    """
    by_ifo = {fd.ifo: fd for fd in fds}
    res = {}
    for ifo, fd in by_ifo.items():
        h = template(fd, mc, eta, chi, pn_order=pn_order)
        z, sigma = fd.filter(h)
        lo, hi = valid_window(fd, mc, eta, config.F_LOW_HZ)
        t = np.arange(fd.n) / fd.fs
        rho = np.abs(z) / sigma
        rho = np.where((t >= lo) & (t <= hi), rho, 0.0)
        res[ifo] = dict(z=z, sigma=sigma, rho=rho, h=h)
    fs = fds[0].fs
    k_l = int(np.argmax(res["L1"]["rho"]))
    w = int(np.ceil(COINCIDENCE_S * fs))
    stat2 = res["L1"]["rho"][k_l] ** 2
    peaks = {"L1": k_l}
    if "H1" in res:
        seg = res["H1"]["rho"][k_l - w: k_l + w + 1]
        peaks["H1"] = k_l - w + int(np.argmax(seg))
        stat2 += res["H1"]["rho"][peaks["H1"]] ** 2
    gps_l = SEGMENT_GPS + k_l / fs
    gmst = dets.gmst(gps_l)
    if "V1" in res:
        dt_vl = (dets.time_delay_from_geocenter("V1", RA, DEC, gmst)
                 - dets.time_delay_from_geocenter("L1", RA, DEC, gmst))
        peaks["V1"] = k_l + int(round(dt_vl * fs))
        stat2 += res["V1"]["rho"][peaks["V1"]] ** 2
    if not details:
        return float(np.sqrt(stat2))
    out = {}
    for ifo, k in peaks.items():
        rho = res[ifo]["rho"]
        t = np.arange(fds[0].n) / fs
        # sub-sample peak time from a parabola through the SNR peak (V1: none)
        t_peak = sp.peak_time(t[k - 2: k + 3], rho[k - 2: k + 3]) if ifo != "V1" else t[k]
        out[ifo] = dict(snr=float(rho[k]), gps=SEGMENT_GPS + float(t_peak),
                        phase=float(np.angle(res[ifo]["z"][k])), sigma=res[ifo]["sigma"],
                        index=int(k))
    out["network_snr"] = float(np.sqrt(stat2))
    out["_series"] = {ifo: res[ifo]["rho"] for ifo in res}
    out["_z"] = {ifo: res[ifo]["z"] for ifo in res}
    out["_h"] = {ifo: res[ifo]["h"] for ifo in res}
    return out


def refine(fds, mc0, *, eta0=0.247, chi0=0.0, pn_order=wf.MAX_PN, free_spin=True, which=None):
    """Maximise the (network or single-detector) SNR over (Mc, eta[, chi])."""
    use = fds if which is None else [fd for fd in fds if fd.ifo in which]

    def unpack(p):
        mc = mc0 + p[0] * 1e-4
        eta = 0.25 - abs(p[1]) * 0.01        # reflect at equal mass
        chi = p[2] * 0.01 if free_spin else 0.0
        return mc, eta, chi

    def cost(p):
        mc, eta, chi = unpack(p)
        if eta < 0.15 or abs(chi) > 0.5:
            return 0.0
        if len(use) == 1:
            fd = use[0]
            h = template(fd, mc, eta, chi, pn_order=pn_order)
            z, sigma = fd.filter(h)
            lo, hi = valid_window(fd, mc, eta, config.F_LOW_HZ)
            t = np.arange(fd.n) / fd.fs
            return -float(np.max(np.where((t >= lo) & (t <= hi), np.abs(z), 0.0)) / sigma)
        return -network_statistic(use, mc, eta, chi, pn_order=pn_order)

    x0 = [0.0, (0.25 - eta0) / 0.01] + ([chi0 / 0.01] if free_spin else [])
    steps = (1.0, 0.5, 1.0)[: len(x0)]
    best = None
    # two starts: the (Mc, eta, chi) valley is long and narrow
    for d_eta in (0.0, 1.0):
        s = np.array(x0, float)
        s[1] += d_eta
        simplex = np.vstack([s] + [s + np.eye(len(s))[i] * steps[i] for i in range(len(s))])
        r = minimize(cost, s, method="Nelder-Mead",
                     options=dict(initial_simplex=simplex, xatol=1e-3, fatol=1e-4, maxfev=400))
        if best is None or r.fun < best.fun:
            best = r
    mc, eta, chi = unpack(best.x)
    return dict(mchirp=float(mc), eta=float(eta), chi=float(chi), snr=float(-best.fun),
                n_eval=int(best.nfev))


def chisq_at_peak(fd: sp.FilterData, h, k):
    """Allen chi-squared (16 bins, 30 d.o.f.) and reweighted SNR at sample k."""
    chi2 = float(sp.chisq(fd, h, np.array([k]), CHISQ_BINS)[0])
    z, sigma = fd.filter(h)
    rho = float(abs(z[k]) / sigma)
    dof = 2 * CHISQ_BINS - 2
    return dict(chisq=chi2, dof=dof, reduced=chi2 / dof,
                reweighted_snr=float(sp.reweighted_snr(rho, chi2, dof)))


def run_version(version: str):
    t0 = time.time()
    coarse = run_coarse(version)
    print(f"  [{version}] coarse: {coarse['n_templates']} templates in {coarse['seconds']} s,"
          f" best Mc {coarse['best_mchirp']:.4f}, network SNR {coarse['best_network_snr']:.1f}")
    fds = [filter_data(version, ifo) for ifo in config.DETECTORS]
    net = refine([fd for fd in fds if fd.ifo != "V1"], coarse["best_mchirp"])
    det = network_statistic(fds, net["mchirp"], net["eta"], net["chi"], details=True)
    per_det = {}
    for fd in fds:
        if fd.ifo == "V1":
            continue
        r = refine(fds, net["mchirp"], eta0=net["eta"], chi0=net["chi"], which=[fd.ifo])
        per_det[fd.ifo] = r
    signal_consistency = {}
    for fd in fds:
        if fd.ifo == "V1":
            continue
        signal_consistency[fd.ifo] = chisq_at_peak(fd, det["_h"][fd.ifo], det[fd.ifo]["index"])
    out = dict(
        version=version, coarse={k: v for k, v in coarse.items() if k != "curve"},
        best_template=net,
        network_snr=det["network_snr"],
        detectors={ifo: {k: v for k, v in det[ifo].items() if k != "index"}
                   for ifo in config.DETECTORS},
        per_detector_best=per_det, signal_consistency=signal_consistency,
        seconds=round(time.time() - t0, 1))
    series = {}
    fs = fds[0].fs
    k_l = det["L1"]["index"]
    win = int(2 * fs)
    for ifo in config.DETECTORS:
        series[f"{version}_{ifo}_snr"] = det["_series"][ifo][k_l - win: k_l + win].astype(np.float32)
    series[f"{version}_t0_gps"] = np.array(SEGMENT_GPS + (k_l - win) / fs)
    series[f"{version}_coarse_mchirp"] = np.array(coarse["curve"]["mchirp"])
    series[f"{version}_coarse_network_snr"] = np.array(coarse["curve"]["network_snr"])
    return out, series


def ungated_glitch_snr(best):
    """The 2017 Livingston data without the gate, and the glitch on its own.

    A matched filter answers "how much of this template is in the data", so a
    millisecond glitch, however loud, overlaps little with a 100 s chirp: it
    does not outrank the signal. What it does is wreck the chi-squared test
    (its power sits in a few frequency bands) -- the reason the 2017 searches
    gated it out -- and corrupt any noise estimate that includes it.
    """
    fd = filter_data("2017", "L1", gate=False)
    h = template(fd, best["mchirp"], best["eta"], best["chi"])
    z, sigma = fd.filter(h)
    rho = np.abs(z) / sigma
    fs = fd.fs
    t = SEGMENT_GPS + np.arange(fd.n) / fs
    k = int(np.argmax(rho))
    near = np.abs(t - config.EVENT_GPS) < 5.0
    out = dict(peak_snr=float(rho[k]), peak_gps=float(t[k]),
               peak_snr_within_5s=float(rho[near].max()),
               chisq_at_peak=chisq_at_peak(fd, h, k),
               series_t0=float(t[near][0]), series=rho[near][:: 4].astype(np.float32))
    # the BayesWave glitch model alone, filtered like data
    g0, glitch = strain.glitch_model_4k()
    i0 = int(round((SEGMENT_GPS - g0) * fs))
    if i0 >= 0:
        gseg = np.asarray(glitch[i0:i0 + fd.n], float)
        gfd = sp.FilterData(ifo="L1", gps_start=SEGMENT_GPS, fs=fs, n=fd.n, freqs=fd.freqs,
                            data_fd=np.fft.rfft(gseg) / fs, inv_psd=fd.inv_psd)
        zg, _ = gfd.filter(h)
        out["glitch_model_alone_peak_snr"] = float(np.max(np.abs(zg)) / sigma)
        # its whitened energy: the SNR an exactly matching template would give it
        out["glitch_model_optimal_snr"] = float(np.sqrt(4 * gfd.df * np.sum(
            np.abs(gfd.data_fd) ** 2 * gfd.inv_psd)))
    return out


def _pn_worker(order):
    fds = _WORKER["pn_fds"]
    mc0 = 1.1975
    # low orders can sit far from the truth: scan Mc coarsely first (wider when
    # the expansion is cut early)
    half = 0.06 if order <= 2 else 0.02
    grid = mc0 + np.arange(-half, half + 1e-9, 0.001)
    vals = [network_statistic(fds, m, 0.2495, 0.0, pn_order=order) for m in grid]
    start = float(grid[int(np.argmax(vals))])
    r = refine(fds, start, eta0=0.2495, pn_order=order, free_spin=False)
    return dict(pn_order=order, **r)


def pn_order_study(version="clean"):
    """Best-fit chirp mass and SNR with templates truncated at each PN order
    (non-spinning; H1 + L1 network SNR maximised over Mc and eta)."""
    _WORKER["pn_fds"] = [filter_data(version, ifo) for ifo in ("H1", "L1")]
    orders = (0, 2, 3, 4, 5, 6, 7)
    with mp.get_context("fork").Pool(len(orders)) as pool:
        rows = pool.map(_pn_worker, orders, chunksize=1)
    for r in rows:
        print(f"  PN order {r['pn_order'] / 2:.1f}: Mc {r['mchirp']:.5f}, eta {r['eta']:.4f},"
              f" network SNR {r['snr']:.2f}")
    return rows


def main():
    out = {}
    series = {}
    for version in ("2017", "clean"):
        res, ser = run_version(version)
        out[version] = res
        series.update(ser)
        d = res["detectors"]
        print(f"  [{version}] network SNR {res['network_snr']:.2f}:"
              + ", ".join(f" {ifo} {d[ifo]['snr']:.2f}" for ifo in config.DETECTORS)
              + f"; Mc {res['best_template']['mchirp']:.5f}, eta {res['best_template']['eta']:.4f},"
              f" chi {res['best_template']['chi']:+.3f}")
    out["ungated_2017_L1"] = ungated_glitch_snr(out["2017"]["best_template"])
    series["ungated_L1_snr"] = out["ungated_2017_L1"].pop("series")
    out["pn_orders"] = pn_order_study()
    path = config.DERIVED_DIR / "search.json"
    path.write_text(json.dumps(out, indent=1))
    np.savez_compressed(config.DERIVED_DIR / "search_series.npz", **series)
    return out


def rerun_pn_study():
    path = config.DERIVED_DIR / "search.json"
    out = json.loads(path.read_text())
    out["pn_orders"] = pn_order_study()
    path.write_text(json.dumps(out, indent=1))


def rerun_ungated():
    path = config.DERIVED_DIR / "search.json"
    out = json.loads(path.read_text())
    out["ungated_2017_L1"] = ungated_glitch_snr(out["2017"]["best_template"])
    series = dict(np.load(config.DERIVED_DIR / "search_series.npz"))
    series["ungated_L1_snr"] = out["ungated_2017_L1"].pop("series")
    np.savez_compressed(config.DERIVED_DIR / "search_series.npz", **series)
    path.write_text(json.dumps(out, indent=1))
    print(json.dumps(out["ungated_2017_L1"], indent=1))


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["pn"]:
        rerun_pn_study()
    elif sys.argv[1:] == ["ungated"]:
        rerun_ungated()
    else:
        main()
