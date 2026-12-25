"""Self-checks for signal processing, detector geometry, the gamma-ray pulse and
the speed-of-gravity bounds, on inputs with known answers.

Run with ``python test_signal.py``. No downloads: the noise and signals here
are manufactured, which is the only way to know what a filter should return.

What they guard against: a whitening normalisation off by sqrt(2), an SNR
scale off by a factor of two, a Q-transform whose noise does not average 1, a
time delay with the wrong sign, a sidereal time off by the leap seconds, and a
bound computed with the wrong end of an interval.
"""

from __future__ import annotations

import sys

import numpy as np

import detectors as dets
import fundamental
import gbm
import signal_processing as sp
import waveforms as wf

FAILURES: list[str] = []
FS = 4096.0
RNG = np.random.default_rng(1187008882)


def check(label: str, got: float, expected: float, tol: float, unit: str = "",
          absolute: bool = False) -> None:
    """Assert ``got`` is within ``tol`` of ``expected`` (fractional unless ``absolute``)."""
    err = abs(got - expected) if absolute else (
        abs(got - expected) / abs(expected) if expected else abs(got))
    ok = err <= tol
    if not ok:
        FAILURES.append(label)
    how = f"+/-{tol:g} {unit}" if absolute else f"tol {tol * 100:g}%"
    print(f"  [{'ok  ' if ok else 'FAIL'}] {label:<58} {got:>11.5g} vs {expected:>10.5g} {unit:<5} ({how})")


def truth(label: str, condition: bool) -> None:
    if not condition:
        FAILURES.append(label)
    print(f"  [{'ok  ' if condition else 'FAIL'}] {label}")


def model_psd(f):
    """A LIGO-like one-sided noise PSD (1/Hz): seismic wall, bucket, shot noise."""
    f = np.maximum(np.asarray(f, float), 10.0)
    return 1e-46 * ((f / 40.0) ** -8 + 1.0 + (f / 300.0) ** 2)


def coloured_noise(n):
    """Gaussian noise with one-sided PSD ``model_psd`` (E|X_k|^2 = N S fs / 2)."""
    f = np.fft.rfftfreq(n, 1 / FS)
    scale = np.sqrt(model_psd(f) * FS / 2.0 * n / 2.0)
    xf = (RNG.standard_normal(len(f)) + 1j * RNG.standard_normal(len(f))) * scale
    xf[0] = 0.0
    xf[-1] = xf[-1].real * np.sqrt(2)
    return np.fft.irfft(xf, n=n)


def main() -> int:
    print("Whitening")
    n = int(64 * FS)
    x = coloured_noise(n)
    f = np.fft.rfftfreq(n, 1 / FS)
    w = sp.whiten(x, FS, f, model_psd(f), taper_alpha=0.1)
    mid = w[n // 4: 3 * n // 4]
    check("whitened noise has unit variance", float(np.std(mid)), 1.0, 0.02)
    fw, pw, _n = sp.welch_psd(x, FS, 4.0)
    sel = (fw > 30) & (fw < 1500)
    check("Welch PSD of the noise vs its model (median ratio)", float(np.median(pw[sel] / model_psd(fw[sel]))),
          1.0, 0.03)

    print("Matched filter: inject a known signal into the noise")
    m1 = m2 = 5.0
    f_low = 30.0
    t_c = 40.0                                     # coalescence 40 s into the 64 s segment
    hp, _ = wf.polarizations(f, m1, m2, distance_mpc=1.0, cos_iota=1.0, f_min=f_low)
    tmpl = hp / 1.0                                # template at t_c = 0
    s_f = model_psd(f)
    band = (f >= f_low)
    opt_1mpc = np.sqrt(4.0 * np.sum(np.abs(tmpl[band]) ** 2 / s_f[band]) * (f[1] - f[0]))
    target = 15.0
    dist = opt_1mpc / target                       # distance giving an optimal SNR of 15
    sig_fd = tmpl / dist * np.exp(-2j * np.pi * f * t_c)
    signal_td = np.fft.irfft(sig_fd * FS, n=n)     # continuous FT -> samples: multiply by fs
    fd = sp.prepare_filter_data("H1", x + signal_td, 0.0, FS, f, s_f, f_low=f_low, f_high=1800.0,
                                taper_alpha=0.05)
    z, sigma = fd.filter(tmpl)
    snr = np.abs(z) / sigma
    k = int(np.argmax(snr))
    check("recovered SNR, optimal 15 (noise scatters it by ~1)", float(snr[k]), target, 1.5, absolute=True)
    check("recovered coalescence time", k / FS, t_c, 1.0 / FS, "s", absolute=True)
    noise_only = sp.prepare_filter_data("H1", x, 0.0, FS, f, s_f, f_low=f_low, f_high=1800.0, taper_alpha=0.05)
    zn, sn = noise_only.filter(tmpl)
    rn = np.abs(zn[int(8 * FS):int(56 * FS)]) / sn
    # the taper lowers the data's variance by mean(w^2) = 1 - 5 alpha / 8, and the filter's long
    # impulse response (sharp band edge at f_low) spreads that over the whole output
    w2 = float(np.mean(sp.tukey(n, 0.05) ** 2))
    check("noise alone: <|z|^2 / sigma^2> = 2 mean(taper^2) (two phases)", float(np.mean(rn ** 2)), 2.0 * w2, 0.01)
    check("horizon (white noise) vs the closed form", sp.horizon_distance_mpc(
        f, np.full_like(f, 1e-46), 1.4, 1.4, f_low=30.0, f_high=1000.0),
        float(np.sqrt(4 * (5 / 24) * np.pi ** (-4 / 3) * (wf.mchirp_eta(1.4, 1.4)[0] * wf.MTSUN_SI) ** (5 / 3)
                      * (wf.C_SI / wf.MPC_SI) ** 2 * 0.75 * (30.0 ** (-4 / 3) - 1000.0 ** (-4 / 3)) / 1e-46) / 8.0),
        2e-3, "Mpc")

    print("Q-transform")
    white = RNG.standard_normal(int(32 * FS))
    plane = sp.q_transform(white, FS, q=16.0, f_range=(30.0, 500.0), mismatch=0.2)
    check("white noise: tile energy averages 1", float(plane.energy.mean()), 1.0, 0.03)
    t = np.arange(int(32 * FS)) / FS
    burst = 6.0 * np.exp(-0.5 * ((t - 16.0) / 0.02) ** 2) * np.sin(2 * np.pi * 150.0 * t)
    plane = sp.q_transform(white + burst, FS, q=16.0, f_range=(30.0, 500.0), mismatch=0.2)
    i, j = np.unravel_index(np.argmax(plane.energy), plane.energy.shape)
    check("a 150 Hz burst lands in the 150 Hz row", float(plane.frequencies[i]), 150.0, 0.1)
    check("... at its time", float(plane.times[j]), 16.0, 0.02, "s", absolute=True)

    print("Gate (inverse Tukey window)")
    g = sp.inverse_tukey(int(4 * FS), FS, 2 * FS, 0.1, 0.5)
    tt = (np.arange(g.size) - 2 * FS) / FS
    truth("zero within +/-0.1 s of the centre", bool(np.all(g[np.abs(tt) <= 0.1] == 0)))
    truth("one beyond 0.6 s", bool(np.all(g[np.abs(tt) >= 0.6] == 1)))
    check("half-way up the taper at 0.35 s", float(g[np.argmin(np.abs(tt - 0.35))]), 0.5, 0.01, absolute=True)

    print("Detector geometry")
    check("H1-L1 light travel time", dets.light_travel_time("H1", "L1") * 1e3, 10.01, 0.002, "ms")
    ov = dets.tensor_overlap("H1", "L1")
    truth(f"H1 and L1 nearly anti-aligned (tensor overlap {ov:+.3f})", -1.0 < ov < -0.7)
    ra, dec = RNG.uniform(0, 2 * np.pi, 40000), np.arcsin(RNG.uniform(-1, 1, 40000))
    gm = 1.234
    fp, fc = dets.antenna_pattern("V1", ra, dec, RNG.uniform(0, np.pi, 40000), gm)
    check("sky average of F+^2 + Fx^2 = 2/5", float(np.mean(fp ** 2 + fc ** 2)), 0.4, 0.01)
    dt = dets.time_delay_from_geocenter("H1", ra, dec, gm) - dets.time_delay_from_geocenter("L1", ra, dec, gm)
    truth("no sky position gives an H1-L1 delay beyond the light travel time",
          bool(np.all(np.abs(dt) <= dets.light_travel_time("H1", "L1") * (1 + 1e-12))))
    # a source directly above a detector reaches it before the Earth's centre, by R_earth / c
    v = dets.DETECTORS["H1"].vertex
    zen_dec = np.arcsin(v[2] / np.linalg.norm(v))
    zen_ra = (np.arctan2(v[1], v[0]) + gm) % (2 * np.pi)
    check("source overhead: arrives earlier by |vertex| / c", -dets.time_delay_from_geocenter("H1", zen_ra, zen_dec, gm),
          float(np.linalg.norm(v) / dets.C_SI), 1e-9, "s")

    print("Time")
    check("GPS - UTC at GW170817 (2017)", dets.gps_minus_utc(1187008882), 18, 0, "s", absolute=True)
    check("GPS - UTC at GW150914 (2015)", dets.gps_minus_utc(1126259462), 17, 0, "s", absolute=True)
    j2000 = 630763213                                   # 2000-01-01 12:00:00 UTC (GPS - UTC = 13 s)
    check("GMST at J2000.0 = 280.46062 deg", float(np.degrees(dets.gmst(j2000))), 280.46062, 0.01, "deg",
          absolute=True)
    day = dets.gmst(j2000 + 86400) - dets.gmst(j2000)
    check("sidereal gain per solar day (deg)", float(np.degrees(day) % 360), 0.98565, 2e-4)

    print("Gamma-ray pulse (Norris et al. 1996 shape)")
    amp, tp, sr, sd = 100.0, 0.5, 0.12, 0.3
    check("peak value at t_peak", float(gbm.norris(np.array([tp]), amp, tp, sr, sd)[0]), amp, 1e-12)
    t_on = gbm.onset_time(tp, sr, fraction=0.1)
    check("pulse at the onset time = 10% of the peak", float(gbm.norris(np.array([t_on]), amp, tp, sr, sd)[0]),
          10.0, 1e-9)

    print("Speed-of-gravity and Shapiro bounds (Abbott et al. 2017, ApJL 848, L13)")
    lo, hi = fundamental.speed_bounds(1.74, 0.05, 26.0)
    check("upper bound, 1.74 + 0.05 s over 26 Mpc", hi, 7e-16, 0.05)
    check("lower bound, 10 s emission window", lo, -3e-15, 0.05)
    lo, hi = fundamental.shapiro_bounds(1.74, 0.05, 26.0)
    check("Shapiro: gamma_GW - gamma_EM lower", lo, -2.6e-7, 0.03)
    check("Shapiro: gamma_GW - gamma_EM upper", hi, 1.2e-6, 0.03)

    print()
    if FAILURES:
        print(f"{len(FAILURES)} CHECK(S) FAILED: {', '.join(FAILURES)}")
        return 1
    print("All signal, geometry and bound checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
