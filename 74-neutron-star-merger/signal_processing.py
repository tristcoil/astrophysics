"""Signal processing: noise spectra, whitening, gating, decimation, matched
filtering and the Q-transform.

Adapted from project C1 (02-gravitational-waves), which found GW150914 with
the same tools; the additions for GW170817 are the "inverse Tukey" gate the
2017 searches used to blank the Livingston glitch, decimation of the 16 kHz
glitch-subtracted frame, noise spectra from data with holes in it, and a
matched filter for frequency-domain (TaylorF2) templates.

Conventions. Fourier transforms follow numpy (``X_k = sum_n x_n e^{-2 pi i k n/N}``);
continuous-transform quantities are ``dt * X_k``. PSDs are one-sided, in
strain^2/Hz. The noise-weighted inner product is::

    <a, b> = 4 Re sum_{f>0} a(f) b*(f) / S(f) df
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import signal as sig

# --------------------------------------------------------------------------
# Noise spectrum
# --------------------------------------------------------------------------


def median_bias(n: int) -> float:
    """Ratio of the median to the mean of n exponential (chi^2_2) variables.

    Welch's median average of n periodograms is low by this factor
    (the same correction scipy.signal.welch applies).
    """
    ii = 2.0 * np.arange(1, (n - 1) // 2 + 1)
    return float(1.0 + np.sum(1.0 / (ii + 1.0) - 1.0 / ii))


def welch_psd(x: np.ndarray, fs: float, segment_s: float, *, good: np.ndarray | None = None,
              average: str = "median"):
    """One-sided PSD by Welch's method, using only segments that are wholly "good".

    The data are cut into half-overlapping Hann-windowed segments; each one's
    periodogram estimates the spectrum, and the median across segments is
    robust against the few that contain a glitch -- or the signal. ``good`` is
    a boolean mask per sample (False = leave out: the signal, flagged seconds).

    Returns ``(frequencies, psd, n_segments)``.
    """
    nper = int(round(segment_s * fs))
    step = nper // 2
    starts = np.arange(0, len(x) - nper + 1, step)
    if good is not None:
        bad_cum = np.concatenate([[0], np.cumsum(~good)])
        starts = starts[(bad_cum[starts + nper] - bad_cum[starts]) == 0]
    win = sig.windows.hann(nper, sym=False)
    scale = 1.0 / (fs * np.sum(win ** 2))
    freqs = np.fft.rfftfreq(nper, 1.0 / fs)
    pxx = np.empty((len(starts), len(freqs)))
    for i, s in enumerate(starts):
        seg = x[s:s + nper]
        pxx[i] = np.abs(np.fft.rfft((seg - seg.mean()) * win)) ** 2
    pxx *= scale
    if nper % 2 == 0:
        pxx[:, 1:-1] *= 2.0       # one-sided: fold negative frequencies (not DC, Nyquist)
    else:
        pxx[:, 1:] *= 2.0
    if average == "median":
        psd = np.median(pxx, axis=0) / median_bias(len(starts))
    else:
        psd = pxx.mean(axis=0)
    return freqs, psd, len(starts)


def horizon_distance_mpc(freqs, psd, m1, m2, *, f_low, f_high=None, snr=8.0):
    """Distance (Mpc) at which an optimally placed and oriented binary gives ``snr``.

    The horizon of the papers: a face-on source directly overhead, with
    restricted TaylorF2 amplitude to the innermost stable circular orbit.
    Integrates |h(f)|^2 / S(f) with h at 1 Mpc.
    """
    import waveforms as wf
    f_isco = float(wf.f_isco(m1 + m2))
    f_high = min(f_high or f_isco, f_isco)
    sel = (freqs >= f_low) & (freqs <= f_high) & (psd > 0)
    f = freqs[sel]
    amp = wf.amplitude(f, m1, m2, 1.0)
    df = freqs[1] - freqs[0]
    rho_1mpc = np.sqrt(4.0 * np.sum(amp ** 2 / psd[sel]) * df)
    return float(rho_1mpc / snr)


# --------------------------------------------------------------------------
# Windows, gating, filtering, decimation
# --------------------------------------------------------------------------


def tukey(n: int, alpha: float) -> np.ndarray:
    """A window flat in the middle with cosine tapers covering ``alpha`` of its length."""
    return sig.windows.tukey(n, alpha)


def inverse_tukey(n: int, fs: float, centre_index: float, zero_half_s: float,
                  taper_s: float) -> np.ndarray:
    """A gate: 1 everywhere except a zeroed stretch with cosine roll-offs.

    Zero within ``zero_half_s`` of the centre, rising as a half-cosine to 1
    over the next ``taper_s`` on each side. This is the window the 2017
    searches multiplied into the Livingston data to remove the glitch 1.1 s
    before the merger (Abbott et al. 2017, PRL 119, 161101, Fig. 2).
    """
    t = (np.arange(n) - centre_index) / fs
    d = np.abs(t)
    w = np.ones(n)
    w[d <= zero_half_s] = 0.0
    ramp = (d > zero_half_s) & (d < zero_half_s + taper_s)
    w[ramp] = 0.5 * (1.0 - np.cos(np.pi * (d[ramp] - zero_half_s) / taper_s))
    return w


def bandpass(x: np.ndarray, fs: float, flo: float, fhi: float, *, order: int = 4) -> np.ndarray:
    """Zero-phase Butterworth band-pass (run forwards then backwards)."""
    sos = sig.butter(order, [flo, fhi], btype="bandpass", fs=fs, output="sos")
    return sig.sosfiltfilt(sos, x)


def decimation_filter(factor: int, fs_in: float, *, passband_hz: float, numtaps: int = 2049,
                      beta: float = 12.0) -> np.ndarray:
    """Linear-phase low-pass FIR for decimating by ``factor``.

    Kaiser-windowed sinc with its -6 dB point midway between ``passband_hz``
    and the new Nyquist frequency; beta = 12 gives ~120 dB stop-band rejection.
    """
    nyq_out = fs_in / factor / 2.0
    cutoff = 0.5 * (passband_hz + nyq_out)
    return sig.firwin(numtaps, cutoff, window=("kaiser", beta), fs=fs_in)


def decimate(x: np.ndarray, factor: int, fs_in: float, *, passband_hz: float = 1900.0,
             numtaps: int = 2049) -> np.ndarray:
    """Low-pass and keep every ``factor``-th sample, with no phase shift.

    Polyphase filtering (scipy's resample_poly) with the linear-phase FIR of
    ``decimation_filter``; resample_poly compensates the filter's delay, so
    sample k of the output sits at exactly the time of input sample k*factor.
    """
    h = decimation_filter(factor, fs_in, passband_hz=passband_hz, numtaps=numtaps)
    return sig.resample_poly(x, 1, factor, window=h)   # unit DC gain (up = 1)


def whiten(x: np.ndarray, fs: float, psd_freqs: np.ndarray, psd: np.ndarray,
           *, taper_alpha: float) -> np.ndarray:
    """Divide the data by its noise amplitude, frequency by frequency.

    Stationary Gaussian noise described by ``psd`` comes out white with unit
    variance per sample: for such noise ``E|X_k|^2 = N S(f_k) fs / 2``.
    The taper is applied first so the wrap-around jump between the last and
    first sample does not ring through the result; tapered ends are unusable.
    """
    n = len(x)
    xf = np.fft.rfft(x * tukey(n, taper_alpha))
    f = np.fft.rfftfreq(n, 1.0 / fs)
    s = np.interp(f, psd_freqs, psd)
    xf /= np.sqrt(s * fs / 2.0)
    xf[0] = 0.0
    return np.fft.irfft(xf, n=n)


def robust_sigma(x: np.ndarray) -> float:
    """Standard deviation from the median absolute deviation (glitch-proof)."""
    return float(1.4826 * np.median(np.abs(x - np.median(x))))


# --------------------------------------------------------------------------
# Matched filtering with frequency-domain templates
# --------------------------------------------------------------------------


@dataclass
class FilterData:
    """A stretch of one detector's data, prepared for matched filtering.

    ``data_fd`` is dt * rfft of the tapered data; ``inv_psd`` is 1/S(f) on the
    same grid, zero outside the analysis band. Built once per detector and
    reused for every template.
    """

    ifo: str
    gps_start: float
    fs: float
    n: int
    freqs: np.ndarray
    data_fd: np.ndarray
    inv_psd: np.ndarray

    @property
    def df(self) -> float:
        return self.fs / self.n

    @property
    def duration(self) -> float:
        return self.n / self.fs

    def times(self) -> np.ndarray:
        """GPS time of each matched-filter output sample."""
        return self.gps_start + np.arange(self.n) / self.fs

    def sigma(self, h_fd: np.ndarray, band=None) -> float:
        """Template norm sqrt(<h, h>): the SNR of a signal exactly equal to h."""
        w = self._weights(band)
        return float(np.sqrt(4.0 * self.df * np.sum((h_fd.real ** 2 + h_fd.imag ** 2) * w)))

    def _weights(self, band):
        if band is None:
            return self.inv_psd
        return np.where((self.freqs >= band[0]) & (self.freqs < band[1]), self.inv_psd, 0.0)

    def filter(self, h_fd: np.ndarray, band=None):
        """Complex matched-filter output z(t) and the template norm sigma.

        ``h_fd`` is a template with coalescence at t = 0 on this grid. Then::

            z(t) = 4 sum_{f>0} d(f) h*(f) / S(f) e^{2 pi i f t} df

        peaks at t = the signal's coalescence time (relative to gps_start),
        |z| / sigma is the SNR maximised over the signal's phase, and
        arg z is that phase. Summing only positive frequencies supplies the
        90-degree-shifted template for free.
        """
        w = self._weights(band)
        q = np.zeros(self.n, dtype=complex)
        q[: len(self.freqs)] = self.data_fd * np.conj(h_fd) * w
        z = np.fft.ifft(q)
        z *= 4.0 * self.n * self.df
        return z, self.sigma(h_fd, band)


def prepare_filter_data(ifo: str, x: np.ndarray, gps_start: float, fs: float, psd_freqs,
                        psd, *, f_low: float, f_high: float, taper_alpha: float) -> FilterData:
    n = len(x)
    freqs = np.fft.rfftfreq(n, 1.0 / fs)
    s = np.interp(freqs, psd_freqs, psd)
    inv = np.where((freqs >= f_low) & (freqs <= f_high), 1.0 / s, 0.0)
    data_fd = np.fft.rfft(x * tukey(n, taper_alpha)) / fs
    return FilterData(ifo=ifo, gps_start=gps_start, fs=fs, n=n, freqs=freqs, data_fd=data_fd,
                      inv_psd=inv)


def chisq_band_edges(fd: FilterData, h_fd: np.ndarray, nbins: int) -> np.ndarray:
    """Frequency edges splitting the template into ``nbins`` bands of equal expected SNR."""
    cum = np.cumsum((h_fd.real ** 2 + h_fd.imag ** 2) * fd.inv_psd)
    cum /= cum[-1]
    idx = np.searchsorted(cum, np.linspace(0.0, 1.0, nbins + 1)[1:-1])
    f_low = fd.freqs[np.argmax(fd.inv_psd > 0)]
    return np.concatenate([[f_low], fd.freqs[idx], [np.inf]])


def chisq(fd: FilterData, h_fd: np.ndarray, indices: np.ndarray, nbins: int = 16) -> np.ndarray:
    """Allen's (2005) chi-squared signal-consistency test at chosen output samples.

    The matched filter is re-run in ``nbins`` bands each expected to carry
    1/p of a real signal's SNR::

        chi^2 = p * sum_l |rho_l - rho / p|^2,     2p - 2 degrees of freedom.

    A glitch that correlates with the template does so in the wrong bands.
    """
    edges = chisq_band_edges(fd, h_fd, nbins)
    sigma = fd.sigma(h_fd)
    parts = [fd.filter(h_fd, band=(lo, hi))[0][indices] / sigma
             for lo, hi in zip(edges[:-1], edges[1:])]
    rho = np.sum(parts, axis=0)
    return nbins * np.sum([np.abs(r - rho / nbins) ** 2 for r in parts], axis=0)


def reweighted_snr(snr, chisq_value, dof):
    """rho_hat = rho / {[1 + (chi2_r)^3] / 2}^(1/6) when chi2_r > 1 (the O1/O2 PyCBC statistic)."""
    snr = np.asarray(snr, float)
    chi_r = np.asarray(chisq_value, float) / dof
    factor = np.where(chi_r > 1.0, ((1.0 + chi_r ** 3) / 2.0) ** (1.0 / 6.0), 1.0)
    return snr / factor


def peak_time(t: np.ndarray, y: np.ndarray) -> float:
    """Time of the maximum of ``y``, refined by a parabola through the top three points."""
    i = int(np.argmax(y))
    if 0 < i < len(y) - 1:
        y0, y1, y2 = y[i - 1: i + 2]
        denom = y0 - 2 * y1 + y2
        if denom != 0:
            return float(t[i] + 0.5 * (y0 - y2) / denom * (t[1] - t[0]))
    return float(t[i])


# --------------------------------------------------------------------------
# Time-frequency: the Q-transform
# --------------------------------------------------------------------------


@dataclass
class QPlane:
    """One Q-transform plane: normalised energy on a (frequency, time) grid."""

    q: float
    frequencies: np.ndarray   # row centre frequencies, Hz
    times: np.ndarray         # seconds, relative to the segment's reference time
    energy: np.ndarray        # shape (n_freq, n_time), normalised


def _q_frequencies(q, f_range, mismatch, duration):
    """Row frequencies for one Q, logarithmically spaced by the mismatch rule."""
    dm = 2.0 * np.sqrt(mismatch / 3.0)
    span = np.log(f_range[1] / f_range[0]) * np.sqrt(2.0 + q ** 2) / 2.0
    n = max(int(np.ceil(span / dm)), 1)
    step = span / n
    f = f_range[0] * np.exp(2.0 / np.sqrt(2.0 + q ** 2) * (np.arange(n) + 0.5) * step)
    return np.unique(np.round(f * duration) / duration)


def q_transform(white: np.ndarray, fs: float, *, q: float, f_range, mismatch: float,
                time_step: float = 1e-2, t_ref: float = 0.0,
                norm_mask: np.ndarray | None = None, out_window=None) -> QPlane:
    """Q-transform of whitened data at a single quality factor.

    Each row is a band-pass around f0 whose width grows with f0 (a bisquare
    window of half-width f0 sqrt(11) / q; Chatterji 2005, as in LIGO's Omega
    and gwpy tools). A fixed Q is a fixed number of cycles per tile: long,
    frequency-sharp tiles at low frequency and short ones at high frequency,
    which follows a chirp. Tile energy |row|^2 is normalised by the row's
    median / ln 2 so Gaussian noise averages 1 and energy Z has chance
    probability e^-Z. ``out_window`` (seconds relative to t_ref) limits the
    stored output to save memory on long stretches.
    """
    n = len(white)
    duration = n / fs
    xf = np.fft.fft(white)
    freqs = _q_frequencies(q, f_range, mismatch, duration)
    q_prime = q / np.sqrt(11.0)
    widest = 2 * int(freqs[-1] / q_prime * duration) + 1
    n_out = int(2 ** np.ceil(np.log2(max(duration / time_step, widest))))
    times = np.arange(n_out) * duration / n_out - t_ref
    keep = np.ones(n_out, bool) if out_window is None else (
        (times >= out_window[0]) & (times <= out_window[1]))
    mask = None if norm_mask is None else _resample_mask(norm_mask, n_out)
    energy = np.empty((len(freqs), int(keep.sum())))
    for i, f0 in enumerate(freqs):
        half = int(f0 / q_prime * duration)
        j = np.arange(-half, half + 1)
        window = (1.0 - (j / (duration * f0 / q_prime)) ** 2) ** 2
        k0 = int(round(f0 * duration))
        row = np.zeros(n_out, dtype=complex)
        row[j % n_out] = xf[(k0 + j) % n] * window
        e = np.abs(np.fft.ifft(row)) ** 2
        ref = e if mask is None else e[mask]
        energy[i] = e[keep] / (np.median(ref) / np.log(2.0))
    return QPlane(q=float(q), frequencies=freqs, times=times[keep], energy=energy)


def _resample_mask(mask: np.ndarray, n_out: int) -> np.ndarray:
    idx = (np.arange(n_out) * len(mask) / n_out).astype(int)
    return mask[idx]


# --------------------------------------------------------------------------
# Audio
# --------------------------------------------------------------------------


def frequency_shift(x: np.ndarray, fs: float, shift_hz: float) -> np.ndarray:
    """Move every frequency component up by ``shift_hz`` (single-sideband shift).

    The analytic signal has only positive frequencies, so multiplying it by
    exp(2 pi i shift t) slides the spectrum up without a mirror image: the
    same sweep, timed exactly as it happened, in a range speakers reproduce.
    """
    t = np.arange(len(x)) / fs
    return np.real(sig.hilbert(x) * np.exp(2j * np.pi * shift_hz * t))
