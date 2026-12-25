"""Loading the strain data: three versions, three detectors.

Three versions of the same 17 August 2017 data are used (see config.STRAIN_VERSIONS):

- **c00**: what the detectors' online calibration produced that day, which is
  what the searches ran on. Livingston contains a loud instrumental glitch
  1.1 s before the merger.
- **gwtc1**: the final calibration (C02) released with the GWTC-1 catalogue,
  with Hanford's laser-beam-jitter noise subtracted. Livingston still has the
  glitch in it.
- **clean**: gwtc1, except that Livingston comes from the 16 kHz frame
  T1700406-v3, in which a BayesWave wavelet model of the glitch has been
  subtracted (Pankow et al. 2018, PRD 98, 084016). We decimate it to 4 kHz
  ourselves. This is the data GWTC-1's parameter estimation used.

The frame holds three channels and they obey C02 - glitch = T1700406_v3 exactly;
we check that, and also that our decimation of the frame's C02 channel
reproduces GWOSC's own 4 kHz Livingston file.
"""

from __future__ import annotations

import json
from dataclasses import dataclass

import h5py
import numpy as np

import config
import fetch_data
import gwf
import signal_processing as sp

FRAME_CHANNELS = {
    "c02": "L1:DCH-CLEAN_STRAIN_C02",
    "glitch": "L1:DCH-CLEAN_STRAIN_C02_glitch",
    "clean": "L1:DCH-CLEAN_STRAIN_C02_T1700406_v3",
}
DQ_ALL_PASS = 127


@dataclass
class Strain:
    ifo: str
    version: str
    gps_start: float
    fs: float
    x: np.ndarray
    #: per-second data-quality bitmask (GWOSC convention), aligned with gps_start
    dq: np.ndarray | None = None

    @property
    def duration(self) -> float:
        return len(self.x) / self.fs

    @property
    def gps_end(self) -> float:
        return self.gps_start + self.duration

    def index(self, gps: float) -> int:
        return int(round((gps - self.gps_start) * self.fs))

    def times(self) -> np.ndarray:
        return self.gps_start + np.arange(len(self.x)) / self.fs

    def segment(self, gps_start: float, duration: float) -> np.ndarray:
        i0 = self.index(gps_start)
        n = int(round(duration * self.fs))
        if i0 < 0 or i0 + n > len(self.x):
            raise ValueError(f"{self.ifo} {self.version}: {gps_start}+{duration} outside data")
        return self.x[i0:i0 + n]

    def good_mask(self, exclude=None) -> np.ndarray:
        """Per-sample mask: True where every DQ flag passes and outside ``exclude``
        (seconds relative to the event)."""
        good = np.ones(len(self.x), bool)
        if self.dq is not None:
            per_sec = self.dq == DQ_ALL_PASS
            n_sec = int(round(self.fs))
            good &= np.repeat(per_sec, n_sec)[: len(self.x)]
        if exclude is not None:
            t = self.times() - config.EVENT_GPS
            good &= ~((t >= exclude[0]) & (t <= exclude[1]))
        return good


def _read_hdf5(path, ifo, version) -> Strain:
    with h5py.File(path, "r") as f:
        ds = f["strain/Strain"]
        x = ds[()]
        g0 = float(ds.attrs["Xstart"])
        dt = float(ds.attrs["Xspacing"])
        dq = f["quality/simple/DQmask"][()].astype(int)
    return Strain(ifo, version, g0, 1.0 / dt, x, dq)


def _frame_channel_4k(kind: str) -> tuple[float, np.ndarray]:
    """One channel of the glitch-subtracted frame, decimated 16 -> 4 kHz (cached)."""
    cache = config.DERIVED_DIR / f"L1_frame_{kind}_4khz.npy"
    meta = config.DERIVED_DIR / "L1_frame_4khz.json"
    if cache.exists() and meta.exists():
        return json.loads(meta.read_text())["gps_start"], np.load(cache, mmap_mode="r")
    g0, dt, x16 = gwf.read_channel(fetch_data.FRAME_PATH, FRAME_CHANNELS[kind])
    factor = int(round(config.FRAME_SAMPLE_RATE / config.SAMPLE_RATE))
    assert abs(1.0 / dt - config.FRAME_SAMPLE_RATE) < 1e-6
    x4 = sp.decimate(x16, factor, config.FRAME_SAMPLE_RATE)
    del x16
    np.save(cache, x4)
    meta.write_text(json.dumps({"gps_start": g0, "fs": config.SAMPLE_RATE,
                                "source": fetch_data.FRAME_PATH.name,
                                "decimation": "Kaiser FIR, 2049 taps, flat to 1.85 kHz"}))
    return g0, np.load(cache, mmap_mode="r")


def load(version: str, ifo: str) -> Strain:
    """Strain of one detector in one version (see the module docstring)."""
    if version not in config.STRAIN_VERSIONS:
        raise ValueError(version)
    if version == "clean" and ifo == "L1":
        g0, x = _frame_channel_4k("clean")
        ref = _read_hdf5(fetch_data.strain_path("gwtc1", "L1"), "L1", "gwtc1")
        # the frame has no DQ vector: take GWTC-1's for the seconds it covers
        s0 = int(round(g0 - ref.gps_start))
        n_sec = int(round(len(x) / config.SAMPLE_RATE))
        dq = np.full(n_sec, DQ_ALL_PASS)
        lo, hi = max(s0, 0), min(s0 + n_sec, len(ref.dq))
        dq[lo - s0:hi - s0] = ref.dq[lo:hi]
        # the glitch flag is about the glitch, which this version has removed
        t_sec = g0 + np.arange(n_sec) - config.EVENT_GPS
        dq[(t_sec >= -3) & (t_sec <= 3)] = DQ_ALL_PASS
        return Strain("L1", "clean", g0, float(config.SAMPLE_RATE), np.asarray(x), dq)
    if version == "clean":
        version_file = "gwtc1"
    else:
        version_file = version
    s = _read_hdf5(fetch_data.strain_path(version_file, ifo), ifo, version)
    return s


def glitch_model_4k() -> tuple[float, np.ndarray]:
    """BayesWave's model of the Livingston glitch, at 4 kHz."""
    return _frame_channel_4k("glitch")


# --------------------------------------------------------------------------- noise

def psd(version: str, ifo: str, *, exclude=config.PSD_EXCLUDE_S, segment_s=config.PSD_SEGMENT_S):
    """Median-Welch noise PSD from all flagged-good data away from the event (cached)."""
    cache = config.DERIVED_DIR / f"psd_{version}_{ifo}.npz"
    if cache.exists():
        z = np.load(cache)
        return z["freqs"], z["psd"], int(z["n_segments"])
    s = load(version, ifo)
    freqs, p, n = sp.welch_psd(np.asarray(s.x), s.fs, segment_s, good=s.good_mask(exclude),
                               average=config.PSD_AVERAGE)
    np.savez(cache, freqs=freqs, psd=p, n_segments=n)
    return freqs, p, n


def validate_frame() -> dict:
    """Checks on the glitch-subtracted frame: channel arithmetic and our decimation."""
    out = {}
    g0, dt, c02 = gwf.read_channel(fetch_data.FRAME_PATH, FRAME_CHANNELS["c02"])
    _, _, glitch = gwf.read_channel(fetch_data.FRAME_PATH, FRAME_CHANNELS["glitch"])
    _, _, clean = gwf.read_channel(fetch_data.FRAME_PATH, FRAME_CHANNELS["clean"])
    out["frame_gps_start"] = g0
    out["frame_duration_s"] = len(c02) * dt
    out["c02_minus_glitch_equals_clean"] = bool(np.array_equal(c02 - glitch, clean))
    nz = np.flatnonzero(glitch)
    out["glitch_model_span_gps"] = [g0 + nz[0] * dt, g0 + (nz[-1] + 1) * dt]
    out["glitch_model_peak_abs_strain"] = float(np.max(np.abs(glitch)))
    out["glitch_model_peak_gps"] = g0 + int(np.argmax(np.abs(glitch))) * dt
    del c02, glitch, clean

    # Our decimation of the frame's C02 channel against GWOSC's 4 kHz L1 file
    g4, c02_4k = _frame_channel_4k("c02")
    ref = load("gwtc1", "L1")
    i0 = ref.index(g4)
    n = min(len(c02_4k), len(ref.x) - i0)
    a = np.asarray(c02_4k[:n])
    b = ref.x[i0:i0 + n]
    out["overlap_s"] = n / config.SAMPLE_RATE
    # Transfer function GWOSC = H(f) * ours over a signal-free stretch: the same
    # data give coherence 1 and zero phase; |H| then shows GWOSC's anti-alias filter.
    from scipy import signal as ssig
    fs = config.SAMPLE_RATE
    sel = slice(fs * 400, fs * 2200)       # 183 s to 2000 s after the frame start
    f, pab = ssig.csd(a[sel], b[sel], fs=fs, nperseg=fs * 4)
    _, paa = ssig.welch(a[sel], fs=fs, nperseg=fs * 4)
    _, pbb = ssig.welch(b[sel], fs=fs, nperseg=fs * 4)
    h = pab / paa
    coh = np.abs(pab) ** 2 / (paa * pbb)
    band = (f >= 10) & (f <= 1600)
    out["gwosc_over_ours_min_coherence_10_1600hz"] = float(coh[band].min())
    out["gwosc_over_ours_max_abs_phase_rad_10_1600hz"] = float(np.max(np.abs(np.angle(h[band]))))
    out["gwosc_over_ours_gain_range_10_1600hz"] = [float(np.abs(h[band]).min()),
                                                   float(np.abs(h[band]).max())]
    out["gwosc_over_ours_gain_at_hz"] = {str(int(f0)): float(np.abs(h[np.argmin(np.abs(f - f0))]))
                                         for f0 in (20, 100, 400, 1000, 1600, 1650, 1700, 1750,
                                                    1800, 1900)}
    out["transfer_function"] = {"freqs": f[f <= 1950][::4].tolist(),
                                "gain": np.abs(h[f <= 1950][::4]).tolist()}
    return out
