"""Velocities of both stars of AI Phe, measured from 36 public HARPS spectra.

Every spectrum of a double-lined binary is the sum of two stellar spectra, each
Doppler-shifted by its own star's motion:

    O_j(x) = A(x - a_j) + B(x - b_j),        x = ln(wavelength),

because a velocity v shifts ln(wavelength) by v/c for every line alike. With 36
spectra taken at different phases there are far more measurements than unknowns, so
we can solve for the two stars' separate spectra A and B *and* the velocities
("spectral disentangling", Simon & Sturm 1994; here in Fourier space, after Hadrava
1995). No model atmosphere enters.

In Fourier space a shift is a phase factor, and each frequency k separates into two
unknown complex numbers:

    O_j(k) = A(k) exp(-i k a_j) + B(k) exp(-i k b_j).

The loop: (1) given velocities, solve for A and B at every k by least squares;
(2) given A and B, move each spectrum's two velocities to the best fit; repeat.
Starting velocities come from a two-star fit with the Sun's spectrum as template for both.

What this fixes and what it leaves open: the *changes* of both velocities are measured,
but adding a constant to all a_j only relabels A. So each star has one unknown zero
point, irrelevant for masses. We set it with the solar atlas.

Only spectral detail on scales of about 3-400 km/s is used: slower variations are the
instrument's continuum, faster ones are noise.
"""

from __future__ import annotations

import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numpy as np
from astropy.io import fits
from scipy.ndimage import maximum_filter1d, median_filter, uniform_filter1d

import eclipse as ec
from velocities import RV, utc_to_tdb_days

C_KMS = cfg.C_LIGHT / 1e3
STEP = 0.5                                  # km/s per grid point
#: Clean stretches in air wavelength (Angstrom): no strong telluric bands, no Balmer lines,
#: no gap between HARPS's two detectors (5304-5337).
RANGES = [(4400, 4470), (4470, 4540), (4540, 4610), (4610, 4680), (4680, 4750), (4750, 4820),
          (4895, 4970), (4970, 5045), (5045, 5120), (5120, 5200), (5200, 5295),
          (5345, 5430), (5430, 5520), (5520, 5610), (5610, 5700), (5700, 5790), (5790, 5860),
          (6030, 6130), (6130, 6260)]
K_LOW, K_HIGH = 1 / 400.0, 1 / 4.0         # cycles per km/s kept


def air_from_vacuum(lam_vac):
    """Ciddor (1996), as used by the VALD line list."""
    s2 = (1e4 / lam_vac) ** 2
    n = 1 + 0.05792105 / (238.0185 - s2) + 0.00167917 / (57.362 - s2)
    return lam_vac / n


def _normalise(flux: np.ndarray, width: int) -> np.ndarray:
    """1 - flux/continuum, the continuum being a smoothed running maximum of a lightly
    smoothed spectrum (exact level is irrelevant: slow variations are filtered out)."""
    s = uniform_filter1d(flux, 15)
    c = uniform_filter1d(maximum_filter1d(s, width), width)
    return 1.0 - flux / np.maximum(c, 1e-6)


class SpectrumSet:
    """HARPS spectra resampled to uniform ln(wavelength), cut into segments, transformed.
    ``index`` keeps only some of the segments; ``band`` is the range of detail used; ``raw`` leaves
    the cosmic-ray hits in."""

    def __init__(self, index=None, band: tuple[float, float] = (K_LOW, K_HIGH), raw: bool = False):
        cache = cfg.CACHE_DIR / ("harps_raw.npz" if raw else "harps_clean.npz")
        if not cache.exists():
            (_read_segments if raw else _clean_segments)(cache)
        z = np.load(cache)
        self.t, self.snr, self.hits = z["t"], z["snr"], z["hits"]
        self.index, self.band = list(range(len(RANGES)) if index is None else index), band
        self.seg = [z[f"s{i}"] for i in self.index]
        self.nseg, self.n = len(self.seg), self.t.size
        self.freq, self.F, self.W = [], [], []
        for s in self.seg:
            n = s.shape[1]
            taper = np.ones(n)
            m = int(0.04 * n)
            ramp = 0.5 * (1 - np.cos(np.pi * (np.arange(m) + 0.5) / m))
            taper[:m], taper[-m:] = ramp, ramp[::-1]
            k = np.fft.rfftfreq(n, d=STEP)              # cycles per km/s
            keep = (k >= band[0]) & (k <= band[1])
            f = np.fft.rfft((s - s.mean(axis=1, keepdims=True)) * taper, axis=1)[:, keep]
            self.freq.append(k[keep])
            self.F.append(f)
            # noise power of each spectrum in this segment, from the highest frequencies
            hi = (k > 0.45) & (k < 0.95)
            pn = np.mean(np.abs(np.fft.rfft(s * taper, axis=1)[:, hi]) ** 2, axis=1)
            self.W.append(1.0 / pn)


def _read_segments(cache: Path) -> None:
    """Cut the HARPS files into normalised segments."""
    t, snr, rows = [], [], []
    for i in cfg.HARPS_IDS:
        with fits.open(cfg.RAW_DIR / "harps" / f"{i.replace(':', '')}.fits") as h:
            hdr, d = h[0].header, h[1].data
            wave, flux = np.array(d["WAVE"][0], float), np.array(d["FLUX"][0], float)
            assert hdr["SPECSYS"] == "BARYCENT"
            t.append(float(hdr["HIERARCH ESO DRS BJD"]))          # barycentric, UTC scale
            snr.append(hdr["SNR"])
        lw = np.log(wave)
        segs = []
        for lo, hi in RANGES:
            n = int(np.log(hi / lo) * C_KMS / STEP)
            segs.append(_normalise(np.interp(np.log(lo) + np.arange(n) * STEP / C_KMS, lw, flux), int(300 / STEP)))
        rows.append(segs)
    order = np.argsort(t)
    bjd = np.array(t)[order]
    np.savez_compressed(cache, t=bjd + utc_to_tdb_days(bjd), snr=np.array(snr)[order], hits=np.zeros(bjd.size),
                        **{f"s{s}": np.array([rows[i][s] for i in order]) for s in range(len(RANGES))})


def _clean_segments(cache: Path, limit: float = 6.0) -> None:
    """Remove cosmic-ray hits: narrow points brighter than the two separated stars predict.

    A filter that looks at one spectrum at a time cannot do this safely: where two dark lines
    almost touch, the light between them looks like a hit too, and removing it shifts the
    velocities by up to 7 m/s."""
    sp = SpectrumSet(raw=True)
    m = measure(START_ORBIT, verbose=False, sp=sp)
    (A, B), (za, zb) = m["comp"], m["zero"]
    a, b = m["rv"].v1 - za, m["rv"].v2 - zb
    out, hits = {}, np.zeros((sp.n, sp.nseg))
    for s, seg in enumerate(sp.seg):
        n = seg.shape[1]
        k = np.fft.rfftfreq(n, d=STEP)
        keep = (k >= sp.band[0]) & (k <= sp.band[1])
        w, edge, new = -2j * np.pi * k[keep], int(0.05 * n), seg.copy()
        for j in range(sp.n):
            full = np.zeros(k.size, complex)
            full[keep] = A[s] * np.exp(w * a[j]) + B[s] * np.exp(w * b[j])
            model = np.fft.irfft(full, n)
            r = seg[j] - model
            slow = median_filter(r, 601, mode="nearest")            # the instrument's broad trends
            q = r - slow
            bad = q < -limit * 1.4826 * np.median(np.abs(q))         # line depth: brighter = negative
            bad[:edge] = bad[-edge:] = False
            bad = maximum_filter1d(bad, 5)
            new[j] = np.where(bad, model + slow, seg[j])
            hits[j, s] = bad.mean()
        out[f"s{s}"] = new
    np.savez_compressed(cache, t=sp.t, snr=sp.snr, hits=hits.mean(axis=1), **out)


def solar_segments() -> list[np.ndarray]:
    """The Sun's spectrum on the same grids, smoothed to HARPS's resolution."""
    cache = cfg.CACHE_DIR / "solar_segments.npz"
    if cache.exists():
        z = np.load(cache)
        return [z[f"s{i}"] for i in range(len(RANGES))]
    lam, fl = [], []
    with gzip.open(cfg.RAW_DIR / cfg.SOLAR_ATLAS["path"], "rt") as f:
        for line in f:                                   # wavenumber (vacuum), flux, ...
            p = line.split()
            w = 1e8 / float(p[0])
            if 4380 < w < 6300:
                lam.append(w)
                fl.append(float(p[1]))
    lam, fl = np.array(lam), np.array(fl)
    o = np.argsort(lam)
    la, fl = np.log(air_from_vacuum(lam[o])), fl[o]
    out = []
    for lo, hi in RANGES:
        n = int(np.log(hi / lo) * C_KMS / STEP)
        x = np.log(lo) + np.arange(n) * STEP / C_KMS
        y = np.interp(x, la, fl)
        g = np.exp(-0.5 * (np.arange(-20, 21) * STEP / 1.11) ** 2)    # FWHM 2.6 km/s
        y = np.convolve(np.pad(y, 20, mode="edge"), g / g.sum(), mode="valid")
        out.append(_normalise(y, int(300 / STEP)))
    np.savez_compressed(cache, **{f"s{i}": s for i, s in enumerate(out)})
    return out


def _fit_pair(Fj, Wj, freq, A, B, a, b, iters=25, max_step=1.5):
    """Move one spectrum's two velocities to the least-squares fit of A(a) + B(b).

    Gauss-Newton over all segments, with each star's line strength per segment held
    fixed (it is inside A and B). Returns a, b, their 2x2 covariance and chi^2."""
    cov, chi2 = np.eye(2), np.nan
    for _ in range(iters):
        N, g, chi2, n = np.zeros((2, 2)), np.zeros(2), 0.0, 0
        for s, f in enumerate(freq):
            w = -2j * np.pi * f
            ma, mb = A[s] * np.exp(w * a), B[s] * np.exp(w * b)
            r = Fj[s] - ma - mb
            ja, jb = w * ma, w * mb
            N[0, 0] += Wj[s] * np.vdot(ja, ja).real
            N[1, 1] += Wj[s] * np.vdot(jb, jb).real
            N[0, 1] += Wj[s] * np.vdot(ja, jb).real
            g[0] += Wj[s] * np.vdot(ja, r).real
            g[1] += Wj[s] * np.vdot(jb, r).real
            chi2 += Wj[s] * np.vdot(r, r).real
            n += r.size
        N[1, 0] = N[0, 1]
        cov = np.linalg.inv(N)
        d = np.clip(cov @ g, -max_step, max_step)
        a, b = a + d[0], b + d[1]
        if np.abs(d).max() < 1e-6:
            break
    return a, b, cov * chi2 / n, chi2 / n


class Disentangler:
    def __init__(self, sp: SpectrumSet):
        self.sp = sp

    def components(self, a, b, use, ridge=1e-3):
        """Solve for both stars' spectra from the spectra in ``use``."""
        A, B = [], []
        for s, f in enumerate(self.sp.freq):
            w = -2j * np.pi * f
            W = self.sp.W[s][use][:, None]
            pa, pb = np.exp(np.outer(a[use], w)), np.exp(np.outer(b[use], w))
            F = self.sp.F[s][use]
            naa = W.sum(0) * np.ones(f.size)
            nab = (W * pa.conj() * pb).sum(0)
            ra, rb = (W * pa.conj() * F).sum(0), (W * pb.conj() * F).sum(0)
            lam = ridge * naa                      # keeps the ill-determined low k finite
            det = (naa + lam) ** 2 - np.abs(nab) ** 2
            A.append(((naa + lam) * ra - nab * rb) / det)
            B.append(((naa + lam) * rb - nab.conj() * ra) / det)
        return A, B

    def refine(self, a, b, use, leave_one_out: bool, rounds: int, verbose=False):
        """Alternate components and velocities. With ``leave_one_out`` each spectrum is fitted
        with templates built from the others, so its noise cannot pull its own velocity."""
        a, b = a.copy(), b.copy()
        n = self.sp.n
        covs, chi = np.zeros((n, 2, 2)), np.zeros(n)
        for it in range(rounds):
            na, nb_ = a.copy(), b.copy()
            comp = None if leave_one_out else self.components(a, b, use)
            for j in range(n):
                u = use & (np.arange(n) != j) if leave_one_out else use
                A, B = self.components(a, b, u) if leave_one_out else comp
                Fj = [F[j] for F in self.sp.F]
                Wj = [W[j] for W in self.sp.W]
                na[j], nb_[j], covs[j], chi[j] = _fit_pair(Fj, Wj, self.sp.freq, A, B, a[j], b[j])
            # the zero point of each star is arbitrary: hold the mean over ``use`` fixed
            na -= np.mean(na[use] - a[use])
            nb_ -= np.mean(nb_[use] - b[use])
            step = max(np.abs(na - a)[use].max(), np.abs(nb_ - b)[use].max())
            a, b = na, nb_
            if verbose:
                print(f"    round {it + 1}: largest change {1e3 * step:.2f} m/s", flush=True)
            if step < 1e-4:
                break
        return a, b, covs, chi


def first_guess(sp: SpectrumSet, solar_F, orbit: dict, verbose=False):
    """Starting velocities: the known orbit plus one common shift per epoch, found by
    scanning the shift against the solar spectrum used as template for both stars."""
    tp = ec.time_of_periastron(orbit["t0"], orbit["period"], orbit["e"], orbit["omega"], orbit["inc"])
    f, _ = ec.radial_velocity(sp.t, tp, orbit["period"], orbit["e"], orbit["omega"], 1., 1., 0., 0.)
    va, vb = orbit["K1"] * f, -orbit["K2"] * f
    a, b = np.zeros(sp.n), np.zeros(sp.n)
    grid = np.arange(-15, 10.01, 0.5)
    for j in range(sp.n):
        score = []
        for g in grid:
            tot = 0.0
            for s, fr in enumerate(sp.freq):
                w = -2j * np.pi * fr
                T = solar_F[s] * (0.5 * np.exp(w * (va[j] + g)) + 0.5 * np.exp(w * (vb[j] + g)))
                tot += (np.vdot(T, sp.F[s][j]).real) / np.sqrt(np.vdot(T, T).real)
            score.append(tot)
        g = grid[int(np.argmax(score))]
        a[j], b[j] = va[j] + g, vb[j] + g
    if verbose:
        print("    first common shifts (km/s):", np.round(a - va, 1))
    return a, b, f


def solar_transform(sp: SpectrumSet) -> list[np.ndarray]:
    out, segs = [], solar_segments()
    for seg in (segs[i] for i in sp.index):
        n = seg.size
        taper = np.ones(n)
        m = int(0.04 * n)
        ramp = 0.5 * (1 - np.cos(np.pi * (np.arange(m) + 0.5) / m))
        taper[:m], taper[-m:] = ramp, ramp[::-1]
        k = np.fft.rfftfreq(n, d=STEP)
        keep = (k >= sp.band[0]) & (k <= sp.band[1])
        out.append(np.fft.rfft((seg - seg.mean()) * taper)[keep])
    return out


def zero_points(sp, comp, solar_F):
    """Shift of each disentangled spectrum against the Sun's: one number per star, from the
    peak of their cross-correlation."""
    out = []
    for C in comp:
        v = np.arange(-6, 6.001, 0.05)
        cc = np.zeros(v.size)
        for s, fr in enumerate(sp.freq):
            w = -2j * np.pi * fr
            x = np.conj(solar_F[s]) * C[s]
            cc += (x[None, :] * np.exp(-np.outer(v, w))).sum(1).real / np.sqrt(
                np.vdot(solar_F[s], solar_F[s]).real * np.vdot(C[s], C[s]).real)
        i = int(np.argmax(cc))
        p = np.polyfit(v[i - 4:i + 5], cc[i - 4:i + 5], 2)
        out.append(-p[1] / (2 * p[0]))
    return out


def measure(orbit: dict, verbose: bool = True, sp: SpectrumSet | None = None) -> dict:
    """The full measurement. Returns velocities (km/s, solar-atlas zero point), errors and the
    two stars' spectra."""
    sp = sp or SpectrumSet()
    solF = solar_transform(sp)
    a, b, f = first_guess(sp, solF, orbit, verbose)
    # the two line systems must be clearly apart to be told apart
    use = np.abs(a - b) > 12.0
    dis = Disentangler(sp)
    a, b, covs, chi = dis.refine(a, b, use, leave_one_out=False, rounds=12, verbose=verbose)
    a, b, covs, chi = dis.refine(a, b, use, leave_one_out=True, rounds=8, verbose=verbose)
    A, B = dis.components(a, b, use)
    za, zb = zero_points(sp, (A, B), solF)
    if verbose:
        print(f"    zero points against the Sun: star 1 {za:+.3f}, star 2 {zb:+.3f} km/s")
    rho = covs[:, 0, 1] / np.sqrt(covs[:, 0, 0] * covs[:, 1, 1])
    rv = RV("AI Phe", "HARPS (this work)", sp.t, a + za, np.sqrt(covs[:, 0, 0]), b + zb,
            np.sqrt(covs[:, 1, 1]), rho)
    return dict(rv=rv, use=use, chi=chi, comp=(A, B), zero=(za, zb), sp=sp, f=f)


def component_spectrum(sp: SpectrumSet, C: list, seg: int, zero: float) -> tuple[np.ndarray, np.ndarray]:
    """One star's spectrum (line depth, band-limited) in one segment, at the Sun's rest frame."""
    lo, hi = RANGES[sp.index[seg]]
    n = int(np.log(hi / lo) * C_KMS / STEP)
    k = np.fft.rfftfreq(n, d=STEP)
    keep = (k >= sp.band[0]) & (k <= sp.band[1])
    full = np.zeros(k.size, complex)
    full[keep] = C[seg] * np.exp(2j * np.pi * sp.freq[seg] * zero)
    y = np.fft.irfft(full, n)
    lam = np.exp(np.log(lo) + np.arange(n) * STEP / C_KMS)
    return lam, y


#: Known orbit, used only for the starting velocities (Maxted et al. 2020).
START_ORBIT = dict(t0=2459100.59349, period=24.5921766, e=0.1873, omega=np.radians(110.36),
                   inc=np.radians(88.358), K1=51.164, K2=49.106)
#: The same measurement with one choice changed.
CHOICES: dict[str, dict] = {
    "adopted": {},
    "blue half (4400-5200 A)": dict(index=range(0, 10)),
    "red half (5200-6260 A)": dict(index=range(10, 19)),
    "only detail of 6-200 km/s": dict(band=(1 / 200.0, 1 / 6.0)),
    "even segments": dict(index=range(0, 19, 2)),
    "odd segments": dict(index=range(1, 19, 2)),
}
PATH = cfg.DERIVED_DIR / "aiphe_harps.npz"


def run(verbose: bool = True) -> dict:
    """Measure with every choice, save the adopted velocities, and report how much the
    *differences* between epochs depend on the choice (constant offsets do not matter)."""
    out, keep = {}, {}
    for name, kw in CHOICES.items():
        m = measure(START_ORBIT, verbose=False, sp=SpectrumSet(**kw))
        keep[name] = m
        r, ref = m["rv"], keep["adopted"]["rv"]
        d1, d2 = r.v1 - ref.v1, r.v2 - ref.v2
        wide = np.abs(ref.v1 - ref.v2) > 12
        out[name] = dict(offset1=float(d1[wide].mean()), offset2=float(d2[wide].mean()),
                         scatter1=float(d1[wide].std()), scatter2=float(d2[wide].std()),
                         err1=float(np.median(r.s1)), err2=float(np.median(r.s2)))
        if verbose:
            q = out[name]
            print(f"  {name:28s} against adopted: scatter {1e3 * q['scatter1']:.1f}, "
                  f"{1e3 * q['scatter2']:.1f} m/s; offsets {1e3 * q['offset1']:+.0f}, "
                  f"{1e3 * q['offset2']:+.0f} m/s; printed errors {1e3 * q['err1']:.1f}, "
                  f"{1e3 * q['err2']:.1f} m/s", flush=True)
    m = keep["adopted"]
    r, sp = m["rv"], m["sp"]
    show = 7                                              # 4970-5045 A, for the figure
    lam, A = component_spectrum(sp, m["comp"][0], show, m["zero"][0])
    _, B = component_spectrum(sp, m["comp"][1], show, m["zero"][1])
    table = np.array([[k["rv"].v1, k["rv"].s1, k["rv"].v2, k["rv"].s2, k["rv"].rho] for k in keep.values()])
    out["adopted"]["cosmic_ray_share"] = float(np.mean(sp.hits))
    out["adopted"]["chi2_red"] = float(np.median(m["chi"]))
    np.savez_compressed(PATH, t=r.t, choices=np.array(list(keep)), table=table, use=m["use"],
                        chi=m["chi"], zero=np.array(m["zero"]), lam=lam, A=A, B=B,
                        obs=sp.seg[show], snr=sp.snr)
    return out


def load(choice: str = "adopted") -> RV:
    """The saved velocities."""
    z = np.load(PATH)
    v1, s1, v2, s2, rho = z["table"][[str(c) for c in z["choices"]].index(choice)]
    return RV("AI Phe", "HARPS (this work)", z["t"], v1, s1, v2, s2, rho)


if __name__ == "__main__":
    import json
    (cfg.DERIVED_DIR / "aiphe_harps_choices.json").write_text(json.dumps(run(), indent=1))
