"""Gas lines on top of starlight: fit the stars, subtract them, measure what is left.

A galaxy's spectrum is the sum of millions of stars plus the glow of its gas. Stars have
Balmer lines in absorption exactly where the gas has them in emission, so the flux of
H-beta cannot be read off directly. As the MPA-JHU group did for all of SDSS (Tremonti et
al. 2004; Brinchmann et al. 2004) we

  1. fit everything outside the gas lines with a non-negative mix of stars, reddened by one
     dust screen and blurred by the galaxy's internal motions -- but where they used model
     stellar populations, we use MaStar spectra of individual real stars;
  2. subtract that, and take out what is left of slow waves with a running median;
  3. fit all gas lines at once with Gaussians: Balmer lines share one width, forbidden lines
     another, all share one velocity; [O III] and [N II] doublets have fixed 3:1 ratios.
"""

from __future__ import annotations

import multiprocessing as mp
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import config as C  # noqa: E402
import library as L  # noqa: E402
import redshift as Z  # noqa: E402
import spectra as S  # noqa: E402
import templates as T  # noqa: E402

LAM = 10.0**L.LOGLAM
E = S.EMISSION
#: name -> ((wavelength, relative strength), ...), and which width it uses.
GAS = {
    "[O II] 3727": (((E["[O II] 3726"], 0.75), (E["[O II] 3729"], 1.0)), "F"),
    "Hdelta": (((E["Hdelta"], 1.0),), "B"), "Hgamma": (((E["Hgamma"], 1.0),), "B"),
    "Hbeta": (((E["Hbeta"], 1.0),), "B"),
    "[O III] 5007": (((E["[O III] 5007"], 1.0), (E["[O III] 4959"], 1 / 2.98)), "F"),
    "He I 5876": (((E["He I 5876"], 1.0),), "B"),
    "[O I] 6300": (((E["[O I] 6300"], 1.0), (E["[O I] 6364"], 1 / 3.0)), "F"),
    "Halpha": (((E["Halpha"], 1.0),), "B"),
    "[N II] 6584": (((E["[N II] 6584"], 1.0), (E["[N II] 6548"], 1 / 3.05)), "F"),
    "[S II] 6717": (((E["[S II] 6717"], 1.0),), "F"), "[S II] 6731": (((E["[S II] 6731"], 1.0),), "F"),
}
#: Pixels hidden from the star fit: +-HIDE km/s around every line gas can emit, and Na D
#: (interstellar gas absorbs there too).
HIDE = 700.0
HIDDEN = [w for ln, _ in GAS.values() for w, _ in ln] + [3869.86, 3968.59, 3971.20, 4364.44, 7137.77, 4687.02]
SIGMAS = (70.0, 120.0, 170.0, 230.0, 300.0)            #: km/s, trial velocity broadenings
DUST = (0.0, 0.15, 0.3, 0.5, 0.75, 1.0, 1.4, 1.9)      #: trial A_V
_T: dict = {}


def _templates():
    if not _T:
        c = T._cache()
        base = c["singles"]
        _T["names"] = [str(n) for n in c["names"]]
        for s in SIGMAS:
            _T[s] = S.gaussian_smooth(base, s / S.PIX_KMS)
        k = L.dust_curve(LAM)
        _T["dust"] = np.array([10.0 ** (-0.4 * a * k) for a in DUST])
        hide = np.zeros(len(LAM), bool)
        for w in HIDDEN:
            hide |= np.abs(np.log(LAM / w)) * S.C_KMS < HIDE
        hide |= (LAM > 5880) & (LAM < 5905)
        _T["hide"] = hide
    return _T


def rest_frame(plate: dict, i: int, z: float):
    """Slide spectrum i to rest by whole pixels, onto the MaStar grid. No resampling.

    Returns (flux per rest-frame Angstrom, inverse variance, instrumental sigma in pixels,
    leftover velocity in km/s). Milky Way dust is removed (SFD E(B-V) x 0.86, R_V = 3.1).
    """
    loglam = plate["loglam"]
    f, iv = plate["flux"][i].astype(float), Z.weights(plate["flux"][i].astype(float),
                                                      plate["ivar"][i].astype(float), loglam)
    g = 10.0 ** (0.4 * 3.1 * 0.86 * plate["ebv"][i] * L.dust_curve(10.0**loglam))
    x = np.log10(1 + z) / S.DLOG
    s = int(np.round((loglam[0] - L.LOGLAM[0]) / S.DLOG - x))      # MaStar index of data pixel 0
    left = (np.round((loglam[0] - L.LOGLAM[0]) / S.DLOG) - x - s) * S.PIX_KMS
    n = len(L.LOGLAM)
    out_f, out_w, out_d = np.zeros(n), np.zeros(n), np.full(n, 1.0)
    a, b = max(s, 0), min(s + len(loglam), n)
    f1 = f * g * (1 + z)
    w1 = iv / (g * (1 + z)) ** 2
    out_f[a:b], out_w[a:b] = f1[a - s:b - s], w1[a - s:b - s]
    out_d[a:b] = np.clip(plate["disp"][i][a - s:b - s], 0.7, 2.0)
    return out_f, out_w, out_d, left


def fit_stars(f, w):
    """Best non-negative mix of stars x dust. Returns a dict with the model on LAM."""
    t = _templates()
    ww = np.where(t["hide"], 0.0, w)
    good = ww > 0
    J = len(t["names"])
    x, P = np.zeros(J), np.zeros(J, bool)
    best = None

    def trial(sig, k):
        m = t[sig][:, good] * t["dust"][k][good]
        G = (m * ww[good]) @ m.T
        h = m @ (ww[good] * f[good])
        gain = Z._nnls(G, h, x, P)
        return gain, x.copy()

    sig, k = 170.0, 2
    seen = {}
    for _ in range(4):                                        # alternate between dust and blur
        old = (sig, k)
        for kk in range(len(DUST)):
            seen.setdefault((sig, kk), trial(sig, kk) if (sig, kk) not in seen else None)
        k = max(range(len(DUST)), key=lambda q: seen[(sig, q)][0])
        for ss in SIGMAS:
            if (ss, k) not in seen:
                seen[(ss, k)] = trial(ss, k)
        sig = max(SIGMAS, key=lambda q: seen[(q, k)][0])
        if (sig, k) == old:
            break
    amp = seen[(sig, k)][1]
    model = (amp @ t[sig]) * t["dust"][k]
    chi2 = float(np.sum(ww[good] * (f[good] - model[good]) ** 2) / max(good.sum() - 10, 1))
    best = {"model": model, "amp": amp, "sigma": sig, "a_v": DUST[k], "chi2": chi2}
    return best


def slow_residual(r, w, hide, width: int = 200):
    """Running median (200 pixels = 14,000 km/s) of the residual outside the lines."""
    ok = (w > 0) & ~hide
    if ok.sum() < 2 * width:
        return np.zeros_like(r)
    x = np.flatnonzero(ok)
    y = pd.Series(r[ok]).rolling(width, center=True, min_periods=width // 4).median().to_numpy()
    from scipy.ndimage import uniform_filter1d
    y = uniform_filter1d(np.nan_to_num(y), 25, mode="nearest")
    return np.interp(np.arange(len(r)), x, y)


def line_profiles(v, sig_b, sig_f, disp):
    """Unit-flux Gaussians of every gas line, in pixels of the rest grid (flux per A)."""
    out = np.zeros((len(GAS), len(LAM)))
    for q, (parts, kind) in enumerate(GAS.values()):
        sig = sig_b if kind == "B" else sig_f
        for wave, rel in parts:
            c = np.interp(wave, LAM, disp)
            s = np.hypot(sig / S.PIX_KMS, c)
            x0 = (np.log10(wave * (1 + v / S.C_KMS)) - L.LOGLAM[0]) / S.DLOG
            a, b = int(max(x0 - 6 * s, 0)), int(min(x0 + 6 * s + 2, len(LAM)))
            if b - a < 3:
                continue
            u = (np.arange(a, b) - x0) / s
            pix = wave * np.log(10) * S.DLOG                    # A per pixel
            out[q, a:b] += rel * np.exp(-0.5 * u * u) / (np.sqrt(2 * np.pi) * s * pix)
    return out


def fit_lines(r, w, disp, v0: float = 0.0):
    """Gas-line fluxes from a star-subtracted spectrum: linear in flux, 3 nonlinear parameters."""
    from scipy.optimize import minimize
    names = list(GAS)
    near = np.zeros(len(LAM), bool)
    for parts, _ in GAS.values():
        for wave, _ in parts:
            near |= np.abs(np.log(LAM / wave)) * S.C_KMS < 2500
    use = near & (w > 0)
    if use.sum() < 60:
        return None

    def solve(p):
        v, lb, lf = p
        t = line_profiles(v, np.exp(lb), np.exp(lf), disp)[:, use]
        G = (t * w[use]) @ t.T
        h = t @ (w[use] * r[use])
        ok = np.diag(G) > 0
        a = np.zeros(len(names))
        if ok.any():
            a[ok] = np.linalg.solve(G[np.ix_(ok, ok)] + np.diag(np.diag(G)[ok] * 1e-9), h[ok])
        return a, G, h, ok

    def cost(p):
        if abs(p[0] - v0) > 400 or not (np.log(20) < p[1] < np.log(600)) or not (np.log(20) < p[2] < np.log(600)):
            return 1e30
        a, G, h, _ = solve(p)
        return -(2 * a @ h - a @ G @ a)

    best = min((minimize(cost, [v0, np.log(s), np.log(s)], method="Nelder-Mead",
                         options={"xatol": 0.02, "fatol": 0.05, "maxiter": 250,
                                  "initial_simplex": [[v0, np.log(s), np.log(s)], [v0 + 40, np.log(s), np.log(s)],
                                                      [v0, np.log(s) + 0.3, np.log(s)], [v0, np.log(s), np.log(s) + 0.3]]})
                for s in (70.0, 170.0)), key=lambda q: q.fun)
    a, G, h, ok = solve(best.x)
    cov = np.zeros(len(names)) + np.nan
    cov[ok] = np.diag(np.linalg.inv(G[np.ix_(ok, ok)] + np.diag(np.diag(G)[ok] * 1e-9)))
    out = {"v": best.x[0], "sigma_balmer": np.exp(best.x[1]), "sigma_forbidden": np.exp(best.x[2])}
    for q, n in enumerate(names):
        span = np.abs(np.log(LAM / GAS[n][0][-1][0])) * S.C_KMS < 300
        seen = ok[q] and (w[span] > 0).mean() > 0.7
        out[n] = a[q] if seen else np.nan
        out[f"{n}_err"] = np.sqrt(cov[q]) if seen else np.nan
    return out


#: Recombining hydrogen at 10,000 K (Osterbrock & Ferland 2006): fluxes relative to H-beta.
RECOMBINATION = {"Halpha": 2.86, "Hbeta": 1.0, "Hgamma": 0.468}


def calzetti(wave):
    """A(lambda)/A(V) of Calzetti et al. (2000) for galaxies that make stars."""
    x = 1e4 / np.asarray(wave, float)
    k = np.where(x > 1 / 0.63, 2.659 * (-2.156 + 1.509 * x - 0.198 * x**2 + 0.011 * x**3), 2.659 * (-1.857 + 1.040 * x))
    return k / 4.05 + 1.0


def recombination_check(flux, cont, err, law=L.dust_curve, n_boot: int = 40, seed: int = 5) -> dict:
    """Do the hydrogen lines obey atomic physics?

    Recombination fixes H-alpha : H-beta : H-gamma; dust then dims the blue lines more, by a known
    law. In the logarithms of the two ratios to H-beta, galaxies must lie on one straight line that
    starts at the dust-free point. If the stars' own H-beta was subtracted wrongly, all galaxies miss
    about the same equivalent width of it and leave that line. ``flux``, ``cont``, ``err``: (n, 3)
    arrays in the order H-alpha, H-beta, H-gamma. Returns the equivalent width (A) missing from
    H-beta, taking H-gamma as right (as Groves et al. 2012 did), with a bootstrap error.
    """
    from scipy.optimize import minimize_scalar
    flux, cont, err = (np.asarray(v, float) for v in (flux, cont, err))
    ka, kb, kg = law(np.array([E[n] for n in RECOMBINATION]))
    s = (kg - kb) / (ka - kb)
    ra, rb, rg = RECOMBINATION.values()
    rel = err / flux
    sd = np.sqrt(rel[:, 2] ** 2 + ((1 - s) * rel[:, 1]) ** 2 + (s * rel[:, 0]) ** 2 + 0.02**2)

    def solve(k):
        def cost(p):
            hb = np.maximum(flux[k, 1] + p * cont[k, 1], 0.05 * flux[k, 1])
            off = np.log(flux[k, 2] / hb * rb / rg) - s * np.log(flux[k, 0] / hb * rb / ra)
            return np.sum(np.sqrt(1.0 + (off / sd[k]) ** 2))                                     # robust against outliers
        return minimize_scalar(cost, bounds=(-1.5, 1.5), method="bounded").x

    rng, n = np.random.default_rng(seed), len(flux)
    return {"n": n, "missing": float(solve(np.arange(n))),
            "err": float(np.std([solve(rng.integers(0, n, n)) for _ in range(n_boot)]))}


def measure(plate: dict, i: int, z: float, keep: bool = False) -> dict:
    """Everything we read off one galaxy: star mix, D4000, gas lines, stellar H-beta."""
    f, w, disp, left = rest_frame(plate, i, z)
    out = {"plate": plate["plate"], "mjd": plate["mjd"], "fiber": int(plate["fiber"][i]), "z_used": z}
    st = fit_stars(f, w)
    r = f - st["model"]
    t = _templates()
    slow = slow_residual(r, w, t["hide"])
    r = r - slow
    out.update({"star_sigma": st["sigma"], "star_av": st["a_v"], "star_chi2": st["chi2"]})
    g = fit_lines(r, w, disp, v0=-left)
    if g:
        out.update(g)
    cont = st["model"] + slow
    ivar = w
    out["D4000n"], out["D4000n_err"] = S.d4000n(L.LOGLAM, np.where(w > 0, f, np.nan), ivar)
    # gas-free break and Balmer absorption: read from the star model itself
    out["D4000n_stars"] = S.d4000n(L.LOGLAM, cont)
    for n in ("Hbeta", "Hdelta", "Halpha"):
        out[f"stellar_{n}"] = S.equivalent_width(L.LOGLAM, cont, n)
    for n, (parts, _) in GAS.items():
        m = np.abs(np.log(LAM / parts[-1 if n == "[O II] 3727" else 0][0])) * S.C_KMS < 300
        c = np.mean(cont[m])
        out[f"{n}_cont"] = c
    # what H-beta would seem to be to somebody who ignores the starlight's own line
    b = S.EMISSION["Hbeta"]
    core = (np.abs(np.log(LAM / b)) * S.C_KMS < 500) & (w > 0)
    side = (np.abs(np.log(LAM / b)) * S.C_KMS > 500) & (np.abs(np.log(LAM / b)) * S.C_KMS < 1500) & (w > 0)
    out["Hbeta_naive"] = np.nan
    if core.sum() > 12 and side.sum() > 20:
        p = np.polyfit(LAM[side], f[side], 1)
        out["Hbeta_naive"] = float(np.sum((f - np.polyval(p, LAM))[core] * LAM[core]) * np.log(10) * S.DLOG)
    if keep:
        out.update({"flux": f, "w": w, "stars": cont, "gas": r, "fit": st, "disp": disp, "left": left})
    return out


# --- All galaxies of the eight plates -----------------------------------------------------------------

_P: dict = {}


def _init(plate, mjd):
    _P["p"] = S.read_plate(plate, mjd)
    _templates()


def _one(a):
    i, z = a
    try:
        return measure(_P["p"], i, z)
    except np.linalg.LinAlgError:
        return {"plate": _P["p"]["plate"], "mjd": _P["p"]["mjd"], "fiber": int(_P["p"]["fiber"][i]), "z_used": z}


def measure_plates(blind: pd.DataFrame, force: bool = False, workers: int = 6) -> pd.DataFrame:
    """Gas lines of every fibre we read as a galaxy with confidence, 0.005 < z < 0.4."""
    path = C.DERIVED_DIR / "plate_lines.csv"
    if path.exists() and not force:
        return pd.read_csv(path, float_precision="round_trip")
    T.build(), _templates()
    b = blind[(blind["class"] == "GALAXY") & (blind.confidence > Z.CONFIDENT) & (blind.z > 0.005) & (blind.z < 0.4)]
    parts = []
    for plate, mjd in C.PLATES:
        k = b[(b.plate == plate) & (b.mjd == mjd)]
        with mp.get_context("fork").Pool(workers, initializer=_init, initargs=(plate, mjd)) as pool:
            parts += pool.map(_one, list(zip(k.fiber - 1, k.z)), chunksize=8)
        print(f"  plate {plate}: gas lines of {len(k)} galaxies", flush=True)
    d = pd.DataFrame(parts)
    d.to_csv(path.with_suffix(".tmp"), index=False)
    path.with_suffix(".tmp").replace(path)
    return d


def _one_rest(a):
    i, z = a
    f, w, disp, left = rest_frame(_P["p"], i, z)
    st = fit_stars(f, w)
    slow = slow_residual(f - st["model"], w, _templates()["hide"])
    return np.where(w > 0, f, np.nan).astype(np.float32), (st["model"] + slow).astype(np.float32)


def rest_spectra(force: bool = False, workers: int = 6) -> dict:
    """Every galaxy of plate_lines.csv at rest, on the MaStar grid: observed flux (NaN where missing) and its stars.

    Same rows as the table; what the gas adds is flux - stars. Cached (~120 MB).
    """
    path = C.CACHE_DIR / "plate_rest.npz"
    d = pd.read_csv(C.DERIVED_DIR / "plate_lines.csv", float_precision="round_trip")
    if not path.exists() or force:
        parts = []
        for plate, mjd in C.PLATES:
            k = d[(d.plate == plate) & (d.mjd == mjd)]
            with mp.get_context("fork").Pool(workers, initializer=_init, initargs=(plate, mjd)) as pool:
                parts += pool.map(_one_rest, list(zip(k.fiber - 1, k.z_used)), chunksize=8)
        np.savez(path, flux=np.array([p[0] for p in parts]), stars=np.array([p[1] for p in parts]))
    with np.load(path) as z:
        return {"table": d, "flux": z["flux"], "stars": z["stars"]}

