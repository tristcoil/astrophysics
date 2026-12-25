"""Quasar redshifts line by line -- and why the lines do not agree with each other.

Input: 4,446 BOSS/eBOSS quasars spread evenly in log(1 + z) from 0.06 to 4.6 (samples/
quasars.csv, drawn by project I3). For each we find the peaks of Ly-alpha, C IV, C III],
Mg II, H-beta and [O III] one at a time, turn each into a redshift, and compare the lines
with one another. The blind reader of redshift.py is run on them too.
"""

from __future__ import annotations

import multiprocessing as mp
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import config as C  # noqa: E402
import cosmology as K  # noqa: E402
import library as L  # noqa: E402
import spectra as S  # noqa: E402

GRID = np.round(np.arange(35_510, 40_171) * 1e-4, 4)          #: 3556-10,402 A, observed, vacuum
LAM = 10.0**GRID
STACK = C.CACHE_DIR / "quasar_stack.npz"
BAD_BITS = (1 << 18) | (1 << 22) | (1 << 23) | (1 << 24)      #: FULLREJECT NOSKY BRIGHTSKY NODATA

#: name: (laboratory vacuum wavelength, search half-width in km/s, two continuum windows in A).
LINES = {
    "Lya": (1215.67, 5000, ((1170, 1185), (1280, 1295))),
    "C IV": (1549.06, 9000, ((1445, 1470), (1685, 1705))),
    "C III]": (1908.73, 6000, ((1800, 1820), (1975, 2000))),
    "Mg II": (2798.75, 7000, ((2690, 2715), (2885, 2910))),
    "Hbeta": (4862.68, 3500, ((4740, 4770), (5070, 5100))),
    "[O III]": (5008.24, 1800, ((4975, 4988), (5030, 5055))),
}


def _read(row):
    from astropy.io import fits
    from fetch_data import quasar_path
    with fits.open(quasar_path(*row), memmap=False) as h:
        d, a = h[1].data, h[2].data
        k = np.round(d["LOGLAM"].astype(float) * 1e4).astype(int) - 35_510
        flux, ivar = np.zeros(len(GRID), np.float32), np.zeros(len(GRID), np.float32)
        ok = (k >= 0) & (k < len(GRID)) & np.isfinite(d["FLUX"])
        good = ok & (d["IVAR"] > 0) & ((d["AND_MASK"].astype(np.int64) & BAD_BITS) == 0)
        flux[k[ok]] = d["FLUX"][ok]
        ivar[k[good]] = d["IVAR"][good]
        meta = (float(a["Z"][0]), int(a["ZWARNING"][0]), str(a["CLASS"][0]).strip(), float(a["SN_MEDIAN_ALL"][0]))
    return flux, ivar, meta


def load(force: bool = False):
    """(table, flux, ivar) of all quasars on one observed-frame grid."""
    d = pd.read_csv(C.QUASAR_LIST, float_precision="round_trip")
    if not STACK.exists() or force:
        with mp.get_context("fork").Pool(4) as pool:
            r = pool.map(_read, d[["plate", "mjd", "fiber"]].to_numpy(int).tolist(), chunksize=50)
        np.savez(STACK, flux=np.array([x[0] for x in r]), ivar=np.array([x[1] for x in r]),
                 z=np.array([x[2][0] for x in r]), zw=np.array([x[2][1] for x in r]),
                 cls=np.array([x[2][2] for x in r]), sn=np.array([x[2][3] for x in r]))
    with np.load(STACK) as z:
        flux, ivar = z["flux"], z["ivar"]
        d["z_pipe"], d["zwarning"], d["class_pipe"], d["sn"] = z["z"], z["zw"], z["cls"], z["sn"]
    return d, flux, ivar


def peak(flux, ivar, z0: float, name: str, rng=None, n_mc: int = 0):
    """Observed wavelength of a line's peak: centroid of the part above half its height.

    Returns (wavelength, height over noise, continuum level) or None. ``z0`` only says
    where to look (+- thousands of km/s).
    """
    wave, half, ((b0, b1), (r0, r1)) = LINES[name]
    rest = LAM / (1 + z0)
    cb, cr = (rest > b0) & (rest < b1) & (ivar > 0), (rest > r0) & (rest < r1) & (ivar > 0)
    v = S.C_KMS * np.log(rest / wave)
    near = np.abs(v) < half
    if cb.sum() < 8 or cr.sum() < 8 or near.sum() < 10 or (ivar[near] > 0).mean() < 0.85 or LAM[near].max() > 10_200:
        return None
    lam0 = wave * (1 + z0)
    if 5560 < lam0 < 5600:                                      # the 5577 A sky line
        return None
    x1, x2 = LAM[cb].mean(), LAM[cr].mean()
    y1, y2 = np.median(flux[cb]), np.median(flux[cr])
    cont = y1 + (y2 - y1) * (LAM - x1) / (x2 - x1)
    pad = np.flatnonzero(np.abs(v) < half + 1500)
    a, b = pad[0], pad[-1] + 1
    sig = 1.2 if name == "[O III]" else 4.0                     # smoothing, pixels
    y = np.where(ivar[a:b] > 0, flux[a:b] - cont[a:b], 0.0)
    noise = np.median(1 / np.sqrt(ivar[a:b][ivar[a:b] > 0])) / np.sqrt(2 * np.sqrt(np.pi) * sig)

    def centre(y):
        s = S.gaussian_smooth(y, sig)
        inside = np.abs(v[a:b]) < half
        q = int(np.argmax(np.where(inside, s, -np.inf)))
        h = s[q]
        i = j = q
        while i > 0 and s[i - 1] > 0.5 * h:
            i -= 1
        while j < len(s) - 1 and s[j + 1] > 0.5 * h:
            j += 1
        w = s[i:j + 1] - 0.5 * h
        return np.sum(w * GRID[a:b][i:j + 1]) / np.sum(w), h, j - i + 1

    c, h, width = centre(y)
    if h <= 0 or width < 3:
        return None
    err = np.nan
    if n_mc:
        sd = np.where(ivar[a:b] > 0, 1 / np.sqrt(np.where(ivar[a:b] > 0, ivar[a:b], 1.0)), 0.0)
        err = np.std([centre(y + rng.normal(size=len(y)) * sd)[0] for _ in range(n_mc)]) * np.log(10) * S.C_KMS
    return 10.0**c, h / noise, float(np.median(cont[near])), err, width * S.PIX_KMS


def _peaks_of(k):
    f, iv, z0 = _Q["flux"][k].astype(float), _Q["ivar"][k].astype(float), _Q["z"][k]
    rng = np.random.default_rng([31, k])
    out = {"row": k}
    for n, (wave, *_rest) in LINES.items():
        r = peak(f, iv, z0, n, rng, n_mc=16)
        if r is None:
            continue
        out[f"{n}_z"], out[f"{n}_sn"], out[f"{n}_err"], out[f"{n}_fwhm"] = r[0] / wave - 1, r[1], r[3], r[4]
    m = (LAM / (1 + z0) > 1690) & (LAM / (1 + z0) < 1710) & (iv > 0)
    if m.sum() > 10:
        dust = 10.0 ** (0.4 * 3.1 * _Q["ebv"][k] * 0.86 * L.dust_curve(1700 * (1 + z0)))
        d_l = K.comoving_distance(min(z0, 1.0)) if z0 <= 1 else _dc(z0)
        flam = np.median(f[m]) * 1e-17 * dust * (1 + z0)        # per rest-frame Angstrom
        out["logL1700"] = np.log10(max(4 * np.pi * (d_l * (1 + z0) * 3.0857e24) ** 2 * flam * 1700 / 1, 1e30))
    return out


def _dc(z):
    x = np.linspace(0, z, 4001)
    return float(np.trapezoid(K.C_KMS / K.H0 / np.sqrt(K.OMEGA_M * (1 + x) ** 3 + 1 - K.OMEGA_M), x))


_Q: dict = {}


def measure(force: bool = False, workers: int = 6) -> pd.DataFrame:
    """Peaks of every line of every quasar. Starting redshift: the sample's catalogue value."""
    path = C.DERIVED_DIR / "quasar_lines.csv"
    if path.exists() and not force:
        return pd.read_csv(path, float_precision="round_trip")
    d, flux, ivar = load()
    _Q.update(flux=flux, ivar=ivar, z=d.z_sys.to_numpy(), ebv=d.ebv.to_numpy())
    with mp.get_context("fork").Pool(workers) as pool:
        r = pd.DataFrame(pool.map(_peaks_of, range(len(d)), chunksize=40))
    out = pd.concat([d, r.drop(columns="row")], axis=1)
    out.to_csv(path.with_suffix(".tmp"), index=False)
    path.with_suffix(".tmp").replace(path)
    return out


# --- C III] and its neighbours ----------------------------------------------------------------------

def _ciii_one(k):
    """Fit Al III, Si III] and C III] together, at one velocity and one width. Velocity against Mg II."""
    from scipy.optimize import least_squares
    f, iv, z = _Q["flux"][k], _Q["ivar"][k], _Q["z_mg"][k]
    rest = LAM / (1 + z)
    m = (rest > 1800) & (rest < 2000) & (iv > 0)
    if m.sum() < 150:
        return None
    x, y, w = rest[m], f[m].astype(float), np.sqrt(iv[m].astype(float))
    y0 = np.median(y)

    def model(p):
        v, ls, a1, a2, a3, a4, c0, c1 = p
        s = np.exp(ls)
        g = lambda w0, a, ss: a * np.exp(-0.5 * ((S.C_KMS * np.log(x / w0) - v) / ss) ** 2)      # noqa: E731
        return c0 + c1 * (x - 1900) / 100 + g(1908.73, a1, s) + g(1892.03, a2, s) + g(1857.40, a3, 1.2 * s) + g(1908.73, a4, 4 * s)

    lo = [-4000, np.log(400), 0, 0, 0, 0, -np.inf, -np.inf]
    hi = [4000, np.log(4000)] + [np.inf] * 6
    r = min((least_squares(lambda p: (model(p) - y) * w, [v0, np.log(1300), 0.3 * y0, 0.1 * y0, 0.05 * y0, 0.05 * y0, y0, 0], bounds=(lo, hi))
             for v0 in (0, -700)), key=lambda q: q.cost)
    return r.x[0], r.x[3] / max(r.x[2] + r.x[5], 1e-9)


def unblended_ciii(force: bool = False, workers: int = 6) -> pd.DataFrame:
    """The shift of C III] against Mg II once Si III] and Al III, on its blue side, are fitted too."""
    path = C.DERIVED_DIR / "quasar_ciii.csv"
    if path.exists() and not force:
        return pd.read_csv(path, float_precision="round_trip")
    q = measure()
    _, flux, ivar = load()
    k = np.flatnonzero(((q["C III]_sn"] > 15) & (q["Mg II_sn"] > 15) & (q["C III]_err"] < 400) & (q["Mg II_err"] < 300)).to_numpy())
    _Q.update(flux=flux, ivar=ivar, z_mg=q["Mg II_z"].to_numpy())
    with mp.get_context("fork").Pool(workers) as pool:
        r = pool.map(_ciii_one, k.tolist(), chunksize=8)
    out = pd.DataFrame([(int(i), *v) for i, v in zip(k, r) if v], columns=["row", "v_ciii_mgii", "siiii_over_ciii"])
    out.to_csv(path.with_suffix(".tmp"), index=False)
    path.with_suffix(".tmp").replace(path)
    return out


# --- The blind reader on quasars ------------------------------------------------------------------

def _blind_init():
    import redshift as Z
    import templates as T
    _Q.update(gal=Z.Fitter(T.galaxy(), GRID), qso=Z.Fitter(T.quasar(), GRID), stars=_wide_stars())


def _wide_stars():
    """BOSS spectra reach beyond MaStar's blue end by 65 A: extend the star templates flatly."""
    import redshift as Z
    import templates as T
    t = T.stars()
    n0 = int(np.ceil((t.loglam0 - GRID[0]) / S.DLOG)) + 40
    n1 = int(np.ceil((GRID[-1] - t.loglam0) / S.DLOG)) + 40 - t.T.shape[1]
    p = np.pad(t.T, ((0, 0), (max(n0, 0), max(n1, 0))), mode="edge")
    return Z.Templates("STAR", t.loglam0 - max(n0, 0) * S.DLOG, p, np.ones(p.shape[1]), t.labels, t.z_min, t.z_max)


def _blind_one(k):
    import redshift as Z
    iv = np.where((LAM > 3626) & (LAM < 10_200), _Q["ivar"][k], 0.0)
    r = Z.classify(_Q["flux"][k], iv, GRID, _Q["gal"], _Q["qso"], _Q["stars"])
    r.pop("index", None)
    return r


def read_blind(force: bool = False, workers: int = 6) -> pd.DataFrame:
    path = C.DERIVED_DIR / "quasar_blind.csv"
    if path.exists() and not force:
        return pd.read_csv(path, float_precision="round_trip")
    import templates as T
    T.build()
    d, flux, ivar = load()
    _Q.update(flux=flux, ivar=ivar)
    with mp.get_context("fork").Pool(workers, initializer=_blind_init) as pool:
        r = pd.DataFrame(pool.map(_blind_one, range(len(d)), chunksize=16))
    out = pd.concat([d[["plate", "mjd", "fiber", "z_sys", "z_pipe", "zwarning", "class_pipe", "sn"]], r], axis=1)
    out.to_csv(path.with_suffix(".tmp"), index=False)
    path.with_suffix(".tmp").replace(path)
    return out


if __name__ == "__main__":
    q = measure(force="--force" in sys.argv)
    print(len(q), {n: int(np.isfinite(q[f"{n}_z"]).sum()) for n in LINES})
    b = read_blind(force="--force" in sys.argv)
    dv = S.C_KMS * np.log((1 + b.z) / (1 + b.z_pipe))
    ok = (b.zwarning == 0)
    print("blind vs pipeline: conf", (b.confidence > 20).mean(), "right", (np.abs(dv) < 3000)[ok].mean(),
          "right|conf", (np.abs(dv) < 3000)[ok & (b.confidence > 20)].mean(), "median dv", np.median(dv[np.abs(dv) < 3000]))
    print(pd.crosstab(b["class"], b.class_pipe))
