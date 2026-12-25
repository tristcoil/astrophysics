"""What lights the gas? The BPT diagram for 600,000 galaxies.

Line fluxes are the MPA-JHU group's (corrected for stellar absorption); photometry and the
sample selection are SDSS's. Dividing lines, all in x = log10([N II] 6584 / H-alpha) and
y = log10([O III] 5007 / H-beta):

* Kauffmann et al. (2003): the upper edge of the observed star-forming sequence;
* Kewley et al. (2001): the most extreme ratios that young stars can produce in a model.

Between the two lines a galaxy is "composite". Above both, Seyferts and LINERs separate in
[S II] / H-alpha (Kewley et al. 2006). Whether a LINER-like spectrum needs a black hole is
another matter: Cid Fernandes et al. (2011) use the equivalent width of H-alpha to tell
weakly accreting black holes from old, hot stars (EW < 3 A).
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import config as C  # noqa: E402
import cosmology as K  # noqa: E402

FOUR = ("h_alpha", "h_beta", "oiii_5007", "nii_6584")
#: Factors by which MPA-JHU's formal flux errors must grow, from their own repeat spectra.
ERROR_SCALE = {"h_alpha": 2.473, "h_beta": 1.882, "oiii_5007": 1.566, "nii_6584": 2.039,
               "sii_6717": 1.621, "sii_6731": 1.621, "oi_6300": 1.378}


# --- Dividing lines ------------------------------------------------------------------------------

def kauffmann03(x):
    x = np.asarray(x, float)
    return np.where(x < 0.05, 0.61 / np.minimum(x - 0.05, -1e-9) + 1.3, -np.inf)


def kewley01(x):
    x = np.asarray(x, float)
    return np.where(x < 0.47, 0.61 / np.minimum(x - 0.47, -1e-9) + 1.19, -np.inf)


def kewley01_sii(x):
    x = np.asarray(x, float)
    return np.where(x < 0.32, 0.72 / np.minimum(x - 0.32, -1e-9) + 1.30, -np.inf)


def kewley01_oi(x):
    x = np.asarray(x, float)
    return np.where(x < -0.59, 0.73 / np.minimum(x + 0.59, -1e-9) + 1.33, -np.inf)


def seyfert_sii(x):
    """Kewley et al. (2006): Seyferts above, LINERs below."""
    return 1.89 * np.asarray(x, float) + 0.76


def seyfert_oi(x):
    return 1.18 * np.asarray(x, float) + 1.30


def load(force: bool = False) -> pd.DataFrame:
    """Main Galaxy Sample x MPA-JHU, one row per galaxy."""
    path = C.CACHE_DIR / "galaxies.pkl"
    if path.exists() and not force:
        return pd.read_pickle(path)
    import fetch_data as F
    join = lambda parts: pd.concat([x for x in parts if len(x)], ignore_index=True)              # noqa: E731
    phot = join(F.read_sky(f"mgs-ra{lo:03d}") for lo in C.RA_EDGES[:-1])
    phot = phot.drop_duplicates("specObjID")
    out = phot
    for table, cols in F.GALSPEC_COLUMNS.items():
        t = join(F.read_sky(f"{table}-{lo:04d}") for lo in C.GALSPEC_PLATE_EDGES[:-1])
        t = t.drop_duplicates("specObjID")
        if table == "galSpecInfo":
            t = t.rename(columns={"z": "z_mpa"})
        out = out.merge(t, on="specObjID", how="inner", validate="one_to_one")
    out["r_mag"] = out.petroMag_r - out.extinction_r
    out.to_pickle(path)
    return out


def ratios(d: pd.DataFrame) -> pd.DataFrame:
    """The BPT axes; NaN where a flux is not positive."""
    with np.errstate(divide="ignore", invalid="ignore"):
        lg = lambda a, b: np.where((a > 0) & (b > 0), np.log10(a / np.where(b > 0, b, np.nan)), np.nan)  # noqa: E731
        sii = d.sii_6717_flux + d.sii_6731_flux
        return pd.DataFrame({"nii": lg(d.nii_6584_flux, d.h_alpha_flux), "oiii": lg(d.oiii_5007_flux, d.h_beta_flux),
                             "sii": lg(sii, d.h_alpha_flux), "oi": lg(d.oi_6300_flux, d.h_alpha_flux)}, index=d.index)


def signal(d: pd.DataFrame, line: str, scaled: bool) -> pd.Series:
    return d[f"{line}_flux"] / (d[f"{line}_flux_err"] * (ERROR_SCALE[line] if scaled else 1.0))


def detected(d: pd.DataFrame, lines=FOUR, *, snr: float = 3.0, scaled: bool = False) -> np.ndarray:
    ok = np.ones(len(d), bool)
    for ln in lines:
        ok &= (signal(d, ln, scaled) > snr).to_numpy() & (d[f"{ln}_flux_err"] > 0).to_numpy()
    return ok


def classify(d: pd.DataFrame, det: np.ndarray) -> np.ndarray:
    """'star-forming', 'composite', 'Seyfert', 'LINER' or '' (a line is missing).

    Star-forming below Kauffmann's curve, composite between it and Kewley's; above both,
    Seyfert or LINER by [S II] / H-alpha (by [O III]/H-beta = 3 where [S II] has no flux).
    """
    r = ratios(d)
    x, y, s = r.nii.to_numpy(), r.oiii.to_numpy(), r.sii.to_numpy()
    out = np.full(len(d), "", dtype=object)
    sf, below = y < kauffmann03(x), y < kewley01(x)
    out[det & sf] = "star-forming"
    out[det & ~sf & below] = "composite"
    agn = det & ~sf & ~below
    sey = np.where(np.isfinite(s), y > seyfert_sii(s), y > np.log10(3.0))
    out[agn & sey], out[agn & ~sey] = "Seyfert", "LINER"
    return out


def plate_classes(d: pd.DataFrame) -> np.ndarray:
    """BPT class of the plate galaxies from OUR line fluxes; 'no gas' for old galaxies without lines."""
    x = np.log10(d["[N II] 6584"] / d.Halpha)
    y = np.log10(d["[O III] 5007"] / d.Hbeta)
    s2 = np.log10((d["[S II] 6717"] + d["[S II] 6731"]) / d.Halpha)
    four = np.ones(len(d), bool)
    for n in ("Halpha", "Hbeta", "[O III] 5007", "[N II] 6584"):
        four &= (d[n] / d[f"{n}_err"] > 3).to_numpy()
    out = np.full(len(d), "", dtype=object)
    sf, low = (y < kauffmann03(x)).to_numpy(), (y < kewley01(x)).to_numpy()
    sey = np.where(np.isfinite(s2), y > seyfert_sii(s2), y > np.log10(3))
    out[four & sf] = "star-forming"
    out[four & ~sf & low] = "composite"
    out[four & ~sf & ~low & sey], out[four & ~sf & ~low & ~sey] = "Seyfert", "LINER"
    quiet = ((d.Halpha / d.Halpha_err < 2) & (d["[O III] 5007"] / d["[O III] 5007_err"] < 2) & (d.D4000n_stars > 1.6)).to_numpy()
    out[quiet] = "no gas"
    return out


def mgs(d: pd.DataFrame, *, z=(0.02, 0.3), r=(14.5, 17.77)) -> pd.DataFrame:
    """A flux-limited sample cut like that of Kauffmann et al. (2003)."""
    m = (d.z > z[0]) & (d.z < z[1]) & (d.r_mag > r[0]) & (d.r_mag < r[1]) & (d.reliable == 1)
    return d[m].copy()


def add_vmax(d: pd.DataFrame, *, z=(0.02, 0.3), r=(14.5, 17.77)) -> pd.DataFrame:
    gr = (d.dered_g - d.dered_r).to_numpy(float)
    z_ = d.z.to_numpy(float)
    M = d.r_mag.to_numpy(float) - K.distance_modulus(z_) - K.k_correction("r", z_, gr)
    d = d.copy()
    d["M_r"] = M
    d["vmax"] = K.vmax(M, gr, z, *r)
    kg = K.k_correction("g", z_, gr)
    kr = K.k_correction("r", z_, gr)
    d["gr_rest"] = gr - kg + kr
    return d


def kewley06(d: pd.DataFrame, det: np.ndarray) -> np.ndarray:
    """The full three-diagram scheme of Kewley et al. (2006, section 3.1)."""
    r = ratios(d)
    x, y, s, o = (r[c].to_numpy() for c in ("nii", "oiii", "sii", "oi"))
    out = np.full(len(d), "", dtype=object)
    out[det] = "ambiguous"
    with np.errstate(invalid="ignore"):
        over_s, over_o = y > kewley01_sii(s), y > kewley01_oi(o)
        below_s, below_o = y < kewley01_sii(s), (y < kewley01_oi(o)) | ~np.isfinite(o)
        low = y < kauffmann03(x)
        mid = ~low & (y < kewley01(x))
        high = y > kewley01(x)
        out[det & low & below_s & below_o] = "star-forming"
        out[det & mid & below_s & below_o] = "composite"
        both = det & high & over_s & over_o
        out[both & (y > seyfert_sii(s)) & (y > seyfert_oi(o))] = "Seyfert"
        out[both & (y <= seyfert_sii(s)) & (y <= seyfert_oi(o))] = "LINER"
    return out


def agn_by_mass(d: pd.DataFrame, det: np.ndarray, cls: np.ndarray, edges, *, n_boot: int = 200,
                seed: int = 3) -> pd.DataFrame:
    """Volume-weighted fractions in bins of stellar mass (each galaxy counts 1 / Vmax).

    ``lines``: four lines detected, of all galaxies; ``agn``: above Kauffmann's curve, of all;
    ``agn_of_lines``: of the galaxies with lines; ``strong``: AGN with EW(H-alpha) > 3 A.
    """
    m = d.lgm_tot_p50.to_numpy(float)
    ok = (d.vmax.to_numpy() > 0) & (m > 7) & (m < 13)
    w = np.where(ok, 1.0 / np.where(ok, d.vmax, 1.0), 0.0)
    agn = np.isin(cls, ("composite", "Seyfert", "LINER"))
    pure = np.isin(cls, ("Seyfert", "LINER"))
    seyfert = np.asarray(cls == "Seyfert", bool)
    ew = -d.h_alpha_eqw.to_numpy(float)                    # MPA-JHU: emission is negative
    rng = np.random.default_rng(seed)
    rows = []
    for a, b in zip(edges[:-1], edges[1:]):
        k = np.flatnonzero(ok & (m >= a) & (m < b))
        if len(k) < 50:
            continue

        def fr(q):
            t = w[q].sum()
            li = (w[q] * det[q]).sum()
            return (li / t, (w[q] * agn[q]).sum() / t, (w[q] * agn[q]).sum() / max(li, 1e-300),
                    (w[q] * (agn[q] & (ew[q] > 3))).sum() / t, (w[q] * pure[q]).sum() / t,
                    (w[q] * seyfert[q]).sum() / t)

        v = fr(k)
        bs = np.array([fr(rng.choice(k, len(k))) for _ in range(n_boot)])
        e = bs.std(axis=0)
        names = ("lines", "agn", "agn_of_lines", "agn_strong", "above_kewley", "seyfert")
        rows.append({"mass": 0.5 * (a + b), "n": len(k), **dict(zip(names, v)),
                     **{f"{n}_err": x for n, x in zip(names, e)}})
    return pd.DataFrame(rows)
