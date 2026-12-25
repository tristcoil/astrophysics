"""How many z > 8.5 galaxies the dropout selection finds, and how many it misses.

Injection-recovery on the catalogue's own noise, without touching an image:

1. A model galaxy is a power law f_nu ~ lambda^(beta + 2) in the rest-frame UV
   (beta drawn from N(-2.3, 0.3), the slopes JWST measures at z > 10), cut off
   by the intergalactic hydrogen (``igm.inoue14``), normalised to an absolute
   magnitude M_UV at rest-frame 1500 A, and pushed through the filter curves:
   ``band_ratio_grid`` tabulates <f_nu>_band / f_nu(1500 A) on a (z, beta) grid.
2. It is dropped into a random cell of the survey footprint (``survey``), whose
   faint-source errors give each band's noise; Gaussian noise is added; the
   cell's fraction of faint sources with a 10x-brighter neighbour gives the
   chance of being flagged FLAG_BN = 2.
3. The same ``selection.apply_cuts`` that selected the real catalogue decides
   whether it is found, and in which redshift window (the lowest one that
   selects it, as for the data).

Completeness C(z, M_UV) is the found fraction in each (z, M_UV) bin; the
effective volume of a window is V_eff(M_UV) = A * sum_z C(z, M_UV) dV/dz/dOmega dz.

Galaxy sizes: z > 9 galaxies are compact (r_e ~ 0.05-0.1") but resolved, so
the r = 0.1" aperture (CIRC1, corrected to total *as if for a point source*)
misses part of their light: for the selected candidates the Kron flux (k = 2.5)
is brighter by a median 0.34 mag (16-84%: 0.19-0.60 mag, 69 candidates with Kron
S/N >= 8). Each mock galaxy therefore gets an aperture
loss drawn from the measured m_KRON - m_CIRC1 of the real candidates
(``aperture_loss_sample``): its M_UV is the *total*, its selection photometry
the fainter CIRC1 value, exactly as for the real galaxies, whose M_UV the
luminosity function takes from their Kron fluxes.

What it leaves out: the P(z) step of the selection is assumed to keep every
real high-z galaxy; no Lyman-alpha emission, no damped absorption; blending
with neighbours enters only through the FLAG_BN probability (light that a close
neighbour adds to the blue filters is not simulated: it is why GS-z14-0, 0.4" from a
z = 3.48 galaxy, fails the cuts); the size
distribution comes from galaxies that were found, so faint *large* galaxies
(missed more often) are under-represented in it.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402
from cosmology import COSMO  # noqa: E402

BANDS = ("F090W", "F115W", "F150W", "F200W", "F277W", "F356W", "F410M", "F444W")
Z_GRID = np.round(np.arange(6.0, 23.0001, 0.01), 3)
BETA_GRID = np.round(np.arange(-3.0, -0.9999, 0.1), 2)
BETA_MEAN, BETA_SIGMA = -2.3, 0.3
Z_RANGE = (7.5, 23.0)
M_RANGE = (-23.0, -16.0)
N_MOCK = 2_000_000
DZ_BIN, DM_BIN = 0.1, 0.25
GRID_NPZ = C.DERIVED_DIR / "band_ratio_grid.npz"
COMPL_NPZ = C.DERIVED_DIR / "completeness_{field}.npz"
COMPL_JSON = C.DERIVED_DIR / "completeness.json"
#: The same simulation with no aperture loss (every galaxy treated as a point source),
#: kept to show what ignoring galaxy sizes would do (figs. 8 and 9).
COMPL_PS_NPZ = C.DERIVED_DIR / "completeness_pointsource_{field}.npz"
COMPL_PS_JSON = C.DERIVED_DIR / "completeness_pointsource.json"
LAMBDA_UV_A = 1500.0
#: Candidates whose Kron flux has at least this S/N define the aperture losses.
KRON_SNR_MIN = 8.0


def aperture_loss_sample() -> np.ndarray:
    """m_KRON - m_CIRC1 (mag, <= 0) of the selected F115W and F150W dropouts in the
    UV band of their window, for those with a Kron S/N of at least KRON_SNR_MIN."""
    import catalog as K
    import lf
    import selection as S
    sel = S.run()
    out = []
    for field, fr in sel["fields"].items():
        cat = K.catalog(field)
        ids = np.asarray(cat["ID"])
        for kind in ("F115W", "F150W"):
            band = lf.UV_BAND[kind]
            want = np.array([o["id"] for o in fr["objects"][kind]], dtype=ids.dtype)
            idx = np.searchsorted(ids, want)
            assert np.all(ids[idx] == want)
            c1 = np.asarray(cat.flux(band, "CIRC1"))[idx]
            kr = np.asarray(cat.col(f"{band}_KRON"), float)[idx]
            ke = np.asarray(cat.col(f"{band}_KRON_e"), float)[idx]
            with np.errstate(divide="ignore", invalid="ignore"):
                ok = (c1 > 0) & (kr > 0) & (ke > 0) & (kr / ke >= KRON_SNR_MIN)
            out.append(-2.5 * np.log10(kr[ok] / c1[ok]))
    return np.clip(np.concatenate(out), -1.5, 0.0)


def band_ratio_grid(force: bool = False) -> dict:
    """<f_nu>_band / f_nu(rest 1500 A) for every band, z and beta."""
    if GRID_NPZ.exists() and not force:
        with np.load(GRID_NPZ) as g:
            return {k: g[k] for k in g.files}
    import filters as F
    import igm
    lam = np.arange(0.55, 5.6, 0.0005)                 # micron
    out = np.zeros((len(BANDS), Z_GRID.size, BETA_GRID.size))
    for iz, z in enumerate(Z_GRID):
        T = igm.inoue14(lam * 1e4, float(z))
        x = lam / (LAMBDA_UV_A * 1e-4 * (1 + z))
        S = x[None, :] ** (BETA_GRID[:, None] + 2.0) * T[None, :]
        for ib, b in enumerate(BANDS):
            out[ib, iz, :] = F.band_flux(lam, S, b)
    g = {"ratio": out, "z": Z_GRID, "beta": BETA_GRID, "bands": np.array(BANDS)}
    np.savez(GRID_NPZ, **g)
    return g


def ratio(grid: dict, band: str, z, beta):
    """Bilinear interpolation of the band ratio grid."""
    ib = list(grid["bands"]).index(band)
    zz = np.clip(np.asarray(z, float), Z_GRID[0], Z_GRID[-1])
    bb = np.clip(np.asarray(beta, float), BETA_GRID[0], BETA_GRID[-1])
    fz = (zz - Z_GRID[0]) / 0.01
    fb = (bb - BETA_GRID[0]) / 0.1
    iz = np.clip(np.floor(fz).astype(int), 0, Z_GRID.size - 2)
    jb = np.clip(np.floor(fb).astype(int), 0, BETA_GRID.size - 2)
    tz, tb = fz - iz, fb - jb
    r = grid["ratio"][ib]
    return ((1 - tz) * (1 - tb) * r[iz, jb] + tz * (1 - tb) * r[iz + 1, jb]
            + (1 - tz) * tb * r[iz, jb + 1] + tz * tb * r[iz + 1, jb + 1])


def f1500_njy(muv, z):
    """Observed f_nu at rest-frame 1500 A (nJy) of a galaxy of absolute magnitude M_UV."""
    m = np.asarray(muv, float) + COSMO.distance_modulus(np.asarray(z, float)) \
        - 2.5 * np.log10(1 + np.asarray(z, float))
    return 10 ** (-0.4 * (m - 31.4))


def muv_from_flux(f_njy, band: str, z, beta=BETA_MEAN, grid=None):
    """Absolute UV magnitude from an observed band flux, K-corrected with the model."""
    grid = grid or band_ratio_grid()
    f15 = np.asarray(f_njy, float) / ratio(grid, band, z, beta)
    with np.errstate(divide="ignore", invalid="ignore"):
        m1500 = 31.4 - 2.5 * np.log10(f15)
    return m1500 - COSMO.distance_modulus(np.asarray(z, float)) + 2.5 * np.log10(1 + np.asarray(z, float))


def simulate(field: str, n: int = N_MOCK, seed: int = C.RANDOM_SEED, chunk: int = 250_000,
             point_source: bool = False):
    """Mock galaxies through the selection. Returns z, M, beta and the window index
    (-1 = not selected; 0, 1, 2 = F115W, F150W, F200W dropouts). With
    ``point_source`` no mock loses light outside the CIRC1 aperture."""
    import selection as S
    import survey as SV
    grid = band_ratio_grid()
    cells = SV.load_cells(field)
    need = set()
    for d in S.DROPOUTS.values():
        need |= set(d["blue"] + (d["drop"],) + d["all2"])
    fp = np.flatnonzero(SV.footprint(cells, sorted(need)))
    with np.errstate(divide="ignore", invalid="ignore"):
        p_bn2 = np.nan_to_num(cells["n_bn2"] / cells["n_faint"], nan=0.0)
    rng = np.random.default_rng(seed + (0 if field == "goods-s" else 1))
    loss = np.zeros(1) if point_source else aperture_loss_sample()
    zs, Ms, betas, win = [], [], [], []
    for start in range(0, n, chunk):
        m = min(chunk, n - start)
        cell = rng.choice(fp, m)
        z = rng.uniform(*Z_RANGE, m)
        M = rng.uniform(*M_RANGE, m)
        beta = np.clip(rng.normal(BETA_MEAN, BETA_SIGMA, m), BETA_GRID[0], BETA_GRID[-1])
        f15 = f1500_njy(M, z) * 10 ** (0.4 * rng.choice(loss, m))   # as seen in CIRC1
        flux, err, cov = {}, {}, {}
        for b in BANDS:
            e = cells[f"err_{b}"][cell]
            ok = np.isfinite(e) & (e > 0)
            noise = rng.normal(size=m) * np.where(ok, e, 0.0)
            flux[b] = f15 * ratio(grid, b, z, beta) + noise
            err[b] = np.where(ok, e, np.inf)
            cov[b] = ok
        bn = np.where(rng.uniform(size=m) < p_bn2[cell], 2, 0)
        w = np.full(m, -1)
        for k, kind in enumerate(S.ORDER):
            sel = S.apply_cuts(flux, err, cov, bn, kind)["criteria"]["colour_selected"]
            w = np.where((w < 0) & sel, k, w)
        zs.append(z); Ms.append(M); betas.append(beta); win.append(w)
    return (np.concatenate(zs), np.concatenate(Ms), np.concatenate(betas),
            np.concatenate(win), float(fp.size * (cells["cell_arcsec"] / 60) ** 2))


def completeness_grid(z, M, win, k):
    ze = np.arange(Z_RANGE[0], Z_RANGE[1] + 1e-9, DZ_BIN)
    me = np.arange(M_RANGE[0], M_RANGE[1] + 1e-9, DM_BIN)
    n_all, _, _ = np.histogram2d(z, M, [ze, me])
    n_sel, _, _ = np.histogram2d(z[win == k], M[win == k], [ze, me])
    with np.errstate(divide="ignore", invalid="ignore"):
        c = np.where(n_all > 0, n_sel / n_all, 0.0)
    return ze, me, c, n_all


def veff(ze, c, area_arcmin2):
    """Effective volume (comoving Mpc^3) per M_UV bin from a completeness grid."""
    zc = 0.5 * (ze[1:] + ze[:-1])
    sr = area_arcmin2 * (np.pi / 180 / 60) ** 2
    dv = COSMO.dVdz_per_sr(zc) * DZ_BIN * sr                 # Mpc^3 per z bin
    return (c * dv[:, None]).sum(axis=0)


def run(force: bool = False, n: int = N_MOCK, point_source: bool = False) -> dict:
    import selection as S
    out_json, out_npz = (COMPL_PS_JSON, COMPL_PS_NPZ) if point_source else (COMPL_JSON, COMPL_NPZ)
    if out_json.exists() and not force:
        return json.loads(out_json.read_text())
    loss = np.zeros(1) if point_source else aperture_loss_sample()
    out = {"n_mock_per_field": n, "point_source": point_source, "beta": [BETA_MEAN, BETA_SIGMA], "z_range": Z_RANGE,
           "m_range": M_RANGE,
           "aperture_loss_mag": {"n": int(loss.size), "median": float(np.median(loss)),
                                 "p16": float(np.percentile(loss, 16)),
                                 "p84": float(np.percentile(loss, 84)),
                                 "kron_snr_min": KRON_SNR_MIN},
           "fields": {}}
    for field in C.FIELDS:
        z, M, beta, win, area = simulate(field, n, point_source=point_source)
        rec = {"area_arcmin2": area, "windows": {}}
        arrays = {}
        for k, kind in enumerate(S.ORDER):
            ze, me, c, n_all = completeness_grid(z, M, win, k)
            v = veff(ze, c, area)
            mc = 0.5 * (me[1:] + me[:-1])
            zc = 0.5 * (ze[1:] + ze[:-1])
            dv = COSMO.dVdz_per_sr(zc)
            with np.errstate(divide="ignore", invalid="ignore"):
                zmean = (c * dv[:, None] * zc[:, None]).sum(0) / (c * dv[:, None]).sum(0)
            bright = mc < -20.5
            rec["windows"][kind] = {
                "z_mean_bright": float(np.nanmean(zmean[bright])),
                "z_16_84_bright": _z_quantiles(zc, (c[:, bright] * dv[:, None]).sum(1)),
                "veff_mpc3_bright": float(np.mean(v[bright])),
                "m_50pc": _m50(mc, c, zc, dv),
            }
            arrays[f"{kind}_c"] = c
            arrays[f"{kind}_veff"] = v
        arrays["z_edges"], arrays["m_edges"] = ze, me
        np.savez_compressed(str(out_npz).format(field=field), **arrays)
        out["fields"][field] = rec
    out_json.write_text(json.dumps(out, indent=1, default=float))
    return out


def _z_quantiles(zc, w):
    if w.sum() <= 0:
        return [float("nan")] * 2
    cdf = np.cumsum(w) / w.sum()
    return [float(np.interp(0.16, cdf, zc)), float(np.interp(0.84, cdf, zc))]


def _m50(mc, c, zc, dv):
    """M_UV where the volume-weighted completeness falls to half its bright value."""
    w = (c * dv[:, None]).sum(0)
    if w.max() <= 0:
        return float("nan")
    frac = w / w[mc < -21].mean() if (mc < -21).any() else w / w.max()
    faint = np.flatnonzero(frac < 0.5)
    faint = faint[mc[faint] > -20]
    return float(mc[faint[0]]) if faint.size else float("nan")


def load(field: str, point_source: bool = False) -> dict:
    with np.load(str(COMPL_PS_NPZ if point_source else COMPL_NPZ).format(field=field)) as g:
        return {k: g[k] for k in g.files}


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--n", type=int, default=N_MOCK)
    ap.add_argument("--point-source", action="store_true",
                    help="no aperture losses (the comparison run of figs. 8 and 9)")
    a = ap.parse_args()
    print(json.dumps(run(a.force, a.n, a.point_source), indent=1))
