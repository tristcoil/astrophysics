"""The oMEGACat catalogues, reduced to the columns this project uses.

``load()`` returns a dict of NumPy arrays, one entry per catalogue row
(1,482,835 rows; the row number is the oMEGACat ID). The first call reads the
FITS files and writes one ``.npy`` file per column to ``data/derived/catalog``;
later calls memory-map those files, so loading takes well under a second.

Things worth knowing about the catalogue (all checked in ``test_physics.py``):

* 7,739 rows of ``astrometry.fits`` are empty placeholders: ID 999999 and NaN
  in every float column. The photometry files carry the true row number in
  their ID column, so the row number, not the astrometry ID, identifies a star.
* Proper motions are relative to the cluster's bulk motion ("cluster frame").
  ``pmra``/``pmdec`` are the plain linear fits; the ``_corrected`` columns have
  the local a-posteriori corrections that Haeberle et al. (2024) did *not* use
  for the fast stars.
* The catalogue errors are the formal errors of the linear fits. The errors in
  Extended Data Table 1 of Haeberle et al. (2024) are those errors times the
  square root of the reduced chi^2 of each component.
* Extended Data Table 1 quotes the KS2 "method 3" magnitudes (``m3``), which
  suit faint stars in crowded fields; ``corrected_mag`` is built on method 1.
* The pixel frame is centred on the AvdM10 centre (x = y = 15000) with 40 mas
  pixels, x increasing to the west and y to the north.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

import config as cfg

CACHE = cfg.DERIVED_DIR / "catalog"

# (source file, column in file, name here, dtype)
_COLUMNS = [
    ("astrometry", "RA", "ra", "f8"), ("astrometry", "DEC", "dec", "f8"),
    ("astrometry", "x", "x", "f8"), ("astrometry", "y", "y", "f8"),
    ("astrometry", "pmra", "pmra", "f8"), ("astrometry", "pmdec", "pmdec", "f8"),
    ("astrometry", "pmra_err", "pmra_err", "f8"), ("astrometry", "pmdec_err", "pmdec_err", "f8"),
    ("astrometry", "chi2x", "chi2x", "f8"), ("astrometry", "chi2y", "chi2y", "f8"),
    ("astrometry", "nfound", "nfound", "i4"), ("astrometry", "nused", "nused", "i4"),
    ("astrometry", "baseline", "baseline", "f8"),
    ("astrometry", "pmra_corrected", "pmra_c", "f8"), ("astrometry", "pmdec_corrected", "pmdec_c", "f8"),
    ("astrometry", "pmra_corrected_err", "pmra_c_err", "f8"),
    ("astrometry", "pmdec_corrected_err", "pmdec_c_err", "f8"),
    ("astrometry", "hst_pm_hq_flag", "hq_flag", "i1"),
    ("F606W", "m1_weighted_mean", "m606", "f4"), ("F606W", "m3_weighted_mean", "m606_m3", "f4"),
    ("F606W", "m1_weighted_mean_error", "m606_err", "f4"),
    ("F606W", "qfit_weighted_mean", "q606", "f4"), ("F606W", "rx_weighted_mean", "rx606", "f4"),
    ("F606W", "o_weighted_mean", "o606", "f4"), ("F606W", "n_measurements", "n606", "i4"),
    ("F814W", "m1_weighted_mean", "m814", "f4"), ("F814W", "m3_weighted_mean", "m814_m3", "f4"),
    ("F814W", "qfit_weighted_mean", "q814", "f4"), ("F814W", "o_weighted_mean", "o814", "f4"),
    ("VI", "vlos", "vlos", "f8"), ("VI", "vlos_err", "vlos_err", "f8"),
    ("VI", "f625w", "f625w", "f4"), ("VI", "f814w", "f814w_vi", "f4"),
    ("VI", "selection_hq_astrometry", "vi_hq_pm", "i1"),
    ("VI", "selection_hq_astrometry_and_membership", "vi_hq_pm_member", "i1"),
    ("VI", "selection_hq_los", "vi_hq_los", "i1"),
    ("VI", "selection_hq_pm_and_los", "vi_hq_3d", "i1"),
]

_FILES = {
    "astrometry": cfg.RAW_DIR / "omegacat2" / "astrometry.fits",
    "F606W": cfg.RAW_DIR / "omegacat2" / "F606W_photometry.fits",
    "F814W": cfg.RAW_DIR / "omegacat2" / "F814W_photometry.fits",
    "VI": cfg.RAW_DIR / "omegacat6" / "catalog_and_selections.fits",
}

N_ROWS = 1_482_835


def _build() -> None:
    from astropy.io import fits

    CACHE.mkdir(parents=True, exist_ok=True)
    stamp = {}
    for src, path in _FILES.items():
        with fits.open(path, memmap=True) as h:
            data = h[1].data
            assert len(data) == N_ROWS, (path, len(data))
            ids = np.asarray(data["ID"])
            if src in ("F606W", "F814W"):
                # the photometry carries the row number as ID
                assert np.array_equal(ids, np.arange(N_ROWS)), f"{path.name}: ID != row"
            else:
                # astrometry and oMEGACat VI: ID = row, except the 999999 placeholders
                # (and the genuine star in row 999999)
                bad = ids != np.arange(N_ROWS)
                assert np.all(ids[bad] == 999999), f"{path.name}: unexpected IDs"
            for s, col, name, dt in _COLUMNS:
                if s != src:
                    continue
                a = np.asarray(data[col])
                if dt.startswith("i"):
                    a = np.where(np.isfinite(a.astype(float)), a, -1) if a.dtype.kind == "f" else a
                np.save(CACHE / f"{name}.npy", a.astype(dt))
        stamp[src] = dict(file=str(path.relative_to(cfg.PROJECT_DIR)), bytes=path.stat().st_size)
    # the astrometric placeholders: every float column NaN, integer columns 999999
    ra = np.load(CACHE / "ra.npy")
    stamp["n_placeholder_rows"] = int(np.sum(~np.isfinite(ra)))
    (CACHE / "stamp.json").write_text(json.dumps(stamp, indent=1))


def load() -> dict[str, np.ndarray]:
    """All columns as (memory-mapped) arrays, plus derived offsets and radii."""
    if not (CACHE / "stamp.json").exists():
        _build()
    cat = {name: np.load(CACHE / f"{name}.npy", mmap_mode="r") for _, _, name, _ in _COLUMNS}
    # offsets from the AvdM10 centre: the pixel frame is the tangent plane there
    cat["xi"] = -(np.asarray(cat["x"]) - cfg.PIX0) * cfg.PIXSCALE     # arcsec, + east
    cat["eta"] = (np.asarray(cat["y"]) - cfg.PIX0) * cfg.PIXSCALE     # arcsec, + north
    cat["r"] = np.hypot(cat["xi"], cat["eta"])
    cat["id"] = np.arange(N_ROWS)
    return cat


# --- geometry --------------------------------------------------------------------------

def tangent_offsets(ra, dec, ra0, dec0):
    """Gnomonic offsets (xi east, eta north) in arcsec of (ra, dec) about (ra0, dec0)."""
    ra, dec = np.radians(ra), np.radians(dec)
    ra0, dec0 = np.radians(ra0), np.radians(dec0)
    cosc = np.sin(dec0) * np.sin(dec) + np.cos(dec0) * np.cos(dec) * np.cos(ra - ra0)
    xi = np.cos(dec) * np.sin(ra - ra0) / cosc
    eta = (np.cos(dec0) * np.sin(dec) - np.sin(dec0) * np.cos(dec) * np.cos(ra - ra0)) / cosc
    return np.degrees(xi) * 3600.0, np.degrees(eta) * 3600.0


def centre_offset(key: str) -> tuple[float, float]:
    """Offset (xi, eta) in arcsec of a literature centre from the AvdM10 origin."""
    c = next(c for c in cfg.CENTRES if c["key"] == key)
    xi, eta = tangent_offsets(c["ra"], c["dec"], cfg.RA0, cfg.DEC0)
    return float(xi), float(eta)


# --- the Haeberle et al. (2024) selection -------------------------------------------------

def pm_total(cat, corrected: bool = False):
    """Total proper motion and its error, with the error inflated by sqrt(chi2_red).

    This is how Extended Data Table 1 quotes errors: per component sigma * sqrt(chi2),
    and for the total, the propagated error sqrt((mu_a s_a)^2 + (mu_d s_d)^2) / mu.
    """
    if corrected:
        pa, pd = np.asarray(cat["pmra_c"]), np.asarray(cat["pmdec_c"])
        sa, sd = np.asarray(cat["pmra_c_err"]), np.asarray(cat["pmdec_c_err"])
    else:
        pa, pd = np.asarray(cat["pmra"]), np.asarray(cat["pmdec"])
        sa, sd = np.asarray(cat["pmra_err"]), np.asarray(cat["pmdec_err"])
    sa = sa * np.sqrt(np.asarray(cat["chi2x"]))
    sd = sd * np.sqrt(np.asarray(cat["chi2y"]))
    mu = np.hypot(pa, pd)
    with np.errstate(invalid="ignore", divide="ignore"):
        smu = np.sqrt((pa * sa) ** 2 + (pd * sd) ** 2) / mu
    return mu, smu, sa, sd


def h24_quality(cat, cuts: dict | None = None) -> np.ndarray:
    """Haeberle et al. (2024) astrometric quality cuts (Methods), as reconstructed here.

    At least 20 measurements, a baseline of at least 20 yr, under 15% of the
    measurements rejected, a total proper-motion error below 0.194 mas/yr (the
    error inflated by sqrt(chi2), as in their table), and chi2_red < 10 in both
    coordinates. Reproduces their 157,320 stars within 90" to 0.1% once the CMD
    selection is added (``h24_cmd``).
    """
    c = dict(cfg.FAST_CUTS, **(cuts or {}))
    nf = np.asarray(cat["nfound"]).astype(float)
    nu = np.asarray(cat["nused"]).astype(float)
    mu, smu, _, _ = pm_total(cat)
    with np.errstate(invalid="ignore", divide="ignore"):
        ok = (np.isfinite(np.asarray(cat["pmra"]))
              & (nu >= c["nused_min"]) & (np.asarray(cat["baseline"]) >= c["baseline_min"])
              & ((nf - nu) / nf < c["reject_frac_max"]) & (smu < c["pm_err_max"])
              & (np.asarray(cat["chi2x"]) < c["chi2_max"]) & (np.asarray(cat["chi2y"]) < c["chi2_max"]))
    return ok


def cmd_polygon() -> np.ndarray:
    """The dashed 'CMD selection' envelope of Haeberle et al. (2024), Fig. 2.

    Read from the vector paths of the published figure (literature/h24_cmd_selection.json):
    two 20-vertex polylines in (F606W - F814W, F606W), closed into one polygon.
    """
    d = json.loads((cfg.LITERATURE_DIR / "h24_cmd_selection.json").read_text())
    return np.array(d["left"] + d["right"][::-1])


def h24_cmd(cat, mags: str = "m3") -> np.ndarray:
    """Stars inside the CMD envelope, using KS2 method-3 magnitudes by default."""
    from matplotlib.path import Path as MplPath

    m6 = np.asarray(cat["m606_m3" if mags == "m3" else "m606"]).astype(float)
    m8 = np.asarray(cat["m814_m3" if mags == "m3" else "m814"]).astype(float)
    col = m6 - m8
    fin = np.isfinite(col) & np.isfinite(m6)
    inside = np.zeros(len(col), bool)
    inside[fin] = MplPath(cmd_polygon()).contains_points(np.column_stack([col[fin], m6[fin]]))
    return inside


def pm_to_kms(mu_masyr, dist_kpc: float = cfg.DIST_KPC):
    return cfg.KMS_PER_MASYR_KPC * np.asarray(mu_masyr) * dist_kpc


def arcsec_to_pc(theta_arcsec, dist_kpc: float = cfg.DIST_KPC):
    return np.asarray(theta_arcsec) * dist_kpc * 1e3 / 206264.80624709636


if __name__ == "__main__":
    import time

    t0 = time.time()
    cat = load()
    print(f"loaded {len(cat['ra'])} rows in {time.time() - t0:.1f} s")
    q = h24_quality(cat)
    inn = np.isfinite(np.asarray(cat["pmra"])) & (cat["r"] < 90)
    print("within 90\": %d with PMs, %d pass quality, %d also inside the CMD envelope"
          % (inn.sum(), (inn & q).sum(), (inn & q & h24_cmd(cat)).sum()))
