"""Are gamma-ray bursts spread evenly over the sky?

The statistics are BATSE's (Briggs 1993; Briggs et al. 1996, ApJ 459, 40):

* <cos theta>      Galactic dipole: theta is the angle to the Galactic centre.
                   A population in the Milky Way, seen from the Sun 8 kpc
                   off-centre, is brighter toward the centre: > 0.
* <sin^2 b> - 1/3  Galactic quadrupole: b is Galactic latitude. A disc
                   population crowds toward b = 0: < 0.
* <sin dec>, <sin^2 dec> - 1/3   the same in equatorial coordinates, where
                   the instrument's exposure shows up.
* W (Watson)       3 R^2 / N with R the length of the summed unit vectors: a
                   dipole in any direction (chi^2 with 3 d.o.f. if isotropic).
* B (Bingham)      (15 N / 2) sum (lambda_i - 1/3)^2 over the eigenvalues of
                   the orientation matrix: a quadrupole of any orientation
                   (chi^2 with 5 d.o.f.).
* <cos phi>        dipole toward the Sun at the trigger time, and
  <sin^2 beta> - 1/3   quadrupole about the ecliptic: tests for an origin in
                   the Solar System (the Oort cloud, say).

For an isotropic sky seen through an exposure that is not uniform the expected
values shift away from 0, 3 and 5. They are found two ways: drawing isotropic
skies through the exposure model, and keeping the bursts' own declinations
while scrambling their right ascensions, which needs no exposure model at all
as long as the exposure depends only on declination.
"""

from __future__ import annotations

import numpy as np

from exposure import draw_isotropic

# --- Fixed rotations (built once from astropy; checked in test_physics.py) ---


def _rotation(frame: str) -> np.ndarray:
    """3x3 matrix R with v_frame = R @ v_icrs, from how astropy moves the ICRS axes.

    Directions only (no distances), so for the barycentric ecliptic frame this
    is the pure rotation between the two sets of axes.
    """
    from astropy.coordinates import SkyCoord

    axes = SkyCoord(ra=[0.0, 90.0, 0.0], dec=[0.0, 0.0, 90.0], unit="deg", frame="icrs")
    t = axes.transform_to(frame).represent_as("unitspherical").to_cartesian()
    # Column j is the image of ICRS axis j.
    return np.array([t.x.value, t.y.value, t.z.value])


_R_CACHE: dict[str, np.ndarray] = {}


def rotation_matrix(frame: str) -> np.ndarray:
    if frame not in _R_CACHE:
        _R_CACHE[frame] = _rotation(frame)
    return _R_CACHE[frame]


def unit_vectors(lon_deg, lat_deg) -> np.ndarray:
    lo, la = np.radians(np.asarray(lon_deg, float)), np.radians(np.asarray(lat_deg, float))
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], axis=-1)


def to_frame(vec_icrs: np.ndarray, frame: str) -> np.ndarray:
    return vec_icrs @ rotation_matrix(frame).T


def galactic_lb(ra_deg, dec_deg) -> tuple[np.ndarray, np.ndarray]:
    g = to_frame(unit_vectors(ra_deg, dec_deg), "galactic")
    return (np.degrees(np.arctan2(g[..., 1], g[..., 0])) % 360.0,
            np.degrees(np.arcsin(np.clip(g[..., 2], -1, 1))))


def sun_unit_vectors(mjd) -> np.ndarray:
    """Direction of the Sun as seen from the Earth at each time (equatorial axes).

    get_body returns the Sun in the geocentric GCRS frame, whose axes are the
    ICRS axes; its right ascension and declination are what we want. (Do not
    transform it to ICRS: that moves the origin to the solar-system
    barycentre, a few hundred thousand km from the Sun's centre, and the
    direction becomes meaningless.)
    """
    import astropy.units as u
    from astropy.coordinates import get_body
    from astropy.time import Time

    s = get_body("sun", Time(np.asarray(mjd, float), format="mjd", scale="utc"))
    return unit_vectors(s.ra.to_value(u.deg), s.dec.to_value(u.deg))


# ---------------------------------------------------------------------------
# The statistics
# ---------------------------------------------------------------------------

STAT_NAMES = ("cos_theta", "sin2b", "sin_dec", "sin2dec", "watson", "bingham", "cos_sun", "sin2beta")
STAT_LABELS = {
    "cos_theta": "<cos θ> (Galactic dipole)",
    "sin2b": "<sin² b> − 1/3 (Galactic quadrupole)",
    "sin_dec": "<sin δ> (equatorial dipole)",
    "sin2dec": "<sin² δ> − 1/3 (equatorial quadrupole)",
    "watson": "Watson W (dipole, any direction)",
    "bingham": "Bingham B (quadrupole, any orientation)",
    "cos_sun": "<cos φ> (dipole toward the Sun)",
    "sin2beta": "<sin² β> − 1/3 (ecliptic quadrupole)",
}


def statistics(vec_icrs: np.ndarray, sun_icrs: np.ndarray | None = None) -> dict:
    """All isotropy statistics for one sky. vec_icrs: (..., N, 3) unit vectors.

    Works on a stack of skies at once (leading axes), which is how the Monte
    Carlo uses it.
    """
    n = vec_icrs.shape[-2]
    gal = to_frame(vec_icrs, "galactic")
    ecl = to_frame(vec_icrs, "barycentricmeanecliptic")
    out = {
        "cos_theta": gal[..., 0].mean(-1),
        "sin2b": (gal[..., 2] ** 2).mean(-1) - 1.0 / 3.0,
        "sin_dec": vec_icrs[..., 2].mean(-1),
        "sin2dec": (vec_icrs[..., 2] ** 2).mean(-1) - 1.0 / 3.0,
        "sin2beta": (ecl[..., 2] ** 2).mean(-1) - 1.0 / 3.0,
    }
    s = vec_icrs.sum(-2)
    out["watson"] = 3.0 * (s ** 2).sum(-1) / n
    t = np.einsum("...ni,...nj->...ij", vec_icrs, vec_icrs) / n
    lam = np.linalg.eigvalsh(t)
    out["bingham"] = 15.0 * n / 2.0 * ((lam - 1.0 / 3.0) ** 2).sum(-1)
    if sun_icrs is not None:
        out["cos_sun"] = (vec_icrs * sun_icrs).sum(-1).mean(-1)
    return out


def exposure_moments(decs, eps) -> dict:
    """Exact expected moments for an isotropic sky seen through eps(dec).

    With the exposure a function of declination only, the expected unit
    vector is (0, 0, <sin dec>) and the expected second moments are diagonal,
    so the Galactic moments follow from <sin dec> and <sin^2 dec> alone:
      E[cos theta]      = z_GC <sin dec>
      E[sin^2 b] - 1/3  = (<sin^2 dec> - 1/3)(3 z_NGP^2 - 1)/2
    where z_GC and z_NGP are the declination sines of the Galactic centre and
    the north Galactic pole.
    """
    step = decs[1] - decs[0]
    lo, hi = np.radians(decs - step / 2), np.radians(decs + step / 2)
    w = eps * (np.sin(hi) - np.sin(lo))  # exposure x solid angle per cell (/2pi)
    # Exact integrals of sin and sin^2 over each cell, per unit sin(dec).
    m1 = eps * (np.sin(hi) ** 2 - np.sin(lo) ** 2) / 2
    m2 = eps * (np.sin(hi) ** 3 - np.sin(lo) ** 3) / 3
    sin_dec, sin2dec = m1.sum() / w.sum(), m2.sum() / w.sum()
    r = rotation_matrix("galactic")
    z_gc, z_ngp = r[0, 2], r[2, 2]  # z-components (ICRS) of the GC and NGP directions
    return {
        "sin_dec": float(sin_dec),
        "sin2dec": float(sin2dec - 1 / 3),
        "cos_theta": float(z_gc * sin_dec),
        "sin2b": float((sin2dec - 1 / 3) * (3 * z_ngp ** 2 - 1) / 2),
        "mean_exposure": float(w.sum() / 2.0),  # sum of eps * d(sin dec) over [-1, 1], halved
    }


# ---------------------------------------------------------------------------
# Null distributions
# ---------------------------------------------------------------------------


def null_exposure(n: int, decs, eps, n_sky: int, rng, sun_pool: np.ndarray | None = None,
                  chunk: int = 200) -> dict:
    """Statistics of `n_sky` isotropic skies of `n` bursts drawn through eps(dec).

    Each simulated burst is given the Sun direction of a randomly chosen real
    trigger time (from `sun_pool`), so the Sun dipole's null includes the real
    seasonal sampling.
    """
    acc = {k: [] for k in STAT_NAMES}
    for start in range(0, n_sky, chunk):
        m = min(chunk, n_sky - start)
        ra, dec = draw_isotropic(m * n, decs, eps, rng)
        v = unit_vectors(ra, dec).reshape(m, n, 3)
        sun = None
        if sun_pool is not None:
            sun = sun_pool[rng.integers(0, len(sun_pool), size=m * n)].reshape(m, n, 3)
        st = statistics(v, sun)
        for k, val in st.items():
            acc[k].append(np.atleast_1d(val))
    return {k: np.concatenate(v) for k, v in acc.items() if v}


def null_ra_scramble(ra, dec, n_sky: int, rng, sun_icrs: np.ndarray | None = None,
                     chunk: int = 200) -> dict:
    """Keep each burst's declination (and trigger time); randomize its right ascension."""
    dec = np.asarray(dec, float)
    n = len(dec)
    acc = {k: [] for k in STAT_NAMES}
    for start in range(0, n_sky, chunk):
        m = min(chunk, n_sky - start)
        ra_s = rng.random((m, n)) * 360.0
        v = unit_vectors(ra_s, np.broadcast_to(dec, (m, n)))
        sun = None if sun_icrs is None else np.broadcast_to(sun_icrs, (m, n, 3))
        st = statistics(v, sun)
        for k, val in st.items():
            acc[k].append(np.atleast_1d(val))
    return {k: np.concatenate(v) for k, v in acc.items() if v}


def compare(observed: dict, null: dict) -> dict:
    """Observed value against a null sample: expected mean, spread, deviation, p-value."""
    out = {}
    for k, obs in observed.items():
        if k not in null:
            continue
        s = null[k]
        mu, sd = float(np.mean(s)), float(np.std(s, ddof=1))
        if sd < 1e-12:
            # Fixed by construction (the RA scramble keeps every declination,
            # so <sin dec> and <sin^2 dec> cannot change): not a test.
            out[k] = {"observed": float(obs), "expected": mu, "sigma": 0.0,
                      "deviation_sigma": None, "p_value": None, "fixed_by_null": True}
            continue
        # Two-sided for the signed moments, one-sided (excess) for W and B.
        if k in ("watson", "bingham"):
            p = (np.sum(s >= obs) + 1) / (len(s) + 1)
        else:
            p = (np.sum(np.abs(s - mu) >= abs(obs - mu)) + 1) / (len(s) + 1)
        out[k] = {"observed": float(obs), "expected": mu, "sigma": sd,
                  "deviation_sigma": (float(obs) - mu) / sd, "p_value": float(p)}
    return out
