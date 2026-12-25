"""How much of its time did each patch of sky spend in view?

A gamma-ray burst monitor in low Earth orbit cannot see the part of the sky
hidden behind the Earth (about 30% of it at any moment), and it is switched off
inside the South Atlantic Anomaly (SAA), where trapped particles swamp the
detectors. Averaged over many orbits both effects depend only on declination:
the orbit's slow precession (53 days for Fermi) and the Earth's rotation spread
them evenly in right ascension.

For GBM we measure the exposure directly from Fermi's recorded position history:
at each sampled minute, the Earth blocks a circle on the sky centred on the
nadir, of angular radius arcsin((R_earth + h_atm) / r), and the SAA flag says
whether GBM was on. The fraction of each declination circle outside the Earth's
disc, averaged over all the minutes GBM was on, is the exposure. A purely
geometric orbit model (inclination, altitude and the SAA polygon, nothing else)
is computed alongside as a cross-check.

For BATSE the team published its own exposure table (``catalogs.load_batse_exposure``).
"""

from __future__ import annotations

import ast
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from astropy.utils import iers

# Greenwich sidereal time needs UT1 - UTC. For dates past its bundled
# Earth-rotation table, astropy downloads a fresh one on every run (it does not
# keep it) and refuses to work offline. Here an error of a whole second in UT1
# moves a position by 0.004 deg; the bundled table's predictions are off by
# ~0.05 s (0.0002 deg) in late 2026. So use the bundled table, with no age
# limit, and never touch the network.
iers.conf.auto_download = False
iers.conf.auto_max_age = None

from config import (
    EXPOSURE_DEC_STEP_DEG,
    GDT_SAA_PATH,
    H_ATMOSPHERE_KM,
    POSHIST_DIR,
    R_EARTH_KM,
)

FERMI_MJDREF = 51910.0 + 7.428703703703703e-4  # MET zero, TT (from the poshist headers)


def dec_grid(step: float = EXPOSURE_DEC_STEP_DEG) -> np.ndarray:
    """Declination bin centres (degrees), avoiding the poles themselves."""
    return np.arange(-90 + step / 2, 90, step)


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------


def occulted_fraction(dec_deg, nadir_dec_deg, theta_deg) -> np.ndarray:
    """Fraction of the declination circle `dec` inside a cap of radius `theta`.

    The cap (the Earth's disc as seen from the spacecraft) is centred at
    declination `nadir_dec`; right ascension does not matter for a whole
    circle. Broadcasts over all arguments. A point n on the circle is inside
    when n.c >= cos(theta), i.e. cos(dRA) >= x with
    x = (cos theta - sin dec sin dec_c) / (cos dec cos dec_c).
    """
    d = np.radians(dec_deg)
    c = np.radians(nadir_dec_deg)
    th = np.radians(theta_deg)
    denom = np.cos(d) * np.cos(c)
    with np.errstate(divide="ignore", invalid="ignore"):
        x = (np.cos(th) - np.sin(d) * np.sin(c)) / denom
    return np.arccos(np.clip(x, -1.0, 1.0)) / np.pi


def earth_radius_angle_deg(r_km, h_atm_km: float = H_ATMOSPHERE_KM) -> np.ndarray:
    """Angular radius of the Earth (plus absorbing atmosphere) seen from radius r."""
    return np.degrees(np.arcsin((R_EARTH_KM + h_atm_km) / np.asarray(r_km)))


# ---------------------------------------------------------------------------
# GBM's SAA polygons, read from GBM Data Tools as data
# ---------------------------------------------------------------------------


@lru_cache(maxsize=1)
def gbm_saa_polygons() -> dict[str, dict]:
    """{class name: {'lat', 'lon', 'met_start', 'met_stop'}} from gdt-fermi's saa.py.

    The file is parsed with `ast`; only literal lists and the numbers inside
    `Time(..., format='fermi')` calls are read. Classes that inherit a shape
    (GbmSaaPolygon7(GbmSaaPolygon5), ...) take their parent's vertices.
    """
    tree = ast.parse(GDT_SAA_PATH.read_text())
    polys: dict[str, dict] = {}
    for node in tree.body:
        if not isinstance(node, ast.ClassDef) or not node.name.startswith("GbmSaaPolygon"):
            continue
        entry: dict = {"parent": node.bases[0].id if node.bases else None}
        for stmt in node.body:
            if not isinstance(stmt, ast.Assign) or not isinstance(stmt.targets[0], ast.Name):
                continue
            key = stmt.targets[0].id
            if key in ("_latitude", "_longitude"):
                entry[key[1:4]] = [float(ast.literal_eval(e)) for e in stmt.value.elts]
            elif key == "_time_range":
                mets = [float(ast.literal_eval(a.args[0])) for a in stmt.value.args]
                entry["met_start"], entry["met_stop"] = mets
        polys[node.name] = entry
    for name, e in polys.items():
        if "lat" not in e:
            parent = polys[e["parent"]]
            e["lat"], e["lon"] = parent["lat"], parent["lon"]
    return polys


def saa_polygon_at(met: float) -> dict:
    for name, e in gbm_saa_polygons().items():
        if e["met_start"] <= met < e["met_stop"]:
            return {"name": name, **e}
    raise ValueError(f"no SAA polygon in force at MET {met}")


def in_gbm_saa(met, lon_deg, lat_deg) -> tuple[np.ndarray, np.ndarray]:
    """Inside the SAA polygon in force at each time? Also returns the polygon names."""
    met = np.asarray(met, float)
    inside = np.zeros(met.shape, bool)
    names = np.full(met.shape, "", dtype=object)
    for name, e in gbm_saa_polygons().items():
        s = (met >= e["met_start"]) & (met < e["met_stop"])
        if s.any():
            names[s] = name
            inside[s] = in_polygon(np.asarray(lon_deg)[s], np.asarray(lat_deg)[s], e["lon"], e["lat"])
    if (names == "").any():
        raise ValueError("times outside every SAA polygon's validity")
    return inside, names


def in_polygon(lon_deg, lat_deg, poly_lon, poly_lat) -> np.ndarray:
    """Point-in-polygon on the (east longitude, latitude) plane, longitudes in [-180, 180)."""
    from matplotlib.path import Path as MplPath

    lon = (np.asarray(lon_deg) + 180.0) % 360.0 - 180.0
    path = MplPath(np.column_stack([poly_lon, poly_lat]))
    return path.contains_points(np.column_stack([lon, np.asarray(lat_deg)]))


# ---------------------------------------------------------------------------
# Fermi position history
# ---------------------------------------------------------------------------


#: A day enters the exposure only if its file is self-consistent: SC_LAT (where
#: the file has it) equals the latitude of the recorded position, and the SAA
#: flag agrees with GBM's own SAA polygon almost everywhere.
QA_LAT_TOL_DEG = 0.01
QA_MIN_LAT_AGREEMENT = 0.99
QA_MIN_SAA_AGREEMENT = 0.98


def _day_quality(d, lat, lon) -> tuple[bool, str, float]:
    if "SC_LAT" in d.files:
        ok_lat = np.mean(np.abs(d["SC_LAT"] - lat) < QA_LAT_TOL_DEG)
        if ok_lat < QA_MIN_LAT_AGREEMENT:
            return False, (f"SC_LAT matches the recorded position in only {ok_lat:.1%} of samples "
                           f"(file columns inconsistent)"), np.nan
    poly_in, _ = in_gbm_saa(d["SCLK_UTC"], lon, lat)
    agree = float(np.mean(poly_in == ((d["FLAGS"] & 0x02) != 0)))
    if agree < QA_MIN_SAA_AGREEMENT:
        return False, f"SAA flag agrees with GBM's polygon in only {agree:.1%} of samples", agree
    return True, "", agree


@lru_cache(maxsize=1)
def load_poshist() -> dict:
    """All sampled minutes from the days that pass the quality checks, concatenated."""
    files = sorted(POSHIST_DIR.glob("poshist_*.npz"))
    if not files:
        raise FileNotFoundError("no position-history samples; run fetch_data.py")
    parts = {k: [] for k in ("met", "x", "y", "z", "lat", "lon", "lon_file", "flags", "day")}
    days, excluded, agreements = [], {}, []
    for f in files:
        d = np.load(f)
        n = len(d["SCLK_UTC"])
        x, y, z = d["POS_X"] / 1e3, d["POS_Y"] / 1e3, d["POS_Z"] / 1e3
        # Geocentric latitude = declination of the position vector, which is what
        # the files' SC_LAT holds; longitude = RA minus Greenwich sidereal time.
        lat = np.degrees(np.arcsin(z / np.sqrt(x * x + y * y + z * z)))
        lon = geographic_longitude(d["SCLK_UTC"], x, y)
        ok, why, agree = _day_quality(d, lat, lon)
        day = f.stem.split("_")[1]
        if not ok:
            excluded[day] = why
            continue
        k = len(days)
        days.append(day)
        agreements.append(agree)
        for key, val in (("met", d["SCLK_UTC"]), ("x", x), ("y", y), ("z", z), ("lat", lat),
                         ("lon", lon), ("flags", d["FLAGS"]), ("day", np.full(n, k))):
            parts[key].append(val)
        # The earliest files (2008-09) have no SC_LON column.
        parts["lon_file"].append(d["SC_LON"] if "SC_LON" in d.files else np.full(n, np.nan))
    out = {k: np.concatenate(v) for k, v in parts.items()}
    out["r"] = np.sqrt(out["x"] ** 2 + out["y"] ** 2 + out["z"] ** 2)
    out["nadir_dec"] = -out["lat"]
    out["in_saa"] = (out["flags"] & 0x02) != 0
    out["days"] = days
    out["excluded_days"] = excluded
    out["saa_agreement_per_day"] = np.array(agreements)
    return out


def geographic_longitude(met, x, y) -> np.ndarray:
    """East longitude (degrees, -180..180) under the spacecraft: RA - Greenwich sidereal time.

    MET counts SI seconds from MJDREF in TT (the poshist headers' TIMESYS).
    """
    from astropy.time import Time

    t = Time(FERMI_MJDREF + np.asarray(met) / 86400.0, format="mjd", scale="tt")
    gmst = t.sidereal_time("mean", "greenwich").deg
    ra = np.degrees(np.arctan2(y, x))
    return (ra - gmst + 180.0) % 360.0 - 180.0


def poshist_checks() -> dict:
    """Sanity checks on the sampled history: frame, SAA flag vs polygon, coverage."""
    ph = load_poshist()
    has_lon = np.isfinite(ph["lon_file"])
    dlon = (ph["lon"][has_lon] - ph["lon_file"][has_lon] + 180.0) % 360.0 - 180.0
    in_poly, names = in_gbm_saa(ph["met"], ph["lon"], ph["lat"])
    agree = in_poly == ph["in_saa"]
    return {
        "excluded_days": ph["excluded_days"],
        "min_daily_saa_agreement": float(ph["saa_agreement_per_day"].min()),
        "n_days": len(ph["days"]),
        "first_day": ph["days"][0], "last_day": ph["days"][-1],
        "n_samples": int(len(ph["met"])),
        "n_samples_without_file_longitude": int((~has_lon).sum()),
        "max_abs_lon_computed_minus_file_deg": float(np.max(np.abs(dlon))),
        "altitude_km_range": [float(ph["r"].min() - R_EARTH_KM), float(ph["r"].max() - R_EARTH_KM)],
        "max_abs_latitude_deg": float(np.max(np.abs(ph["lat"]))),
        "saa_fraction_flag": float(ph["in_saa"].mean()),
        "saa_fraction_polygon": float(in_poly.mean()),
        "flag_polygon_agreement": float(agree.mean()),
        "polygons_seen": sorted(set(names)),
    }


# ---------------------------------------------------------------------------
# Exposure from the recorded history
# ---------------------------------------------------------------------------


def _exposure_from_samples(nadir_dec, r_km, on, decs, h_atm_km, chunk=4000) -> np.ndarray:
    """Mean over samples of on * (1 - occulted fraction), per declination."""
    theta = earth_radius_angle_deg(r_km, h_atm_km)
    acc = np.zeros(len(decs))
    for i in range(0, len(nadir_dec), chunk):
        sl = slice(i, i + chunk)
        occ = occulted_fraction(decs[None, :], nadir_dec[sl, None], theta[sl, None])
        acc += ((1.0 - occ) * on[sl, None]).sum(axis=0)
    return acc / len(nadir_dec)


def gbm_exposure(h_atm_km: float = H_ATMOSPHERE_KM, *, per_day: bool = False) -> dict:
    """GBM's exposure vs declination from Fermi's recorded positions and SAA flags.

    Returns the fraction of time a direction at each declination was both above
    the Earth's limb and seen while GBM was on ('exposure'), the geometric part
    alone ('visible'), and per-day curves when asked.
    """
    ph = load_poshist()
    decs = dec_grid()
    on = (~ph["in_saa"]).astype(float)
    res = {
        "dec": decs,
        "exposure": _exposure_from_samples(ph["nadir_dec"], ph["r"], on, decs, h_atm_km),
        "visible": _exposure_from_samples(ph["nadir_dec"], ph["r"], np.ones_like(on), decs, h_atm_km),
        "saa_fraction": float(ph["in_saa"].mean()),
        "h_atm_km": h_atm_km,
    }
    if per_day:
        curves = []
        for k in range(len(ph["days"])):
            s = ph["day"] == k
            curves.append(_exposure_from_samples(ph["nadir_dec"][s], ph["r"][s], on[s], decs, h_atm_km))
        res["per_day"] = np.array(curves)
        res["days"] = ph["days"]
    return res


# ---------------------------------------------------------------------------
# Faint bursts: GBM is less sensitive toward the Earth's limb
# ---------------------------------------------------------------------------

#: Zenith-angle bins (degrees) for the detection efficiency. Below 110 degrees
#: every direction is above the limb at every altitude Fermi has flown
#: (the limb, 70 km up, lies at 110.2-111.9 degrees from the zenith).
ZENITH_EDGES_DEG = np.arange(0.0, 111.0, 10.0)
ZENITH_NORM_MAX_DEG = 60.0


def zenith_angles_deg(ra_deg, dec_deg, mjd_utc, geo_lat_deg, geo_lon_deg) -> np.ndarray:
    """Angle between each burst and Fermi's zenith at the trigger.

    The trigger catalogue gives Fermi's geocentric latitude and east
    longitude at the trigger; the zenith's right ascension is that longitude
    plus Greenwich mean sidereal time.
    """
    from astropy.time import Time

    gmst = Time(np.asarray(mjd_utc, float), format="mjd", scale="utc").sidereal_time("mean", "greenwich").deg
    z_ra = (np.asarray(geo_lon_deg, float) + gmst) % 360.0
    zd = np.radians(np.asarray(geo_lat_deg, float))
    zr = np.radians(z_ra)
    d, r = np.radians(np.asarray(dec_deg, float)), np.radians(np.asarray(ra_deg, float))
    c = np.sin(d) * np.sin(zd) + np.cos(d) * np.cos(zd) * np.cos(r - zr)
    return np.degrees(np.arccos(np.clip(c, -1.0, 1.0)))


def detection_efficiency(zeta_deg, edges=ZENITH_EDGES_DEG, norm_max=ZENITH_NORM_MAX_DEG) -> dict:
    """Relative detection efficiency vs zenith angle, assuming an isotropic sky.

    For isotropic bursts the number per bin is proportional to the bin's
    solid angle (the drop in cos zeta) times the efficiency; dividing out
    the solid angle leaves the efficiency, normalized to 1 below `norm_max`.
    """
    z = np.asarray(zeta_deg, float)
    h, _ = np.histogram(z, edges)
    solid = np.cos(np.radians(edges[:-1])) - np.cos(np.radians(edges[1:]))
    eff = h / solid
    err = np.sqrt(np.maximum(h, 1)) / solid
    ref = edges[1:] <= norm_max
    scale = np.sum(h[ref]) / np.sum(solid[ref])
    return {"edges": edges, "efficiency": eff / scale, "error": err / scale, "counts": h, "n": int(len(z))}


def blur_check(zeta_deg, sigma_deg, limb_deg: float, edges=ZENITH_EDGES_DEG,
               norm_max=ZENITH_NORM_MAX_DEG, *, efficiency=None, n_per: int = 400, rng=None) -> dict:
    """What the bursts' position errors alone do to the measured efficiency.

    A position error moves a burst's apparent zenith angle. Inside the sky
    this averages out, but at the Earth's limb bursts are pushed beyond it,
    where there are no real ones to replace them, so the last bins look
    emptier than they are. Forward model: isotropic bursts above the limb
    (density ~ sin zeta) with a flat efficiency, each moved by one of the real
    bursts' errors in a random direction, histogrammed like the data. The
    result is the efficiency a perfect detector would appear to have; dividing
    the measured one by it is a first-order correction. The model's share of
    bursts that land beyond the limb, against the real share, tests the error
    model (more than observed means the errors, and so the correction, are
    overstated). For that share the simulated bursts are weighted by
    `efficiency` (per bin, at their true angle), since a real detector misses
    some of the bursts near the limb that a flat one would push past it.
    n_per simulated bursts per real one keep the Monte Carlo noise of the
    flat response near 1% even in the small bins at the zenith.
    """
    rng = np.random.default_rng() if rng is None else rng
    sig = np.asarray(sigma_deg, float)
    zeta = np.asarray(zeta_deg, float)
    n = len(sig) * n_per
    z_true = np.arccos(rng.uniform(np.cos(np.radians(limb_deg)), 1.0, n))
    rho = np.radians(np.repeat(sig, n_per)) * np.sqrt(-2.0 * np.log(rng.uniform(size=n)))
    psi = rng.uniform(0.0, 2 * np.pi, n)
    cz = np.cos(z_true) * np.cos(rho) + np.sin(z_true) * np.sin(rho) * np.cos(psi)
    z_obs = np.degrees(np.arccos(np.clip(cz, -1.0, 1.0)))
    flat = detection_efficiency(z_obs, edges, norm_max)["efficiency"]
    w = np.ones(n)
    if efficiency is not None:
        k = np.clip(np.digitize(np.degrees(z_true), edges) - 1, 0, len(edges) - 2)
        w = np.asarray(efficiency, float)[k]
    beyond = z_obs > limb_deg + 1.0
    return {"flat_efficiency_as_observed": flat,
            "predicted_fraction_beyond_limb": float(np.sum(w * beyond) / np.sum(w)),
            "observed_fraction_beyond_limb": float(np.mean(zeta > limb_deg + 1.0)),
            "limb_deg": float(limb_deg)}


def gbm_exposure_weighted(eta_edges, eta, h_atm_km: float = H_ATMOSPHERE_KM, *, n_alpha: int = 720,
                          lat_step: float = 0.5) -> np.ndarray:
    """GBM exposure when the chance of detecting a burst depends on its zenith angle.

    eta (per bin of eta_edges) multiplies the visibility: 1 everywhere gives
    back the purely geometric exposure. Samples are grouped by the latitude
    of Fermi (= declination of the zenith); for each group the efficiency is
    averaged around every declination circle.
    """
    ph = load_poshist()
    decs = dec_grid()
    on = ~ph["in_saa"]
    lat = ph["lat"]
    bins = np.arange(-27.0, 27.0 + lat_step, lat_step)
    k = np.clip(np.digitize(lat, bins) - 1, 0, len(bins) - 2)
    alpha = (np.arange(n_alpha) + 0.5) * 2 * np.pi / n_alpha
    sd, cd = np.sin(np.radians(decs))[:, None], np.cos(np.radians(decs))[:, None]
    eta = np.asarray(eta, float)
    acc = np.zeros(len(decs))
    for j in np.unique(k[on]):
        s = on & (k == j)
        w = s.sum()
        zc = np.radians(lat[s].mean())
        limb = 180.0 - earth_radius_angle_deg(ph["r"][s].mean(), h_atm_km)
        cosz = sd * np.sin(zc) + cd * np.cos(zc) * np.cos(alpha)[None, :]
        zeta = np.degrees(np.arccos(np.clip(cosz, -1, 1)))
        idx = np.clip(np.digitize(zeta, eta_edges) - 1, 0, len(eta) - 1)
        vis = zeta < limb
        acc += w * np.mean(eta[idx] * vis, axis=1)
    return acc / len(lat)


def orbit_model_exposure(inclination_deg: float, r_km: np.ndarray, saa_lon, saa_lat,
                         h_atm_km: float = H_ATMOSPHERE_KM, n_u: int = 720,
                         n_node: int = 360) -> np.ndarray:
    """Exposure for an idealized circular orbit, as a cross-check.

    Positions are spread evenly in argument of latitude u and in the
    Earth-fixed longitude of the ascending node (the Earth turns under the
    orbit), so the SAA is sampled the way a long mission samples it. `r_km`
    is a set of orbital radii, each given equal weight (the mission's
    altitude history).
    """
    decs = dec_grid()
    i = np.radians(inclination_deg)
    u = (np.arange(n_u) + 0.5) * 2 * np.pi / n_u
    lam = (np.arange(n_node) + 0.5) * 2 * np.pi / n_node
    U, L = np.meshgrid(u, lam, indexing="ij")
    x = np.cos(L) * np.cos(U) - np.sin(L) * np.sin(U) * np.cos(i)
    y = np.sin(L) * np.cos(U) + np.cos(L) * np.sin(U) * np.cos(i)
    z = np.sin(U) * np.sin(i)
    lat = np.degrees(np.arcsin(z)).ravel()
    lon = np.degrees(np.arctan2(y, x)).ravel()
    on = (~in_polygon(lon, lat, saa_lon, saa_lat)).astype(float)
    # The occultation depends on latitude only: bin it to keep this fast.
    lat_bins = np.linspace(-inclination_deg, inclination_deg, 241)
    idx = np.clip(np.digitize(lat, lat_bins) - 1, 0, len(lat_bins) - 2)
    centres = 0.5 * (lat_bins[1:] + lat_bins[:-1])
    w_on = np.bincount(idx, weights=on, minlength=len(centres)) / len(lat)
    out = np.zeros(len(decs))
    for r in np.atleast_1d(r_km):
        theta = earth_radius_angle_deg(r, h_atm_km)
        occ = occulted_fraction(decs[None, :], -centres[:, None], theta)
        out += ((1.0 - occ) * w_on[:, None]).sum(axis=0)
    return out / len(np.atleast_1d(r_km))


def fitted_inclination_deg() -> float:
    """Orbit inclination from the recorded positions: the highest latitude reached."""
    return float(np.max(np.abs(load_poshist()["lat"])))


# ---------------------------------------------------------------------------
# Using an exposure
# ---------------------------------------------------------------------------


def sky_mean(decs, eps) -> float:
    """Sky-averaged exposure fraction (the exposure is a function of dec only)."""
    w = np.cos(np.radians(decs))
    return float(np.sum(eps * w) / np.sum(w))


def exposure_at(dec_deg, decs, eps) -> np.ndarray:
    return np.interp(dec_deg, decs, eps)


def draw_isotropic(n: int, decs, eps, rng) -> tuple[np.ndarray, np.ndarray]:
    """n directions from an isotropic sky seen through a dec-only exposure.

    The declination is drawn from p(dec) ~ eps(dec) cos(dec) by inverting its
    cumulative distribution on the grid (linear within cells); right ascension
    is uniform.
    """
    step = decs[1] - decs[0]
    edges = np.concatenate([decs - step / 2, [decs[-1] + step / 2]])
    # Probability per cell: eps times the solid angle of the cell.
    p = eps * (np.sin(np.radians(edges[1:])) - np.sin(np.radians(edges[:-1])))
    cdf = np.concatenate([[0.0], np.cumsum(p)])
    cdf /= cdf[-1]
    u = rng.random(n)
    k = np.clip(np.searchsorted(cdf, u, side="right") - 1, 0, len(decs) - 1)
    # Within a cell, uniform in sin(dec) (equal-area), which the exposure barely varies over.
    frac = (u - cdf[k]) / np.maximum(cdf[k + 1] - cdf[k], 1e-300)
    s_lo, s_hi = np.sin(np.radians(edges[k])), np.sin(np.radians(edges[k + 1]))
    dec = np.degrees(np.arcsin(s_lo + frac * (s_hi - s_lo)))
    ra = rng.random(n) * 360.0
    return ra, dec


def save_exposure_table(path: Path, decs, columns: dict) -> None:
    payload = {"dec_deg": decs.tolist(), **{k: np.asarray(v).tolist() for k, v in columns.items()}}
    path.write_text(json.dumps(payload))
