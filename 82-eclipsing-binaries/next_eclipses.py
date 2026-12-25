"""When can I watch? The next eclipses of AI Phe and CM Dra, in UTC, as seen from Earth.

    python next_eclipses.py                                # from today, 30 days
    python next_eclipses.py --start 2027-06-01 --days 10
    python next_eclipses.py --site 28.30 -16.51            # only what this place can see: star
                                                           # above 30 degrees, Sun below -12
                                                           # (latitude, longitude east; here Tenerife)

AI Phe comes from the three-star orbit (its clock runs early or late by up to half an hour, see
triple.py), CM Dra from the TESS clock of fit_cmdra.py. The times are for the Earth's centre;
elsewhere on Earth they differ by at most 0.02 seconds. Needs data/results.json (run run.py
first); works offline.
"""

from __future__ import annotations

import argparse
import datetime
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as cfg  # before numpy: it sets one BLAS thread per process  # noqa: E402
import numpy as np  # noqa: E402


def results() -> dict:
    return json.loads(cfg.RESULTS_PATH.read_text())


def ai_phe(res: dict, lo: float, hi: float) -> list[tuple[float, int]]:
    """(mid-eclipse BJD in TDB, 1 = primary or 2 = secondary) between two Julian dates."""
    import fit_triple as ft
    import triple as T

    best = ft.posterior()[2]
    n = np.arange(math.floor((lo - T.T_REF) / T.P_REF) - 1, math.ceil((hi - T.T_REF) / T.P_REF) + 2)
    out = []
    for which, frac in ((1, 0.0), (2, 0.458)):
        t = T.simulate(best, T.T_REF + (n + frac) * T.P_REF, np.full(n.size, which), [])[0]
        out += [(float(x), which) for x in t if lo <= x <= hi]
    return sorted(out)


def cm_dra(res: dict, lo: float, hi: float) -> list[tuple[float, int]]:
    q = res["cm_dra"]["ephemeris"]
    n = np.arange(math.floor((lo - q["t0"]) / q["period"]) - 1, math.ceil((hi - q["t0"]) / q["period"]) + 2)
    t1 = q["t0"] + n * q["period"]
    t2 = t1 + q["period"] / 2 + q["lag_s"] / 86400
    return sorted((float(x), w) for t, w in ((t1, 1), (t2, 2)) for x in t if lo <= x <= hi)


def shape(res: dict, name: str, which: int) -> tuple[float, float]:
    """Hours from first to last contact, and the depth in TESS's red light."""
    import eclipse as ec

    if name == "AI Phe":
        a = res["ai_phe"]
        f = a["fit"]
        e, w, inc, P = f["e1"][0], math.radians(f["omega1"][0]), math.radians(f["inc1"][0]), f["P1"][0]
        light2 = 0.569                                    # the fit of fit_aiphe.py, rounded
        ld = (*ec.h1h2_to_power2(0.812, 0.478), *ec.h1h2_to_power2(0.744, 0.409))
    else:
        a = res["cm_dra"]
        c = a["forced"]["common law"]
        e, w = math.hypot(a["ephemeris"]["ecosw"], c["esinw"]), math.atan2(c["esinw"], a["ephemeris"]["ecosw"])
        inc, P, light2, ld = math.radians(a["inc"]), a["ephemeris"]["period"], 0.469, tuple(c["ld"])
    r1, r2 = a["r1"][0], a["r2"][0]
    t = np.linspace(-0.6, 0.6, 12001) * (1 if name == "AI Phe" else 0.1)
    z = ec.separation(t, P, e, w, inc, which, 0.0)[0]
    flux = ec.eclipse_flux(np.array([0.0]), P, r1, r2, inc, e, w, light2, ec.POWER2, *ld, which, 0.0)[0]
    return float(np.sum(z < r1 + r2) * (t[1] - t[0]) * 24), float(1 - flux)


def at_earth(bjd_tdb: float, name: str):
    """Barycentric time -> the moment the same light reaches the Earth (UTC)."""
    import astropy.units as u
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time

    q = cfg.SYSTEMS[name]
    star = SkyCoord(q["ra"] * u.deg, q["dec"] * u.deg)
    geo = EarthLocation.from_geocentric(0, 0, 0, unit=u.m)
    t = Time(bjd_tdb, format="jd", scale="tdb", location=geo)
    for _ in range(3):
        t = Time(bjd_tdb, format="jd", scale="tdb", location=geo) - t.light_travel_time(star, ephemeris="builtin")
    return t.utc


def altitudes(t, name: str, lat: float, lon: float) -> tuple[float, float]:
    """Height of the star and of the Sun above the horizon (degrees)."""
    import astropy.units as u
    from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_sun

    q = cfg.SYSTEMS[name]
    frame = AltAz(obstime=t, location=EarthLocation(lat=lat * u.deg, lon=lon * u.deg))
    return (float(SkyCoord(q["ra"] * u.deg, q["dec"] * u.deg).transform_to(frame).alt.deg),
            float(get_sun(t).transform_to(frame).alt.deg))


def table(start: str, days: float, site=None) -> list[str]:
    import warnings

    from astropy.time import Time
    from astropy.utils import iers
    from astropy.utils.exceptions import AstropyWarning

    # offline: without tables of the Earth's future wobble; a star's height does not need them
    iers.conf.auto_download, iers.conf.auto_max_age = False, None
    warnings.simplefilter("ignore", AstropyWarning)
    res = results()
    lo = Time(start, scale="utc").jd
    out = [f"{'UTC (middle)':<18}{'star':<8}{'eclipse':<11}{'lasts':>7}{'depth':>7}" + ("  height  Sun" if site else "")]
    rows = []
    for name, f in (("AI Phe", ai_phe), ("CM Dra", cm_dra)):
        look = {w: shape(res, name, w) for w in (1, 2)}
        for bjd, which in f(res, lo - 0.01, lo + days + 0.01):
            t = at_earth(bjd, name)
            alt = altitudes(t, name, *site) if site else None
            if lo <= t.jd <= lo + days and (alt is None or (alt[0] > 30 and alt[1] < -12)):
                rows.append((t.jd, f"{t.strftime('%Y-%m-%d %H:%M'):<18}{name:<8}{('primary', 'secondary')[which - 1]:<11}"
                             f"{look[which][0]:>5.1f} h{100 * look[which][1]:>6.0f}%"
                             + (f"{alt[0]:>7.0f}°{alt[1]:>5.0f}°" if alt else "")))
    return out + [r[1] for r in sorted(rows)]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--start", default=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d"), help="first day, YYYY-MM-DD")
    ap.add_argument("--days", type=float, default=30)
    ap.add_argument("--site", type=float, nargs=2, metavar=("LAT", "LON"), help="degrees north, degrees east")
    a = ap.parse_args(argv)
    if not cfg.RESULTS_PATH.exists():
        print("data/results.json is missing: run run.py first")
        return 1
    print("\n".join(table(a.start, a.days, a.site)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
