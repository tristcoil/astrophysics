"""Where the three detectors are, which way their arms point, and what they hear.

A gravitational wave stretches space along one direction while squeezing it
along the perpendicular one. An L-shaped interferometer measures the
difference between its two arm lengths, so its output is the contraction of
the wave's strain tensor h_ij with the detector tensor D = (x x - y y) / 2
(x, y the unit vectors along the arms)::

    h(t) = F+(ra, dec, psi, t) h+(t) + Fx(ra, dec, psi, t) hx(t)

F+ and Fx, the antenna patterns, depend on where the source is relative to
the detector (and on the polarization angle psi that orients the binary's
axes on the sky). They lie between -1 and 1 and are zero in four "blind"
directions in the plane of the arms, at 45 degrees to them. GW170817 sat near
one of Virgo's blind spots, which is why Virgo saw so little of it and why
that near-silence helped pin down the sky position.

The wave also reaches the three sites at different times, up to the light
travel time between them (10 ms Hanford-Livingston, 27 ms Hanford-Virgo):
detector at position r hears a wave from direction n at t_geocentre - n.r/c.

Every convention here is LALSuite's (LALDetectors.h for the sites,
XLALComputeDetAMResponse for F+ and Fx, XLALTimeDelayFromEarthCenter for the
delays, XLALGreenwichMeanSiderealTime for the Earth's rotation), so the
results can be compared with LIGO/Virgo's own numbers; ``crosscheck_lal.py``
does that comparison.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

C_SI = 299792458.0

#: WGS-84 reference ellipsoid, the Earth model LIGO's coordinates are quoted on.
WGS84_A = 6378137.0
WGS84_F = 1.0 / 298.257223563

#: Leap seconds: (first GPS second at which it applies, GPS - UTC from then on).
#: GPS time started equal to UTC on 1980-01-06; by GW170817 it was 18 s ahead.
GPS_LEAP_SECONDS = (
    (46828800, 1), (78364801, 2), (109900802, 3), (173059203, 4), (252028804, 5),
    (315187205, 6), (346723206, 7), (393984007, 8), (425520008, 9), (457056009, 10),
    (504489610, 11), (551750411, 12), (599184012, 13), (820108813, 14), (914803214, 15),
    (1025136015, 16), (1119744016, 17), (1167264017, 18),
)
_LEAP_STARTS = frozenset(start for start, _ in GPS_LEAP_SECONDS)
#: Julian day number of the GPS epoch's date, 1980-01-06 (JD 2444244.5 at its midnight).
GPS_EPOCH_JDN = 2444245
J2000_JD = 2451545.0


@dataclass(frozen=True)
class Detector:
    """An L-shaped interferometer: where its corner is and where its arms point.

    Angles follow LALSuite: geodetic latitude, east longitude, azimuth measured
    clockwise from local North, altitude up from the local horizontal (the
    arms are straight while the Earth curves away beneath them, so each tilts
    very slightly relative to the ground at the corner).
    """

    name: str
    prefix: str
    latitude: float    # radians
    longitude: float   # radians, east positive
    elevation: float   # metres above the ellipsoid
    x_azimuth: float
    y_azimuth: float
    x_altitude: float
    y_altitude: float
    arm_length_km: float

    def _local_axes(self):
        """East, North and Up unit vectors at the vertex, in Earth-fixed axes."""
        lat, lon = self.latitude, self.longitude
        east = np.array([-np.sin(lon), np.cos(lon), 0.0])
        north = np.array([-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)])
        up = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
        return east, north, up

    def arm(self, which: str) -> np.ndarray:
        """Unit vector along the x or y arm, Earth-centred Earth-fixed axes."""
        az = self.x_azimuth if which == "x" else self.y_azimuth
        alt = self.x_altitude if which == "x" else self.y_altitude
        east, north, up = self._local_axes()
        return np.cos(alt) * (np.sin(az) * east + np.cos(az) * north) + np.sin(alt) * up

    @property
    def vertex(self) -> np.ndarray:
        """Earth-centred Earth-fixed position of the corner station (m)."""
        e2 = WGS84_F * (2.0 - WGS84_F)
        lat, lon, h = self.latitude, self.longitude, self.elevation
        n = WGS84_A / np.sqrt(1.0 - e2 * np.sin(lat) ** 2)
        return np.array([(n + h) * np.cos(lat) * np.cos(lon),
                         (n + h) * np.cos(lat) * np.sin(lon),
                         (n * (1.0 - e2) + h) * np.sin(lat)])

    @property
    def tensor(self) -> np.ndarray:
        """Detector response tensor D = (x x - y y) / 2."""
        x, y = self.arm("x"), self.arm("y")
        return 0.5 * (np.outer(x, x) - np.outer(y, y))


#: Site constants from LALSuite's LALDetectors.h (LAL_LHO_4K_*, LAL_LLO_4K_*, LAL_VIRGO_*).
DETECTORS = {
    "H1": Detector("LIGO Hanford", "H1", 0.81079526383, -2.08405676917, 142.554,
                   5.65487724844, 4.08408092164, -0.00061950000, 0.00001250000, 4.0),
    "L1": Detector("LIGO Livingston", "L1", 0.53342313506, -1.58430937078, -6.574,
                   4.40317772346, 2.83238139666, -0.00031210000, -0.00061070000, 4.0),
    "V1": Detector("Virgo", "V1", 0.76151183984, 0.18333805213, 51.884,
                   0.33916285222, 5.05155183261, 0.0, 0.0, 3.0),
}


# --------------------------------------------------------------------------- time

def gps_minus_utc(gps) -> int:
    """Leap seconds accumulated by a GPS time (GPS - UTC, seconds)."""
    out = 0
    for start, n in GPS_LEAP_SECONDS:
        if gps >= start:
            out = n
    return out


def gmst(gps) -> float | np.ndarray:
    """Greenwich mean sidereal time (radians) at a GPS time.

    The IAU 1982 expression (Aoki et al. 1982) in UT1, approximated by UTC as
    LALSuite does (|UT1 - UTC| < 0.9 s, i.e. < 4 arcsec of Earth rotation)::

        GMST = 24110.54841 s + 8640184.812866 s T + 0.093104 s T^2 - 6.2e-6 s T^3
               + (UT1 day fraction),   T = Julian centuries since J2000.0

    Written in the same order of operations as XLALGreenwichSiderealTime.
    """
    gps_arr = np.atleast_1d(np.asarray(gps, float))
    out = np.empty(gps_arr.shape)
    for i, g in enumerate(gps_arr):
        sec_int = int(np.floor(g))
        nano = (g - sec_int) * 1e9
        offset = gps_minus_utc(sec_int)
        if sec_int in _LEAP_STARTS:
            offset -= 1          # the leap second itself is 23:59:60, i.e. the next day's 0 s
        utc = sec_int - offset
        days, sec_of_day = divmod(utc, 86400)
        jd = (GPS_EPOCH_JDN + days) + float(sec_of_day) / 86400.0 - 0.5
        t_hi = (jd - J2000_JD) / 36525.0
        t_lo = nano / (1e9 * 36525.0 * 86400.0)
        t = t_hi + t_lo
        st = (-6.2e-6 * t + 0.093104) * t * t + 67310.54841
        st += 8640184.812866 * t_lo
        st += 3155760000.0 * t_lo
        st += 8640184.812866 * t_hi
        st += 3155760000.0 * t_hi
        out[i] = st * np.pi / 43200.0
    return out if np.ndim(gps) else float(out[0])


# --------------------------------------------------------------------------- response

def polarization_basis(ra, dec, psi, gmst_rad):
    """The wave-frame axes X, Y (Earth-fixed) of LAL's polarization convention.

    e+ = X X - Y Y and ex = X Y + Y X (Anderson, Brady, Creighton & Flanagan
    2001, eqs. B4-B5).
    """
    ra, dec, psi, gmst_rad = np.broadcast_arrays(ra, dec, psi, gmst_rad)
    gha = gmst_rad - ra
    cg, sg = np.cos(gha), np.sin(gha)
    cd, sd = np.cos(dec), np.sin(dec)
    cp, sp = np.cos(psi), np.sin(psi)
    x = np.stack([-cp * sg - sp * cg * sd, -cp * cg + sp * sg * sd, sp * cd], axis=-1)
    y = np.stack([sp * sg - cp * cg * sd, sp * cg + cp * sg * sd, cp * cd], axis=-1)
    return x, y


def antenna_pattern(det: Detector | str, ra, dec, psi, gmst_rad, tensor=None):
    """(F+, Fx) of a detector for a source at (ra, dec) with polarization psi.

    Broadcasts over array arguments. ``tensor`` overrides the detector tensor.
    """
    if isinstance(det, str):
        det = DETECTORS[det]
    d = det.tensor if tensor is None else tensor
    x, y = polarization_basis(np.asarray(ra, float), np.asarray(dec, float),
                              np.asarray(psi, float), np.asarray(gmst_rad, float))
    dx = x @ d.T
    dy = y @ d.T
    fplus = np.sum(x * dx - y * dy, axis=-1)
    fcross = np.sum(x * dy + y * dx, axis=-1)
    return fplus, fcross


def source_direction(ra, dec, gmst_rad):
    """Unit vector from the Earth's centre toward the source, Earth-fixed axes."""
    gha = gmst_rad - np.asarray(ra, float)
    dec = np.asarray(dec, float)
    return np.stack([np.cos(dec) * np.cos(gha), -np.cos(dec) * np.sin(gha), np.sin(dec)], axis=-1)


def time_delay_from_geocenter(det: Detector | str, ra, dec, gmst_rad):
    """Arrival time at the detector minus arrival time at the Earth's centre (s)."""
    if isinstance(det, str):
        det = DETECTORS[det]
    return -(source_direction(ra, dec, gmst_rad) @ det.vertex) / C_SI


def light_travel_time(a: str, b: str) -> float:
    """Straight-line light travel time between two detector vertices (s)."""
    return float(np.linalg.norm(DETECTORS[a].vertex - DETECTORS[b].vertex) / C_SI)


def tensor_overlap(a: str, b: str) -> float:
    """Normalised overlap of two detector tensors, between -1 and +1."""
    da, db = DETECTORS[a].tensor, DETECTORS[b].tensor
    return float(np.sum(da * db) / np.sqrt(np.sum(da * da) * np.sum(db * db)))


def response_amplitude(det, ra, dec, psi, gmst_rad, cos_iota):
    """|F+ (1 + cos^2 i)/2 - i Fx cos i|: the fraction of the face-on, overhead
    amplitude that a detector sees from this binary (the ratio of true to
    "effective" distance)."""
    fp, fc = antenna_pattern(det, ra, dec, psi, gmst_rad)
    return np.hypot(fp * 0.5 * (1.0 + cos_iota ** 2), fc * cos_iota)


def sky_rms_response(det, gmst_rad, n_side=64):
    """RMS of sqrt(F+^2 + Fx^2) over the whole sky (independent of psi).

    For an L-shaped detector this is sqrt(2/5) = 0.632; it is the reference
    against which "Virgo's blind spot" is judged.
    """
    u = (np.arange(n_side) + 0.5) / n_side * 2 - 1
    ra = (np.arange(2 * n_side) + 0.5) / (2 * n_side) * 2 * np.pi
    dec = np.arcsin(u)
    rr, dd = np.meshgrid(ra, dec)
    fp, fc = antenna_pattern(det, rr, dd, 0.0, gmst_rad)
    return float(np.sqrt(np.mean(fp ** 2 + fc ** 2)))
