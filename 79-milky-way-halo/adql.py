"""ADQL building blocks: Galactic positions and velocities computed *inside* the
Gaia archive, so a sample can be cut on them before it is downloaded.

Distance is 1/parallax in every server-side expression. The cuts made with
them are deliberately looser than the cuts used in the analysis, which are
re-applied locally with better distances; test_physics.py evaluates these
exact strings with numpy and checks them against astropy.

Conventions (as astropy's Galactocentric frame): the Galactic Centre at the
origin, the Sun at x = -R0, rotation towards +y at the Sun. The rotation speed
v_phi is counted positive for prograde (disc-like) motion.
"""

from __future__ import annotations

from config import K_KMS, R0_KPC, V_SUN_KMS, Z_SUN_KPC

#: ICRS -> Galactic rotation matrix (astropy's, to 16 digits; as in H3).
ICRS_TO_GAL = (
    (-0.0548756577125916, -0.8734370519556159, -0.4838350736167155),
    (0.4941094371927268, -0.4448297212232952, 0.7469821839866676),
    (-0.8676661375596576, -0.1980763372730005, 0.4559838136873016),
)


def f(x: float) -> str:
    """A float literal ADQL accepts (numpy 2 would print np.float64(...))."""
    return repr(float(x))


def uvw(p: str = "") -> tuple[str, str, str]:
    """Heliocentric Galactic velocity (U to the Galactic Centre, V along
    rotation, W to the North Galactic Pole), km/s, distance = 1/parallax."""
    ra, de = f"RADIANS({p}ra)", f"RADIANS({p}dec)"
    va, vd = f"({f(K_KMS)}*{p}pmra/{p}parallax)", f"({f(K_KMS)}*{p}pmdec/{p}parallax)"
    rv = f"{p}radial_velocity"
    vx = f"({rv}*COS({de})*COS({ra}) - {va}*SIN({ra}) - {vd}*SIN({de})*COS({ra}))"
    vy = f"({rv}*COS({de})*SIN({ra}) + {va}*COS({ra}) - {vd}*SIN({de})*SIN({ra}))"
    vz = f"({rv}*SIN({de}) + {vd}*COS({de}))"
    return tuple(f"({f(T[0])}*{vx} + {f(T[1])}*{vy} + {f(T[2])}*{vz})" for T in ICRS_TO_GAL)


def galactocentric_velocity(p: str = "") -> tuple[str, str, str]:
    """(v_x, v_y, v_z) in the Galactic rest frame, km/s. The 0.15 deg tilt
    that the Sun's height adds to astropy's frame is ignored here (it moves a
    velocity by < 1 km/s); the analysis uses astropy itself."""
    u, v, w = uvw(p)
    us, vs, ws = V_SUN_KMS
    return f"({u} + {f(us)})", f"({v} + {f(vs)})", f"({w} + {f(ws)})"


def galactocentric_position(p: str = "") -> tuple[str, str, str]:
    """(x, y, z) in kpc, Sun at (-R0, 0, z_sun), distance = 1/parallax."""
    cb, sb = f"COS(RADIANS({p}b))", f"SIN(RADIANS({p}b))"
    cl, sl = f"COS(RADIANS({p}l))", f"SIN(RADIANS({p}l))"
    x = f"({cb}*{cl}/{p}parallax - {f(R0_KPC)})"
    y = f"({cb}*{sl}/{p}parallax)"
    z = f"({sb}/{p}parallax + {f(Z_SUN_KPC)})"
    return x, y, z


def speed_squared(p: str = "") -> str:
    """|v|^2 in the Galactic rest frame, (km/s)^2."""
    vx, vy, vz = galactocentric_velocity(p)
    return f"(POWER({vx}, 2) + POWER({vy}, 2) + POWER({vz}, 2))"


def cylindrical_radius(p: str = "") -> str:
    x, y, _ = galactocentric_position(p)
    return f"SQRT(POWER({x}, 2) + POWER({y}, 2))"


def v_phi(p: str = "") -> str:
    """Rotation speed, km/s, positive for prograde (disc-like) motion:
    v_phi = (y v_x - x v_y) / R."""
    x, y, _ = galactocentric_position(p)
    vx, vy, _ = galactocentric_velocity(p)
    return f"(({y}*{vx} - {x}*{vy}) / {cylindrical_radius(p)})"


def height(p: str = "") -> str:
    """Height above the Galactic midplane, kpc."""
    return galactocentric_position(p)[2]


def horizontal_distance(p: str = "") -> str:
    """Distance from the Sun projected onto the Galactic plane, kpc."""
    return f"(COS(RADIANS({p}b))/{p}parallax)"


def absolute_g(p: str = "") -> str:
    """Absolute G magnitude, no extinction correction (a loose server cut)."""
    return f"({p}phot_g_mean_mag + 5*LOG10({p}parallax) - 10)"
