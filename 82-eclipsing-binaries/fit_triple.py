"""AI Phoenicis, step 3: weigh all three stars.

One model (``triple.py``: three masses, two orbits, gravity) is fitted to five kinds of data at
once:

  eclipses     when each eclipse was seen, 1977-2026
  velocities   of both stars: HARPS (our own measurements), UCLES, CHIRON; CORAVEL's mean of ~1980
  positions    Gaia DR4's 110 passes of 2014-2020, and the Hipparcos position of 1991
  VLTI         star 1 seen beside star 2, twelve times: how the pair's orbit lies on the sky
  tilt         of the pair's orbit in each TESS sector

Zero points, proper motion, parallax and scales enter linearly and are solved exactly inside
every evaluation; 16 numbers are left (``triple.NAMES`` and the node's position angle).
"""

from __future__ import annotations

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numpy as np

import astrometry as ast
import eclipse as ec
import literature as lit
import spectra
import triple as T
import velocities as vel

#: Error floor of our eclipse times (s): trends, windows and stray light move them by this much.
TIME_FLOOR = {1: 2.0, 2: 4.0}
#: Older times come from partial eclipses on single nights. AI Phe fades by 7% per hour, so a
#: 0.3% error in the brightness level shifts such a time by 150 s: far more than their printed
#: 10-40 s. Added in quadrature (s).
OLD_TIME_FLOOR = {"Reipurth 1978": 100.0, "Hrivnak & Milone 1984": 100.0, "ASAS": 150.0,
                  "WASP 200 mm": 150.0, "WASP 85 mm": 150.0}
#: Extra velocity scatter on top of the printed errors (km/s), set so that the residuals agree
#: with the errors.
JITTER = {"HARPS": 0.003, "UCLES": 0.0, "CHIRON": 0.014}
#: Freedom of the velocity zero points (km/s): another instrument's pair velocity against HARPS;
#: star 2 against star 1 (different spectra); HARPS before/after its 2015 fibre change and in its
#: lower-resolution mode (Lo Curto et al. 2015 find 10-20 m/s for such stars).
ZERO_PAIR, ZERO_STARS, ZERO_FIBRE = 0.3, 0.2, 0.015
FIBRE_CHANGE = 2457171.0
EGGS = (2457005.7, 2457006.5)
CORAVEL = dict(t=2444500.0, v=lit.ANDERSEN88["gamma"][0], s=0.05)
INC_FLOOR = 0.004                 # deg, sector-to-sector systematics of the tilt
GAIA_JITTER = 0.030               # mas per transit
FRAME = 0.05                      # mas/yr: Gaia DR4 against the DR3 frame used by the HGCA

NAMES = T.NAMES + ["node1"]
SCALE = dict(T0=5.0, P=2.0, ecosw=2e-5, esinw=1e-4, cosi=5e-5, M1=5e-4, M2=5e-4, m3=0.01, lnP3=0.03,
             se3c=5e-3, se3s=5e-3, T3=0.01, cosi3=0.03, node3=0.03, prec=0.5, node1=0.004)
#: Starting points: the four ways the two orbits can be tilted against each other that explain
#: velocities and eclipse times about equally well.
STARTS = {"backward A": dict(cosi3=0.2, node3=-2.45), "backward B": dict(cosi3=-0.13, node3=2.45),
          "forward A": dict(cosi3=-0.34, node3=0.53), "forward B": dict(cosi3=0.40, node3=-0.52)}
START = dict(T0=0.0, P=300.0, ecosw=-0.0652, esinw=0.1755, cosi=0.02863, M1=1.1943, M2=1.2445, m3=0.42,
             lnP3=np.log(86.0), se3c=-0.395, se3s=0.794, T3=2012.78, cosi3=0.2, node3=-2.45, prec=8.0,
             node1=np.radians(13.13))


def hjd_utc_to_bjd_tdb(hjd) -> np.ndarray:
    """Heliocentric (UTC) to barycentric (TDB) dates for AI Phe."""
    from astropy import units as u
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    iers.conf.auto_max_age = None
    s = cfg.SYSTEMS["AI Phe"]
    star = SkyCoord(s["ra"] * u.deg, s["dec"] * u.deg)
    site = EarthLocation.from_geocentric(0, 0, 0, unit=u.m)
    out = []
    for h in np.atleast_1d(hjd):
        t0 = Time(h, format="jd", scale="utc", location=site)
        jd = t0
        for _ in range(2):
            jd = t0 - jd.light_travel_time(star, "heliocentric")
        out.append((jd.tdb + jd.light_travel_time(star, "barycentric")).jd)
    return np.array(out)


class Data:
    """The observations, whitened, with the linear unknowns prepared."""

    KINDS = ("eclipses", "velocities", "positions", "vlti", "tilt")

    def __init__(self, light_curves: dict, rv: dict, drop: tuple = ()):
        self.drop = drop
        # eclipse times
        ecl = light_curves["subset"]["all"]["eclipses"]
        spread: dict[str, list] = {}
        for name, r in light_curves["variant"].items():
            if name in ("adopted", "SPOC's detrended light curve"):
                continue
            for e in r["eclipses"]:
                spread.setdefault(e["label"], []).append(e["t"])
        t = [e["t"] + cfg.BTJD0 for e in ecl]
        err = [np.sqrt(e["err"] ** 2 + (TIME_FLOOR[e["which"]] / 86400) ** 2
                       + np.mean((np.array(spread[e["label"]]) - e["t"]) ** 2)) for e in ecl]
        old = [] if "old eclipses" in drop else lit.AIPHE_MINIMA
        self.t_ecl = np.concatenate([hjd_utc_to_bjd_tdb([m[0] for m in old]) if old else [], t])
        self.e_ecl = np.concatenate([[np.hypot(m[1], OLD_TIME_FLOOR[m[2]] / 86400) for m in old], err])
        self.which = np.concatenate([np.ones(len(old), int), [e["which"] for e in ecl]]).astype(np.int64)
        self.label = [m[2] for m in old] + [e["label"] for e in ecl]
        self.n_old = len(old)
        # velocities
        self.inst = [k for k in rv if k not in drop]
        self.rv = {k: rv[k] for k in self.inst}
        self.t_rv = np.concatenate([self.rv[k].t for k in self.inst] + [[CORAVEL["t"]]])
        self._velocity_setup()
        # positions
        g = ast.gaia_epochs()
        self.g = g
        self.g_err = np.hypot(g.err, GAIA_JITTER)
        h = ast.hgca()
        self.h = h
        self.vlti = ast.vlti()
        # tilt
        inc = [q for q in light_curves["inclination"] if q["err"] < 0.02]
        self.t_inc = np.array([q["t"] + cfg.BTJD0 for q in inc])
        self.inc = np.array([q["inc"] for q in inc])
        self.e_inc = np.array([np.hypot(q["err"], INC_FLOOR) for q in inc])
        # one list of dates for which the model must return positions
        self.t_hg = ast.jd_of([h["t_hip"][0], h["t_hip"][1], h["t_gaia"][0], h["t_gaia"][1]])
        self.t_state = np.concatenate([self.t_inc, g.t, self.vlti[:, 0], self.t_hg])
        n1, n2, n3 = self.t_inc.size, g.t.size, len(self.vlti)
        self.sl = dict(inc=slice(0, n1), gaia=slice(n1, n1 + n2), vlti=slice(n1 + n2, n1 + n2 + n3),
                       hg=slice(n1 + n2 + n3, n1 + n2 + n3 + 4))

    def _velocity_setup(self) -> None:
        others = [k for k in self.inst if k != "HARPS"]
        self.lin = (["system", "HARPS stars", "HARPS new fibre", "HARPS EGGS"]
                    + [f"{k} {w}" for k in others for w in ("pair", "stars")] + ["CORAVEL"])
        rows, self.white = [], []
        for k in self.inst:
            r, j = self.rv[k], JITTER[k]
            s1, s2 = np.hypot(r.s1, j), np.hypot(r.s2, j)
            rho = r.rho * r.s1 * r.s2 / (s1 * s2)
            a1 = np.zeros((r.n, len(self.lin)))
            a1[:, 0] = 1
            if k == "HARPS":
                a1[:, 2] = r.t > FIBRE_CHANGE
                a1[:, 3] = (r.t > EGGS[0] - 1) & (r.t < EGGS[1] + 1)
                d = 1
            else:
                a1[:, self.lin.index(f"{k} pair")] = 1
                d = self.lin.index(f"{k} stars")
            a2 = a1.copy()
            a1[:, d], a2[:, d] = -0.5, 0.5
            q = np.sqrt(1 - rho ** 2)
            rows += [a1 / s1[:, None], (a2 / s2[:, None] - rho[:, None] * a1 / s1[:, None]) / q[:, None]]
            self.white.append((k, s1, s2, rho, q))
        c = np.zeros((1, len(self.lin)))
        c[0, 0] = c[0, -1] = 1
        rows.append(c / CORAVEL["s"])
        self.n_prior_rv = len(self.lin) - 1
        pr = np.zeros((self.n_prior_rv, len(self.lin)))
        for i, n in enumerate(self.lin[1:]):
            s = ZERO_STARS if n.endswith("stars") else ZERO_FIBRE if n in ("HARPS new fibre", "HARPS EGGS") \
                else ZERO_PAIR
            pr[i, i + 1] = 1 / s
        rows.append(pr)
        self.A_rv = np.vstack(rows)
        self.H_rv = np.linalg.inv(self.A_rv.T @ self.A_rv) @ self.A_rv.T

    def velocity_residuals(self, mod: np.ndarray):
        """Whitened residuals after the best zero points, and the zero points themselves."""
        b, i = [], 0
        for k, s1, s2, rho, q in self.white:
            r = self.rv[k]
            m = mod[i:i + r.n]
            i += r.n
            u1, u2 = (r.v1 - m[:, 0]) / s1, (r.v2 - m[:, 1]) / s2
            b += [u1, (u2 - rho * u1) / q]
        b += [[(CORAVEL["v"] - mod[-1, 0]) / CORAVEL["s"]], np.zeros(self.n_prior_rv)]
        b = np.concatenate(b)
        x = self.H_rv @ b
        return b - self.A_rv @ x, x

    def position_residuals(self, D_E: np.ndarray, D_N: np.ndarray, d_E: np.ndarray, d_N: np.ndarray,
                           hg_E: np.ndarray, hg_N: np.ndarray):
        """Gaia + Hipparcos. Inputs in AU: the pair's centre of mass about that of the system
        (D_*), star 1 from star 2 (d_*), at Gaia's dates; and the former at the HGCA dates.

        Linear unknowns: position, proper motion (mas, mas/yr at 2017.5), parallax, and the
        amplitude kappa of the light centre's 24.6-day wobble (mas per AU of separation)."""
        g, h = self.g, self.h
        t = ast.year(g.t) - ast.T_ASTRO
        A = np.column_stack([g.sin, g.cos, t * g.sin, t * g.cos,
                             g.plx + D_E * g.sin + D_N * g.cos, d_E * g.sin + d_N * g.cos])
        A, b = A / self.g_err[:, None], g.w / self.g_err
        dtE, dtN = h["t_gaia"][0] - h["t_hip"][0], h["t_gaia"][1] - h["t_hip"][1]
        eE, eN = np.hypot(h["hg_err"][0], FRAME), np.hypot(h["hg_err"][1], FRAME)
        B = np.array([[0, 0, 1, 0, (hg_E[2] - hg_E[0]) / dtE, 0], [0, 0, 0, 1, (hg_N[3] - hg_N[1]) / dtN, 0]])
        A = np.vstack([A, B / np.array([[eE], [eN]])])
        b = np.concatenate([b, [h["hg"][0] / eE, h["hg"][1] / eN]])
        N = A.T @ A
        x = np.linalg.solve(N, A.T @ b)
        return b - A @ x, x, N


def to_sky(x, y, node1: float, mirror: bool = True):
    """Model axes (x along the pair's node, y at right angles) to east and north. The VLTI
    positions show star 1 moving clockwise (i > 90 deg), hence the mirrored y axis."""
    s, c, f = np.sin(node1), np.cos(node1), -1.0 if mirror else 1.0
    return x * s + f * y * c, x * c - f * y * s


class Fit:
    """The joint fit. ``use`` picks the kinds of data; ``fixed`` freezes parameters."""

    def __init__(self, data: Data, use: tuple = Data.KINDS, fixed: dict | None = None,
                 prior: dict | None = None, mirror: bool = True, step: float = T.P_REF / 3):
        self.d, self.use, self.mirror, self.step = data, use, mirror, step
        self.fixed, self.prior = dict(fixed or {}), dict(prior or {})
        if not {"positions", "vlti"} & set(use):
            self.fixed.setdefault("node1", START["node1"])
        self.names = [n for n in NAMES if n not in self.fixed]

    def params(self, th) -> dict:
        return {**self.fixed, **dict(zip(self.names, map(float, th)))}

    @staticmethod
    def valid(p: dict) -> bool:
        e3 = p["se3c"] ** 2 + p["se3s"] ** 2
        return (0.0 <= e3 < 0.985 and 0 < p["m3"] < 20 and abs(p["cosi3"]) < 1 and 0 < p["cosi"] < 0.2
                and np.hypot(p["ecosw"], p["esinw"]) < 0.5 and np.log(5) < p["lnP3"] < np.log(5000)
                and 0.5 < p["M1"] < 3 and 0.5 < p["M2"] < 3 and abs(p["node3"]) <= np.pi)

    def parts(self, p: dict, step: float | None = None) -> dict:
        """Whitened residuals of every kind of data, with the linear solutions."""
        d = self.d
        ecl, rv, st = T.simulate(p, d.t_ecl, d.which, d.t_rv, d.t_state, step or self.step)
        rv = rv.copy()
        f1 = p["M2"] / (p["M1"] + p["M2"])
        rv[-1, 0] = (1 - f1) * rv[-1, 0] + f1 * rv[-1, 1]        # CORAVEL: the pair's centre of mass
        out = dict(model=dict(ecl=ecl, rv=rv, state=st))
        out["eclipses"] = (d.t_ecl - ecl) / d.e_ecl
        out["velocities"], out["zero"] = d.velocity_residuals(rv)
        f3 = p["m3"] / (p["M1"] + p["M2"] + p["m3"])
        sky = lambda sl, o: to_sky(st[sl][:, o], st[sl][:, o + 1], p["node1"], self.mirror)
        DE, DN = sky(d.sl["gaia"], 3)
        dE, dN = sky(d.sl["gaia"], 0)
        hE, hN = sky(d.sl["hg"], 3)
        out["positions"], out["astro"], out["astro_N"] = d.position_residuals(
            f3 * DE, f3 * DN, dE, dN, f3 * hE, f3 * hN)
        v = d.vlti
        vE, vN = sky(d.sl["vlti"], 0)
        s, c = np.sin(np.radians(v[:, 3])), np.cos(np.radians(v[:, 3]))
        A = np.concatenate([(vE * s + vN * c) / v[:, 4], (-vE * c + vN * s) / v[:, 5]])
        b = np.concatenate([(v[:, 1] * s + v[:, 2] * c) / v[:, 4], (-v[:, 1] * c + v[:, 2] * s) / v[:, 5]])
        k = A @ b / (A @ A)                                       # mas per AU: the orbital parallax
        out["vlti"], out["vlti_scale"] = b - A * k, (float(k), float((A @ A) ** -0.5))
        el = T.elements(st[d.sl["inc"]], p)
        out["tilt"] = (d.inc - np.degrees(el[:, 0])) / d.e_inc
        out["prior"] = np.array([(p[n] - m) / s for n, (m, s) in self.prior.items()])
        return out

    def size(self) -> int:
        d = self.d
        n = dict(eclipses=d.t_ecl.size, velocities=d.A_rv.shape[0], positions=d.g.t.size + 2,
                 vlti=2 * len(d.vlti), tilt=d.t_inc.size)
        return sum(n[k] for k in self.use) + len(self.prior)

    def residuals(self, th) -> np.ndarray:
        p = self.params(th)
        if not self.valid(p):
            return np.full(self.size(), 1e4)
        q = self.parts(p)
        r = np.concatenate([q[k] for k in self.use] + [q["prior"]])
        return np.where(np.isfinite(r), r, 1e4)

    def chi2(self, p: dict) -> dict:
        q = self.parts(p)
        c = {k: float(q[k] @ q[k]) for k in Data.KINDS}
        c["total"] = sum(c[k] for k in self.use) + float(q["prior"] @ q["prior"])
        return c

    def log_prob(self, th) -> float:
        """Flat priors in the masses of stars 1 and 2, e3, cos i3, the nodes, T3 and log P3;
        flat in log m3."""
        p = self.params(th)
        if not self.valid(p):
            return -np.inf
        r = self.residuals(th)
        lp = -0.5 * float(r @ r) - np.log(p["m3"])
        return lp if np.isfinite(lp) else -np.inf

    def jacobian(self, th) -> np.ndarray:
        """Central differences with steps of a twentieth of each parameter's typical size.
        (Relative steps, SciPy's default, vanish for parameters that start at zero.)"""
        th = np.asarray(th, float)
        cols = []
        for i, n in enumerate(self.names):
            h = 0.05 * SCALE[n]
            a, b = th.copy(), th.copy()
            a[i] += h
            b[i] -= h
            cols.append((self.residuals(a) - self.residuals(b)) / (2 * h))
        return np.column_stack(cols)

    def optimise(self, start: dict, max_nfev: int = 300):
        from scipy.optimize import least_squares

        x0 = np.array([start[n] for n in self.names])
        return least_squares(self.residuals, x0, jac=self.jacobian, x_scale=[SCALE[n] for n in self.names],
                             max_nfev=max_nfev, xtol=1e-12, ftol=1e-10, gtol=1e-10)


def mutual_inclination(p: dict) -> float:
    """Angle between the two orbits' axes (deg); above 90 the third star runs backward."""
    c1, c3 = p["cosi"], p["cosi3"]
    s1, s3 = np.sqrt(1 - c1 ** 2), np.sqrt(1 - c3 ** 2)
    return float(np.degrees(np.arccos(c1 * c3 + s1 * s3 * np.cos(p["node3"]))))


def derived(p: dict) -> dict:
    """Readable quantities from the parameters."""
    e1, w1 = np.hypot(p["ecosw"], p["esinw"]), np.arctan2(p["esinw"], p["ecosw"])
    P1, P3 = T.P_REF + p["P"] * 1e-6, float(np.exp(p["lnP3"]))
    M, Mt = p["M1"] + p["M2"], p["M1"] + p["M2"] + p["m3"]
    a1 = (T.GM * M) ** (1 / 3) * (P1 / (2 * np.pi)) ** (2 / 3)
    a3 = (Mt * P3 ** 2) ** (1 / 3)
    e3 = p["se3c"] ** 2 + p["se3s"] ** 2
    v = 2 * np.pi * a1 / P1 / np.sqrt(1 - e1 ** 2) * np.sqrt(1 - p["cosi"] ** 2) * T.KMS
    return dict(M1=p["M1"], M2=p["M2"], m3=p["m3"], P1=P1, a1_au=a1, a1_rsun=a1 * cfg.AU / cfg.R_SUN, e1=e1,
                omega1=np.degrees(w1) % 360, inc1=np.degrees(np.arccos(p["cosi"])), K1=v * p["M2"] / M,
                K2=v * p["M1"] / M, P3=P3, a3_au=a3, e3=e3, omega3=np.degrees(np.arctan2(p["se3s"], p["se3c"])) % 360,
                T3=p["T3"], inc3=np.degrees(np.arccos(p["cosi3"])), dnode=np.degrees(p["node3"]),
                peri3_au=a3 * (1 - e3), mutual=mutual_inclination(p), prec=p["prec"],
                node1=np.degrees(p["node1"]))


# --- Running it -----------------------------------------------------------------------------

LIGHT_CURVES = cfg.DERIVED_DIR / "aiphe_lightcurves.json"
CHAIN = cfg.DERIVED_DIR / "aiphe_triple_chain.npz"
WITHOUT_SKY = ("eclipses", "velocities", "vlti", "tilt")


def load_data(drop: tuple = (), harps: str = "adopted") -> Data:
    rv = {"HARPS": spectra.load(harps), "UCLES": vel.helminiak_aiphe(), "CHIRON": vel.sybilski_aiphe()}
    return Data(json.loads(LIGHT_CURVES.read_text()), rv, drop)


def _fit_job(job: tuple) -> tuple[str, dict]:
    """One optimisation: (name, start, keyword changes)."""
    name, start, kw = job
    global OLD_TIME_FLOOR, GAIA_JITTER, JITTER
    saved = OLD_TIME_FLOOR, GAIA_JITTER, JITTER
    try:
        if kw.get("printed_old_errors"):
            OLD_TIME_FLOOR = dict.fromkeys(OLD_TIME_FLOOR, 0.0)
        GAIA_JITTER *= kw.get("gaia_factor", 1.0)
        JITTER = {**JITTER, **kw.get("jitter", {})}
        d = load_data(kw.get("drop", ()), kw.get("harps", "adopted"))
        f = Fit(d, use=kw.get("use", Data.KINDS), fixed=kw.get("fixed"), mirror=kw.get("mirror", True))
        r = f.optimise({**START, **start})
        p = f.params(r.x)
        c = f.chi2(p)
        N = r.jac.T @ r.jac
        err = dict(zip(f.names, np.sqrt(np.diag(np.linalg.pinv(N))).tolist()))
        return name, dict(params=p, err=err, chi2=c, derived={k: float(v) for k, v in derived(p).items()})
    finally:
        OLD_TIME_FLOOR, GAIA_JITTER, JITTER = saved


#: One change to the data or the model at a time.
VARIANTS: dict[str, dict] = {
    "adopted": {},
    "without the sky positions": dict(use=WITHOUT_SKY),
    "without any eclipse before TESS": dict(drop=("old eclipses",)),
    "old eclipses with their printed errors": dict(printed_old_errors=True),
    "without CHIRON's velocities": dict(drop=("CHIRON",)),
    "without UCLES's velocities": dict(drop=("UCLES",)),
    "HARPS errors enlarged (+8 m/s)": dict(jitter={"HARPS": 0.0085}),
    "Gaia errors doubled": dict(gaia_factor=3.2),
    "velocities from the blue half": dict(harps="blue half (4400-5200 A)"),
    "velocities from the red half": dict(harps="red half (5200-6260 A)"),
    "velocities from detail of 6-200 km/s": dict(harps="only detail of 6-200 km/s"),
    "velocities from even segments": dict(harps="even segments"),
    "velocities from odd segments": dict(harps="odd segments"),
    "no bulges, only Einstein's precession": dict(fixed=dict(prec=2.11)),
}


def families() -> dict:
    """The four tilts that velocities and eclipses allow, and what each predicts for the sky."""
    jobs = [(f"{n} | predict", s, dict(use=WITHOUT_SKY)) for n, s in STARTS.items()]
    jobs += [(f"{n} | all", s, {}) for n, s in STARTS.items()]
    return _run_jobs(jobs)


def variants(start: dict) -> dict:
    return _run_jobs([(n, start, kw) for n, kw in VARIANTS.items()])


def _run_jobs(jobs: list) -> dict:
    with ProcessPoolExecutor(cfg.N_WORKERS, mp_context=get_context("fork")) as pool:
        return dict(pool.map(_fit_job, jobs))


_FIT: Fit | None = None


def _lp(th) -> float:
    return _FIT.log_prob(th)


def sample(start: dict, walkers: int = 64, steps: int = 5000, burn: int = 1500, thin: int = 20,
           seed: int = 82, verbose: bool = True) -> dict:
    """Posterior by Markov-chain Monte Carlo (emcee, differential-evolution moves)."""
    import emcee

    global _FIT
    _FIT = f = Fit(load_data())
    r = f.optimise({**START, **start})
    cov = np.linalg.inv(r.jac.T @ r.jac)
    rng = np.random.default_rng(seed)
    x0 = rng.multivariate_normal(r.x, cov, size=walkers)
    with get_context("fork").Pool(cfg.N_WORKERS) as pool:
        s = emcee.EnsembleSampler(walkers, r.x.size, _lp, pool=pool,
                                  moves=[(emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)])
        s.random_state = np.random.RandomState(seed).get_state()
        s.run_mcmc(x0, steps, progress=False)
    tau = s.get_autocorr_time(discard=burn, tol=0)
    ch = s.get_chain(discard=burn, thin=thin, flat=True)
    np.savez_compressed(CHAIN, names=f.names, chain=ch, best=r.x, tau=tau)
    if verbose:
        print(f"  chain: {ch.shape[0]} kept samples, autocorrelation {tau.max():.0f} steps "
              f"({(steps - burn) / tau.max():.0f} lengths x {walkers} walkers), "
              f"acceptance {s.acceptance_fraction.mean():.2f}")
    return dict(tau=float(tau.max()), acceptance=float(s.acceptance_fraction.mean()), kept=int(ch.shape[0]))


def posterior() -> tuple[list[str], np.ndarray, dict, list[dict]]:
    z = np.load(CHAIN)
    names = [str(n) for n in z["names"]]
    ps = [dict(zip(names, map(float, row))) for row in z["chain"]]
    return names, z["chain"], dict(zip(names, map(float, z["best"]))), ps


def summary(ps: list[dict]) -> dict:
    """Median and 68% half-width of every readable quantity."""
    q = [derived(p) for p in ps]
    out = {}
    for k in q[0]:
        a = np.array([x[k] for x in q])
        lo, mid, hi = np.percentile(a, [15.865, 50, 84.135])
        out[k] = (float(mid), float((hi - lo) / 2))
    return out


def eclipse_future(p: dict, r1: float, r2: float, years: np.ndarray, step: float = T.P_REF / 3) -> dict:
    """The pair's tilt over the centuries, and how deep the discs overlap at primary eclipse:
    (r1 + r2 - separation on the sky) / (2 r1): 1 or more = total, 0 = no eclipse."""
    st = T.simulate(p, [], np.zeros(0, int), [], ast.jd_of(years), step)[2]
    el = T.elements(st, p)
    e2 = el[:, 1] ** 2 + el[:, 2] ** 2
    rho1 = (1 - e2) / (1 + el[:, 2])                      # star 1 behind: distance in units of a
    rho2 = (1 - e2) / (1 - el[:, 2])
    b1, b2 = np.abs(np.cos(el[:, 0])) * rho1, np.abs(np.cos(el[:, 0])) * rho2
    return dict(inc=np.degrees(el[:, 0]), ecosw=el[:, 1], esinw=el[:, 2], node=np.degrees(el[:, 3]),
                depth1=(r1 + r2 - b1) / (2 * r1), depth2=(r1 + r2 - b2) / (2 * r1), state=st)


def third_star_at(dates: list[str], n: int = 200, seed: int = 4) -> dict:
    """Where the third star stands on these dates (yyyy-mm-dd), seen from the pair: {date: (east,
    north, error east, error north)} in mas. This is the prediction the images are searched with."""
    from astropy.time import Time

    names, chain, best, ps = posterior()
    jd = Time(dates).jd
    out = []
    for p in [ps[i] for i in np.random.default_rng(seed).integers(0, len(ps), n)]:
        s = T.simulate(p, [], np.zeros(0, int), [], jd)[2]
        e, nn = to_sky(s[:, 3], s[:, 4], p["node1"])
        out.append((-e * PARALLAX, -nn * PARALLAX))
    q = np.array(out)
    return {d: (float(np.median(q[:, 0, i])), float(np.median(q[:, 1, i])), float(q[:, 0, i].std()),
                float(q[:, 1, i].std())) for i, d in enumerate(dates)}


PARALLAX = 5.826                            # mas, fitted to Gaia's single measurements
FINE = np.arange(1900.0, 2280.1, 0.25)      # the tilt jumps at every close pass: small steps


def _future_job(job: tuple) -> dict:
    p, r1, r2, years = job
    q = eclipse_future(p, r1, r2, years)
    f = eclipse_future(p, r1, r2, FINE)
    return {**{k: v for k, v in q.items() if k != "state"},
            **{f"fine_{k}": f[k] for k in ("inc", "depth1", "depth2")}}


def _crossing(years: np.ndarray, y: np.ndarray, level: float, forward: bool) -> float:
    """First year (from 2026 on, or going back) at which y falls below ``level``."""
    i0 = int(np.argmin(np.abs(years - 2026.0)))
    idx = range(i0, years.size - 1) if forward else range(i0, 0, -1)
    for i in idx:
        j = i + 1 if forward else i - 1
        if y[i] > level >= y[j]:
            return float(years[i] + (years[j] - years[i]) * (y[i] - level) / (y[i] - y[j]))
    return float("nan")


#: The primary eclipse is total by a hair: (r2 - r1 - b) / 2 r1 = 0.0016. Error of that margin from
#: the scatter between the sectors (fit_aiphe.totality_margin).
MARGIN_ERR = 0.0008


def future(a: dict, n: int = 120, seed: int = 4) -> dict:
    """The third star slowly tips the pair's orbit. When did the eclipses begin, when will they
    end, and where is the third star seen from the pair? Percentiles over the posterior."""
    r1, r2 = a["r1"][0], a["r2"][0]
    names, chain, best, ps = posterior()
    rng = np.random.default_rng(seed)
    years = 2026.0 + np.arange(-16000, 16001, 20.0)
    jobs = [(best, r1, r2, years)]
    jobs += [(ps[i], r1, r2 + 2 * r1 * MARGIN_ERR * rng.normal(), years) for i in rng.integers(0, len(ps), n)]
    with ProcessPoolExecutor(cfg.N_WORKERS, mp_context=get_context("fork")) as pool:
        q = list(pool.map(_future_job, jobs, chunksize=4))
    ev = {}
    for k, (key, level, fwd) in {"first eclipses": ("depth1", 0.0, False),
                                 "last total eclipse": ("fine_depth1", 1.0, True),
                                 "last primary eclipse": ("depth1", 0.0, True),
                                 "last secondary eclipse": ("depth2", 0.0, True)}.items():
        t = FINE if key.startswith("fine") else years
        v = np.array([_crossing(t, x[key], level, fwd) for x in q[1:]])
        ev[k] = [float(x) for x in np.nanpercentile(v, [15.865, 50, 84.135])] + [int(np.isnan(v).sum())]
    # the third star on the sky, relative to the pair's centre of light, mas (east, north)
    when = np.concatenate([np.arange(1970, 2101, 1.0)])
    plx = PARALLAX
    tr = []
    for p in [best] + [ps[i] for i in rng.integers(0, len(ps), 200)]:
        st = T.simulate(p, [], np.zeros(0, int), [], ast.jd_of(when))[2]
        e, nn = to_sky(st[:, 3], st[:, 4], p["node1"])
        tr.append((-e * plx, -nn * plx))
    tr = np.array(tr)
    inc = np.array([T.elements(T.simulate(p, [], np.zeros(0, int), [], ast.jd_of([1980.0, 2026.0]))[2], p)[:, 0]
                    for p in [ps[i] for i in rng.integers(0, len(ps), 200)]])
    d = np.degrees(inc)
    band = np.percentile([x["fine_inc"] for x in q[1:]], [15.865, 50, 84.135], axis=0)
    return dict(fine_years=FINE.tolist(), fine_inc=q[0]["fine_inc"].tolist(), fine_inc_band=band.tolist(),
                fine_depth1=q[0]["fine_depth1"].tolist(), fine_depth2=q[0]["fine_depth2"].tolist(),
                years=years.tolist(), inc=q[0]["inc"].tolist(), depth1=q[0]["depth1"].tolist(),
                depth2=q[0]["depth2"].tolist(), esinw=q[0]["esinw"].tolist(), ecosw=q[0]["ecosw"].tolist(),
                events=ev, inc_1980=[float(d[:, 0].mean()), float(d[:, 0].std())],
                inc_2026=[float(d[:, 1].mean()), float(d[:, 1].std())],
                sky_years=when.tolist(), sky_best=tr[0].tolist(), sky_err=tr[1:].std(axis=0).tolist())


if __name__ == "__main__":
    import time

    t0 = time.time()
    fam = families()
    for n, r in fam.items():
        d, c = r["derived"], r["chi2"]
        print(f"  {n:22s} chi2 {c['total']:7.1f}  sky {c['positions']:7.1f}  m3 {d['m3']:.3f} "
              f"P3 {d['P3']:.1f} mutual tilt {d['mutual']:.1f}", flush=True)
    var = variants(STARTS["backward A"])
    for n, r in var.items():
        d, c = r["derived"], r["chi2"]
        print(f"  {n:40s} chi2 {c['total']:6.1f}  M {d['M1']:.4f} {d['M2']:.4f} m3 {d['m3']:.4f}  P3 {d['P3']:.1f} "
              f"e3 {d['e3']:.4f} T3 {d['T3']:.3f} tilt {d['mutual']:.1f} prec {d['prec']:.2f}", flush=True)
    print(f"  {time.time() - t0:.0f} s")
