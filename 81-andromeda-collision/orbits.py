"""The orbit engine: up to five dark-matter haloes pulling on each other, with friction and mergers.

This is a **simulation** (ground rule 1). Its initial conditions are measurements, but its
physics is a model: the haloes are rigid, they lose orbital energy by Chandrasekhar dynamical
friction, and two haloes "merge" the moment their centres come within 20 kpc.

The default settings reproduce Sawala et al. (2025) step for step (their notebook
``galaxies.ipynb``, re-implemented here, not copied):

* units: kpc, km/s and 1e10 Msun, so G = 43007 and the time unit is 1 kpc/(km/s) = 0.9778 Gyr.
  Their code calls this unit "Gyr", so their "10 Gyr" is 9.78 Gyr; ``Physics.t_end`` is in code
  units and ``TRUE_TIME`` integrates a real 10 Gyr;
* gravity between softened point masses (Plummer, epsilon = 20 kpc);
* kick-drift-kick leapfrog, dt = 0.001 code units (0.98 Myr), friction evaluated with the
  half-kicked velocities;
* Chandrasekhar friction on the lighter of each pair, from the heavier halo's NFW density and
  velocity dispersion, inside its r200 only, with ln(Lambda) = ln(r/epsilon_sat) (Jethwa et al.
  2016; it turns negative for r < epsilon_sat), r >= 10 kpc and v >= 5 km/s floors, shared
  between the pair so that momentum is conserved ("proportional");
* a merger replaces two haloes by one at their centre of mass with the summed mass; the survivor
  keeps its scale radius and concentration; the merger check walks a Python list it edits
  while iterating, and we reproduce that order exactly (it decides who merges with whom when
  three haloes meet in one step).

Switches give the physics variants: true time, friction strength, a ln(Lambda) floor, NFW
(extended) gravity instead of softened points, and the cosmological constant's push.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace

import numba as nb
import numpy as np
from numba import njit, prange

import config as cfg

GRAV_PLUMMER, GRAV_NFW = 0, 1
DF_NONE, DF_PROPORTIONAL, DF_HIERARCHICAL = 0, 1, 2
MAXB = 5
PERI_HYSTERESIS = 50.0     # kpc


@dataclass(frozen=True)
class Physics:
    name: str = "sawala"
    G: float = cfg.G_SAWALA
    dt: float = 0.001             # code time units
    t_end: float = 10.0           # code time units (10 = 9.78 Gyr)
    softening: float = 20.0       # kpc (Plummer gravity only)
    merge_r: float = 20.0         # kpc
    df: str = "proportional"      # none | proportional | hierarchical
    df_scale: float = 1.0
    lnl_floor: bool = False       # ln(Lambda) >= 0 instead of allowing anti-friction
    r_clip: float = 10.0          # kpc
    v_clip: float = 5.0           # km/s
    gravity: str = "plummer"      # plummer | nfw
    lam: float = 0.0              # Omega_Lambda H0^2 in (km/s/kpc)^2: the Lambda push
    refresh: bool = False         # recompute forces after a merger (Sawala et al. do not)
    label: str = "Sawala et al. model"

    @property
    def nt(self) -> int:
        return int(np.ceil(self.t_end / self.dt))

    @property
    def t_end_gyr(self) -> float:
        return self.nt * self.dt * cfg.CODE_TIME_GYR

    def key(self) -> tuple:
        k = (self.G, self.dt, self.nt, self.softening, self.merge_r, self.df, self.df_scale,
             self.lnl_floor, self.r_clip, self.v_clip, self.gravity, self.lam)
        return k + ("refresh",) if self.refresh else k      # old cache keys stay valid


SAWALA_PHYSICS = Physics()
#: Everything as Sawala et al., but integrated for a true 10 Gyr and with the exact G.
TRUE_TIME = replace(SAWALA_PHYSICS, name="true_time", t_end=10.0 / cfg.CODE_TIME_GYR,
                    G=cfg.G_TRUE, label="Sawala et al. model, true 10 Gyr")
LAMBDA_COEFF = cfg.OMEGA_L_PLANCK18 * (cfg.H0_PLANCK18 / 1000.0) ** 2   # (km/s/kpc)^2


# --- the kernel ------------------------------------------------------------------------------

@njit(cache=True, inline="always")
def _mu_nfw(x):
    return math.log(1 + x) - x / (1.0 + x)


@njit(cache=True)
def _gravity(pos, mass, n, G, eps2, grav_mode, conc, rs, r200, lam, acc):
    for i in range(n):
        acc[i, 0] = 0.0
        acc[i, 1] = 0.0
        acc[i, 2] = 0.0
    if grav_mode == GRAV_PLUMMER:
        # Softened point masses, summed in the same order as a matrix-vector product.
        for i in range(n):
            ax = 0.0
            ay = 0.0
            az = 0.0
            for j in range(n):
                dx = pos[j, 0] - pos[i, 0]
                dy = pos[j, 1] - pos[i, 1]
                dz = pos[j, 2] - pos[i, 2]
                inv = (dx * dx + dy * dy + dz * dz + eps2) ** (-1.5)
                ax += (G * (dx * inv)) * mass[j]
                ay += (G * (dy * inv)) * mass[j]
                az += (G * (dz * inv)) * mass[j]
            acc[i, 0] = ax
            acc[i, 1] = ay
            acc[i, 2] = az
    else:
        # The lighter halo is a point in the heavier halo's NFW mass profile (truncated at
        # r200); equal and opposite forces conserve momentum.
        for i in range(n):
            for j in range(i + 1, n):
                if mass[i] <= 0.0 or mass[j] <= 0.0:
                    continue
                h = i if mass[i] >= mass[j] else j
                dx = pos[j, 0] - pos[i, 0]
                dy = pos[j, 1] - pos[i, 1]
                dz = pos[j, 2] - pos[i, 2]
                r = math.sqrt(dx * dx + dy * dy + dz * dz)
                if r <= 0.0:
                    continue
                x = r / rs[h]
                menc = mass[h] if r >= r200[h] else mass[h] * _mu_nfw(x) / _mu_nfw(conc[h])
                f = G * menc / (r * r * r)          # times m_other gives the acceleration
                m_i = mass[i]
                m_j = mass[j]
                # acceleration of i towards j uses the enclosed mass, scaled by who is host
                if h == i:
                    acc[j, 0] -= f * dx
                    acc[j, 1] -= f * dy
                    acc[j, 2] -= f * dz
                    acc[i, 0] += f * dx * m_j / m_i
                    acc[i, 1] += f * dy * m_j / m_i
                    acc[i, 2] += f * dz * m_j / m_i
                else:
                    acc[i, 0] += f * dx
                    acc[i, 1] += f * dy
                    acc[i, 2] += f * dz
                    acc[j, 0] -= f * dx * m_i / m_j
                    acc[j, 1] -= f * dy * m_i / m_j
                    acc[j, 2] -= f * dz * m_i / m_j
    if lam != 0.0:
        # The cosmological constant pushes every halo away from the centre of mass.
        mt = 0.0
        cx = 0.0
        cy = 0.0
        cz = 0.0
        for i in range(n):
            if mass[i] > 0.0:
                mt += mass[i]
                cx += mass[i] * pos[i, 0]
                cy += mass[i] * pos[i, 1]
                cz += mass[i] * pos[i, 2]
        cx /= mt
        cy /= mt
        cz /= mt
        for i in range(n):
            acc[i, 0] += lam * (pos[i, 0] - cx)
            acc[i, 1] += lam * (pos[i, 1] - cy)
            acc[i, 2] += lam * (pos[i, 2] - cz)


@njit(cache=True)
def _friction(pos, vel, mass, n, G, conc, rs, r200, vmax, df_mode, df_scale, lnl_floor,
              r_clip, v_clip, fric):
    for i in range(n):
        fric[i, 0] = 0.0
        fric[i, 1] = 0.0
        fric[i, 2] = 0.0
    if df_mode == DF_NONE:
        return
    for i in range(n):            # i: the satellite, slowed down
        for j in range(n):        # j: the host, whose halo does the slowing
            if i == j or not (mass[i] > 0.0 and mass[j] > 0.0 and mass[j] > mass[i]):
                continue
            drx = pos[i, 0] - pos[j, 0]
            dry = pos[i, 1] - pos[j, 1]
            drz = pos[i, 2] - pos[j, 2]
            r = max(r_clip, math.sqrt(drx * drx + dry * dry + drz * drz))
            if not r < r200[j]:
                continue
            dvx = vel[i, 0] - vel[j, 0]
            dvy = vel[i, 1] - vel[j, 1]
            dvz = vel[i, 2] - vel[j, 2]
            v = math.sqrt(dvx * dvx + dvy * dvy + dvz * dvz)
            rho = mass[j] / (4.0 * math.pi * _mu_nfw(conc[j]) * r * (r + rs[j]) * (r + rs[j]))
            x = r / rs[j]
            sig = vmax[j] * 1.4393 * x**0.354 / (1.0 + 1.1756 * x**0.725)
            y = v / (math.sqrt(2.0) * sig)
            integral = math.erf(y) - 2.0 * y / math.sqrt(math.pi) * math.exp(-y * y)
            if rs[i] > 8.0:
                eps_sat = 2.2 * rs[i] - 14
            else:
                eps_sat = 0.45 * rs[i]
            lnl = math.log(r / eps_sat)
            if lnl_floor and lnl < 0.0:
                lnl = 0.0
            fm = 4.0 * math.pi * G**2 * lnl * mass[i] * rho * integral / (max(v, v_clip)) ** 3
            fm *= df_scale
            if df_mode == DF_PROPORTIONAL:
                mij = mass[i] + mass[j]
                fric[i, 0] -= dvx * fm * mass[j] / mij
                fric[i, 1] -= dvy * fm * mass[j] / mij
                fric[i, 2] -= dvz * fm * mass[j] / mij
                fric[j, 0] += dvx * fm * mass[i] / mij
                fric[j, 1] += dvy * fm * mass[i] / mij
                fric[j, 2] += dvz * fm * mass[i] / mij
            else:
                fric[i, 0] -= dvx * fm
                fric[i, 1] -= dvy * fm
                fric[i, 2] -= dvz * fm


@njit(cache=True, inline="always")
def _pair_index(a, b, n):
    # pairs (a < b) enumerated as (0,1), (0,2), ..., (1,2), ...
    return a * n - a * (a + 1) // 2 + (b - a - 1)


@njit(parallel=True, cache=True)
def integrate_many(pos0, vel0, mass0, conc, rs, r200, vmax,
                   G, dt, nt, eps, merge_r, df_mode, df_scale, lnl_floor, r_clip, v_clip,
                   grav_mode, lam, refresh, traj_every, n_traj,
                   rm_step, rm_into, dmin, peri_step, peri_d, pos_end, vel_end, traj):
    S, n = mass0.shape[0], mass0.shape[1]
    npair = n * (n - 1) // 2
    eps2 = eps * eps
    for s in prange(S):
        pos = pos0[s].copy()
        vel = vel0[s].copy()
        mass = mass0[s].copy()
        acc = np.zeros((n, 3))
        fric = np.zeros((n, 3))
        ex = np.arange(n)                       # the 'exists' list
        nex = n
        dcommit = np.full(npair, np.inf)       # min over saved indices 0..k-1
        dlast = np.zeros(npair)                 # distance at saved index k
        done = np.zeros(npair, dtype=np.bool_)
        for a in range(n):
            rm_step[s, a] = -1
            rm_into[s, a] = -1
            for b in range(a + 1, n):
                p = _pair_index(a, b, n)
                dlast[p] = math.sqrt((pos[a, 0] - pos[b, 0]) ** 2 + (pos[a, 1] - pos[b, 1]) ** 2
                                     + (pos[a, 2] - pos[b, 2]) ** 2)
        run_min = dlast[0]                      # closest MW-M31 approach so far
        run_min_step = 0
        peri_step[s] = -1
        peri_d[s] = np.nan
        _gravity(pos, mass, n, G, eps2, grav_mode, conc[s], rs[s], r200[s], lam, acc)
        _friction(pos, vel, mass, n, G, conc[s], rs[s], r200[s], vmax[s], df_mode, df_scale,
                  lnl_floor, r_clip, v_clip, fric)
        # move to the centre-of-mass frame: mean(m v) / mean(m), as numpy computes it
        msum = 0.0
        for a in range(n):
            msum += mass[a]
        for k in range(3):
            pv = 0.0
            for a in range(n):
                pv += mass[a] * vel[a, k]
            vc = (pv / n) / (msum / n)
            for a in range(n):
                vel[a, k] -= vc
        if s < n_traj:
            for a in range(n):
                for k in range(3):
                    traj[s, 0, a, k] = pos[a, k]
        for i in range(nt):
            for a in range(n):
                for k in range(3):
                    vel[a, k] += (acc[a, k] + fric[a, k]) * dt / 2.0
                for k in range(3):
                    pos[a, k] += vel[a, k] * dt
            _gravity(pos, mass, n, G, eps2, grav_mode, conc[s], rs[s], r200[s], lam, acc)
            _friction(pos, vel, mass, n, G, conc[s], rs[s], r200[s], vmax[s], df_mode,
                      df_scale, lnl_floor, r_clip, v_clip, fric)
            for a in range(n):
                for k in range(3):
                    vel[a, k] += (acc[a, k] + fric[a, k]) * dt / 2.0
            # merger check, walking the list as Python's list iterator does while it is edited
            merged = False
            oi = 0
            while oi < nex:
                l = ex[oi]
                oi += 1
                ii = 0
                while ii < nex:
                    m = ex[ii]
                    ii += 1
                    if l > m:
                        dd = math.sqrt((pos[l, 0] - pos[m, 0]) ** 2 + (pos[l, 1] - pos[m, 1]) ** 2
                                       + (pos[l, 2] - pos[m, 2]) ** 2)
                        if dd < merge_r:
                            if mass[l] > mass[m]:
                                remove = m
                                keep = l
                            else:
                                remove = l
                                keep = m
                            q = -1
                            for t in range(nex):
                                if ex[t] == remove:
                                    q = t
                                    break
                            if q >= 0:
                                for t in range(q, nex - 1):
                                    ex[t] = ex[t + 1]
                                nex -= 1
                                mk = mass[keep]
                                mr = mass[remove]
                                for k in range(3):
                                    pos[keep, k] = (mk * pos[keep, k] + mr * pos[remove, k]) / (mk + mr)
                                    vel[keep, k] = (mk * vel[keep, k] + mr * vel[remove, k]) / (mk + mr)
                                mass[keep] = mk + mr
                                mass[remove] = 0.0
                                rm_step[s, remove] = i
                                rm_into[s, remove] = keep
                                merged = True
            if refresh and merged:
                # Sawala et al. keep the forces of the pre-merger configuration for the next
                # half-kick; with the new masses they no longer cancel in pairs, which kicks the
                # remnant (total momentum jumps by m_removed (a_keep - a_removed) dt / 2)
                _gravity(pos, mass, n, G, eps2, grav_mode, conc[s], rs[s], r200[s], lam, acc)
                _friction(pos, vel, mass, n, G, conc[s], rs[s], r200[s], vmax[s], df_mode,
                          df_scale, lnl_floor, r_clip, v_clip, fric)
            # distances at saved index i+1, Sawala et al.'s minimum-distance bookkeeping
            for a in range(n):
                for b in range(a + 1, n):
                    p = _pair_index(a, b, n)
                    if done[p]:
                        continue
                    if rm_step[s, a] == i or rm_step[s, b] == i:
                        done[p] = True          # index i is wiped by the merger
                        dmin[s, p] = dcommit[p]
                        continue
                    if dlast[p] < dcommit[p]:
                        dcommit[p] = dlast[p]
                    dlast[p] = math.sqrt((pos[a, 0] - pos[b, 0]) ** 2 + (pos[a, 1] - pos[b, 1]) ** 2
                                         + (pos[a, 2] - pos[b, 2]) ** 2)
            # first pericentre of the MW (0) and M31 (1): the closest approach before the pair
            # recedes by more than PERI_HYSTERESIS (the LMC makes the Milky Way wobble, which
            # puts small dips into the approach), or the merger if that comes first
            if peri_step[s] < 0:
                if rm_step[s, 0] >= 0 or rm_step[s, 1] >= 0:
                    peri_step[s] = i
                    peri_d[s] = run_min
                else:
                    d01 = dlast[0]
                    if d01 < run_min:
                        run_min = d01
                        run_min_step = i + 1
                    elif d01 > run_min + PERI_HYSTERESIS:
                        peri_step[s] = run_min_step
                        peri_d[s] = run_min
            if s < n_traj and traj_every > 0 and (i + 1) % traj_every == 0:
                f = (i + 1) // traj_every
                for a in range(n):
                    for k in range(3):
                        traj[s, f, a, k] = pos[a, k] if mass[a] > 0.0 else np.nan
        for p in range(npair):
            if not done[p]:
                dmin[s, p] = min(dcommit[p], dlast[p])
        for a in range(n):
            for k in range(3):
                pos_end[s, a, k] = pos[a, k]
                vel_end[s, a, k] = vel[a, k]


def run(pos0, vel0, mass, conc, rs, r200, vmax, physics: Physics = SAWALA_PHYSICS,
        traj_every: int = 0, n_traj: int = 0, threads: int | None = None) -> dict:
    """Integrate S samples of N haloes. Arrays: pos0/vel0 (S, N, 3), the rest (S, N)."""
    nb.set_num_threads(min(threads or cfg.N_THREADS, nb.config.NUMBA_NUM_THREADS))
    pos0 = np.ascontiguousarray(pos0, dtype=np.float64)
    vel0 = np.ascontiguousarray(vel0, dtype=np.float64)
    S, n = mass.shape
    assert n <= MAXB
    npair = n * (n - 1) // 2
    nt = physics.nt
    nframes = (nt // traj_every + 1) if traj_every > 0 else 1
    out = dict(
        rm_step=np.empty((S, n), np.int64), rm_into=np.empty((S, n), np.int64),
        dmin=np.empty((S, npair)), peri_step=np.empty(S, np.int64), peri_d=np.empty(S),
        pos_end=np.empty((S, n, 3)), vel_end=np.empty((S, n, 3)),
        traj=np.full((max(n_traj, 1), nframes, n, 3), np.nan))
    df_mode = {"none": DF_NONE, "proportional": DF_PROPORTIONAL, "hierarchical": DF_HIERARCHICAL}[physics.df]
    grav_mode = {"plummer": GRAV_PLUMMER, "nfw": GRAV_NFW}[physics.gravity]
    integrate_many(pos0, vel0, np.ascontiguousarray(mass, np.float64),
                   np.ascontiguousarray(conc, np.float64), np.ascontiguousarray(rs, np.float64),
                   np.ascontiguousarray(r200, np.float64), np.ascontiguousarray(vmax, np.float64),
                   float(physics.G), float(physics.dt), int(nt), float(physics.softening),
                   float(physics.merge_r), df_mode, float(physics.df_scale), bool(physics.lnl_floor),
                   float(physics.r_clip), float(physics.v_clip), grav_mode, float(physics.lam),
                   bool(physics.refresh), int(traj_every), int(n_traj),
                   out["rm_step"], out["rm_into"], out["dmin"], out["peri_step"], out["peri_d"],
                   out["pos_end"], out["vel_end"], out["traj"])
    if n_traj == 0:
        out["traj"] = None
    out["n"] = n
    out["nt"] = nt
    out["dt"] = physics.dt
    return out


def pair_index(a: int, b: int, n: int) -> int:
    if a > b:
        a, b = b, a
    return a * n - a * (a + 1) // 2 + (b - a - 1)
