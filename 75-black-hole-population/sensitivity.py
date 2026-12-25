"""How far can the detectors see a merger of a given chirp mass? From the injections.

The LVK injection campaigns (``injections.py``) record which simulated
signals the real searches found. Reweighting them to a simple reference
population and binning gives the detection probability as a function of
source-frame chirp mass Mc and luminosity distance d_L, run by run, with no
waveform modelling of our own:

    P_det(cell) ∝ sum_{found in cell} weight * p_ref / p_draw  /  P_ref(cell).

Reference population (only a device for binning; results are per cell):
ln Mc uniform on [MC_LO, MC_HI], q uniform on [Q_LO, 1], uniform in comoving
volume and source-frame time out to z = 3, spin magnitudes uniform on [0, 1]
and isotropic. In the injections' variables (m1, m2, z, spin magnitudes and
angles) its density has the Jacobian d(ln Mc, q)/d(m1, m2) = 1 / m1^2.

The real-injection campaigns (O3, O4) placed signals only while at least one
detector was taking data; the O1-O2 estimates are semi-analytic and treat
both detectors as on. Dividing a run's raw estimate by the same estimate for
loud, nearby binaries (Mc 8-40 Msun closer than a quarter of the run's own
horizon, found 93-100% of the time) gives the *relative* detection
probability, whose 50% contour is the run's "horizon" for a randomly
oriented source.

That horizon averages over whichever detectors happened to be on. Both LIGO
detectors were taking data together for 58% of O3a but only 53% of O4a and
38% of O4b, and a lone detector (or one LIGO detector with Virgo) reaches
much less far. With ``network="HL"`` only injections made while both LIGO
detectors had data are used (GWOSC segment lists), which gives the reach of
the full network and shows O4's real gain in sensitivity.

Summed over all runs with the campaign's total duration, the same estimator
gives the sensitive volume-time VT(Mc) of the whole catalogue, the honest
version of the textbook 1/V_max weighting V ∝ Mc^(5/2).
"""

from __future__ import annotations

import json
import math

import numpy as np

import config as cfg
import injections
from cosmology import PLANCK15

MC_LO, MC_HI = 4.2, 150.0      # source-frame chirp mass range of the reference population
Q_LO = 0.4                     # with q >= 0.4 and Mc >= 4.2, m2 >= 3 Msun automatically
Z_REF = 3.0
REF_FRACTION = 0.25            # loud reference: closer than this share of a run's 50% horizon
RUN_NAMES = list(cfg.RUNS)     # O1, O2, O3a, O3b, O4a, O4b


def chirp_mass(m1, m2):
    return (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2


# ---------------------------------------------------------------------------
# Which detectors were on (GWOSC "data present" segments)
# ---------------------------------------------------------------------------

BITS = {"H1": 1, "L1": 2, "V1": 4}


def _segments(run: str, ifo: str) -> np.ndarray:
    path = cfg.SEGMENT_DIR / f"{run}_{ifo}_DATA.json"
    if not path.exists():
        raise FileNotFoundError(f"{path.name} missing: run  python fetch_data.py --only segments")
    seg = np.asarray(json.loads(path.read_text())["segments"], dtype=float).reshape(-1, 2)
    return seg[np.argsort(seg[:, 0])]


def _inside(seg: np.ndarray, t: np.ndarray) -> np.ndarray:
    i = np.searchsorted(seg[:, 0], t, side="right") - 1
    out = np.zeros(t.shape, bool)
    ok = i >= 0
    out[ok] = t[ok] < seg[i[ok], 1]
    return out


def network_label(code: int) -> str:
    if code < 0:
        return "semi-analytic"
    names = "".join(n[0] for n, b in BITS.items() if code & b)
    return names or "none"


def network_bits(t: np.ndarray, run: np.ndarray) -> np.ndarray:
    """Detectors with data at each time: H1 = 1, L1 = 2, V1 = 4, summed.

    -1 for runs without segment lists here (O1, O2), whose sensitivity
    estimates are semi-analytic and assume the detectors were on."""
    out = np.full(t.shape, -1, dtype=np.int8)
    for k, name in enumerate(RUN_NAMES):
        if name not in cfg.SEGMENT_DATASETS:
            continue
        s = run == k
        code = np.zeros(int(s.sum()), dtype=np.int8)
        for ifo in cfg.SEGMENT_DATASETS[name][3]:
            code |= np.where(_inside(_segments(name, ifo), t[s]), BITS[ifo], 0).astype(np.int8)
        out[s] = code
    return out


def combination_days(segs: dict, start: float, end: float) -> dict:
    """Days in [start, end] with each combination of detectors on, from their segment lists."""
    edges = np.unique(np.concatenate([np.array([start, end], float)]
                                     + [np.asarray(s, float).ravel() for s in segs.values()]))
    edges = edges[(edges >= start) & (edges <= end)]
    mid, dur = 0.5 * (edges[1:] + edges[:-1]), np.diff(edges)
    code = np.zeros(mid.shape, int)
    for ifo, s in segs.items():
        code |= np.where(_inside(np.asarray(s, float).reshape(-1, 2), mid), BITS[ifo], 0)
    return {network_label(c): float(dur[code == c].sum() / 86400) for c in np.unique(code)}


def network_durations(name: str) -> dict:
    """Days with each combination of detectors taking data, over a run's GWOSC dataset."""
    _, start, end, ifos = cfg.SEGMENT_DATASETS[name]
    days = combination_days({ifo: _segments(name, ifo) for ifo in ifos}, start, end)
    both = sum(v for k, v in days.items() if "H" in k and "L" in k)
    single = {ifo: float(sum(v for k, v in days.items() if ifo[0] in k)) for ifo in ifos}
    return {"run_days": float((end - start) / 86400), "days": days, "detector_days": single,
            "both_ligo_days": both, "both_ligo_fraction": both / ((end - start) / 86400)}


def _zref_norm() -> tuple[np.ndarray, np.ndarray, float]:
    z = np.linspace(0, Z_REF, 30001)
    f = PLANCK15.dvc_dz(z) * 1e-9 / (1 + z)                 # Gpc^3 per unit z
    return z, f, float(np.trapezoid(f, z))


def reference_weights(inj: dict) -> tuple[np.ndarray, np.ndarray]:
    """weight * p_ref / p_draw for every found injection (0 outside the reference region)."""
    m1, m2, z = inj["m1"], inj["m2"], inj["z"]
    mc = chirp_mass(m1, m2)
    q = m2 / m1
    inside = (mc >= MC_LO) & (mc < MC_HI) & (q >= Q_LO) & (z <= Z_REF)
    _, _, zn = _zref_norm()
    ln_pref = (-2.0 * np.log(m1) - math.log(math.log(MC_HI / MC_LO) * (1 - Q_LO))
               + inj["ln_dvdz"] - np.log1p(z) - math.log(zn)
               + inj["ln_jac"] + np.log(m1) - 2.0 * math.log(2.0))
    # (ln_jac = -ln m1 + ln sin t1 + ln sin t2 - 2 ln 2 pi; spin magnitudes have density 1)
    w = np.where(inside, np.exp(inj["ln_weight"] - inj["lnpdraw"] + ln_pref), 0.0)
    return w, mc


def _p_ref_dl_bins(dl_edges: np.ndarray) -> np.ndarray:
    z, f, zn = _zref_norm()
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(z))]) / zn
    ze = PLANCK15.z_at_dl(dl_edges)
    return np.diff(np.interp(ze, z, cdf))


def pdet_grid(catalog: str = "GWTC-5.0", n_mc: int = 24, n_dl: int = 40,
              dl_max: float = 12000.0, network: str | None = None) -> dict:
    """Relative detection probability per run on a (Mc, d_L) grid, plus VT(Mc).

    ``network="HL"`` keeps, for the per-run detection probabilities, only the
    injections made while both LIGO detectors had data (O1-O2: all of them).
    VT(Mc) always uses every injection."""
    inj = injections.load(catalog)
    w, mc = reference_weights(inj)
    if network is None:
        net_ok = np.ones(w.shape, bool)
    elif network == "HL":
        code = network_bits(inj["t"], inj["run"])
        net_ok = (code < 0) | ((code & 3) == 3)
    else:
        raise ValueError(f"unknown network {network!r}")
    n_gen = inj["total_generated"]
    mc_edges = np.geomspace(MC_LO, MC_HI, n_mc + 1)
    dl_edges = np.concatenate([[0.0], np.geomspace(50.0, dl_max, n_dl)])
    p_mc = np.diff(np.log(mc_edges)) / math.log(MC_HI / MC_LO)
    p_dl = _p_ref_dl_bins(dl_edges)
    p_cell = np.outer(p_mc, p_dl)
    out = {"mc_edges": mc_edges, "dl_edges": dl_edges, "runs": {}}
    imc = np.digitize(mc, mc_edges) - 1
    idl = np.digitize(inj["dl"], dl_edges) - 1
    ok = (w > 0) & (imc >= 0) & (imc < n_mc) & (idl >= 0) & (idl < dl_edges.size - 1)
    for k, run in enumerate(RUN_NAMES):
        sel = ok & net_ok & (inj["run"] == k)
        if not sel.any():
            continue
        s = np.zeros((n_mc, dl_edges.size - 1))
        s2 = np.zeros_like(s)
        cnt = np.zeros_like(s)
        np.add.at(s, (imc[sel], idl[sel]), w[sel])
        np.add.at(s2, (imc[sel], idl[sel]), w[sel] ** 2)
        np.add.at(cnt, (imc[sel], idl[sel]), 1)
        raw = s / n_gen / p_cell
        # Loud reference: Mc 8-40 Msun and closer than REF_FRACTION of the run's own
        # 50% horizon (iterated from "within 200 Mpc"), where its detection
        # probability has levelled off. Scaling with each run's reach keeps the
        # reference loud for O1 and gives later runs 10-30 times more injections
        # than a fixed distance would (the weights are heavy-tailed).
        loud = (mc_edges[:-1] >= 8) & (mc_edges[1:] <= 40)
        near = np.broadcast_to(dl_edges[1:] <= 200.0, raw.shape)
        for _ in range(6):
            sl = loud[:, None] & near
            c_r = s[sl].sum() / n_gen / p_cell[sl].sum()
            h = horizon({"runs": {run: {"p_rel": raw / c_r, "n_found": cnt}},
                         "dl_edges": dl_edges}, run)
            new = dl_edges[1:][None, :] <= REF_FRACTION * np.nan_to_num(h, nan=0.0)[:, None]
            if not (loud[:, None] & new).any() or np.array_equal(new, near):
                break
            near = new
        sl = loud[:, None] & near
        c_r = s[sl].sum() / n_gen / p_cell[sl].sum()
        out["runs"][run] = {"p_rel": raw / c_r, "n_found": cnt, "loud_fraction": float(c_r),
                            "ref_n_eff": float(s[sl].sum() ** 2 / s2[sl].sum()),
                            "rel_err": np.sqrt(s2) / np.where(s > 0, s, np.nan)}
    # catalogue VT(Mc): all runs, absolute (Gpc^3 yr)
    _, _, zn = _zref_norm()
    s_mc = np.zeros(n_mc)
    s2_mc = np.zeros(n_mc)
    np.add.at(s_mc, imc[ok], w[ok])
    np.add.at(s2_mc, imc[ok], w[ok] ** 2)
    e_pdet = s_mc / n_gen / p_mc
    out["vt"] = inj["total_analysis_time_yr"] * zn * e_pdet
    out["vt_rel_err"] = np.sqrt(s2_mc) / s_mc
    out["mc_mid"] = np.sqrt(mc_edges[1:] * mc_edges[:-1])
    out["loud_fraction"] = {r: v["loud_fraction"] for r, v in out["runs"].items()}
    out["ref_n_eff"] = {r: v["ref_n_eff"] for r, v in out["runs"].items()}
    out["z_ref_volume_gpc3"] = zn
    out["analysis_time_yr"] = inj["total_analysis_time_yr"]
    return out


def horizon(grid: dict, run: str, level: float = 0.5, min_found: int = 20) -> np.ndarray:
    """d_L (Mpc) where a run's relative detection probability falls to ``level``, per Mc bin."""
    r = grid["runs"][run]
    p, cnt = r["p_rel"], r["n_found"]
    dmid = 0.5 * (grid["dl_edges"][1:] + grid["dl_edges"][:-1])
    out = np.full(p.shape[0], np.nan)
    for i in range(p.shape[0]):
        if cnt[i].sum() < 10 * min_found:
            continue
        # smooth the noisy profile a little, then find the last crossing
        prof = np.convolve(np.nan_to_num(p[i]), np.ones(3) / 3, mode="same")
        above = np.where(prof >= level)[0]
        if above.size == 0 or above[-1] + 1 >= prof.size:
            continue
        j = above[-1]
        x0, x1 = math.log(dmid[j]), math.log(dmid[j + 1])
        y0, y1 = prof[j], prof[j + 1]
        out[i] = math.exp(x0 + (level - y0) * (x1 - x0) / (y1 - y0)) if y1 != y0 else dmid[j]
    return out


def vt_interp(grid: dict):
    """A function Mc -> VT(Mc) (log-log interpolation; clipped to the grid's range)."""
    lx = np.log(grid["mc_mid"])
    ly = np.log(grid["vt"])

    def f(mc):
        return np.exp(np.interp(np.log(np.clip(mc, grid["mc_mid"][0], grid["mc_mid"][-1])),
                                lx, ly))
    return f


# ---------------------------------------------------------------------------
# What VT would be if only the inspiral counted
# ---------------------------------------------------------------------------
#
# A detector responds to the redshifted chirp mass, so the signal-to-noise ratio of
# an inspiral goes as [(1 + z) Mc]^(5/6) / d_L and the chance of finding a randomly
# oriented binary depends on a single number,
#
#     x = d_L / [(1 + z) Mc]^(5/6).
#
# p(x) is measured from the injections of light binaries, whose signal is nearly all
# inspiral, with all runs and detector networks together in the proportions they
# really had. Applied to every chirp mass it gives the VT(Mc) of the same detectors
# in the same expanding universe if heavy binaries, too, were heard by their inspiral.
# The textbook Mc^(5/2) is its nearby (Euclidean) limit; the measured VT falls below it
# where the merger leaves the detectors' band.

LAW_FIT_MC = (5.0, 20.0)       # chirp masses whose injections define p(x)
LAW_FIT_MC_HORIZON = 15.0      # horizons below this chirp mass fix the law drawn in figure 4


def _law_grid(z_max: float = Z_REF, n: int = 20001) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Redshifts (fine towards 0), d_L, and the integral of dVc/dz / (1 + z) up to each (Gpc^3)."""
    z = np.concatenate([[0.0], np.geomspace(1e-6, z_max, n - 1)])
    f = PLANCK15.dvc_dz(z) * 1e-9 / (1 + z)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(z))])
    return z, PLANCK15.luminosity_distance(z), cum


def law_volumes(x_edges: np.ndarray, mc, z_max: float = Z_REF) -> np.ndarray:
    """Gpc^3 (comoving, per unit source-frame time) within each bin of x, for each chirp mass."""
    z, dl, cum = _law_grid(z_max)
    out = []
    for m in np.atleast_1d(mc):
        x = dl / ((1 + z) * m) ** (5 / 6)          # grows with z: (1 + z)^(1/6) d_C
        out.append(np.diff(np.interp(x_edges, x, cum)))
    return np.array(out)


def law_distance(x: float, mc, z_max: float = 10.0) -> np.ndarray:
    """The d_L (Mpc) at which binaries of chirp mass ``mc`` have this x (equally loud inspirals)."""
    z, dl, _ = _law_grid(z_max)
    return np.array([np.interp(x, dl / ((1 + z) * m) ** (5 / 6), dl) for m in np.atleast_1d(mc)])


def measured_px(catalog: str = "GWTC-5.0", mc_fit: tuple = LAW_FIT_MC,
                n_bins: int = 60) -> tuple[np.ndarray, np.ndarray]:
    """(edges, p): the detection probability of light binaries against x, averaged over the
    whole campaign (all runs and networks), from the injections."""
    inj = injections.load(catalog)
    w, mc = reference_weights(inj)
    lo, hi = mc_fit
    sel = (w > 0) & (mc >= lo) & (mc < hi)
    x = inj["dl"] / ((1 + inj["z"]) * mc) ** (5 / 6)
    edges = np.concatenate([[0.0], np.geomspace(5.0, 1.0001 * x[sel].max(), n_bins)])
    found = np.histogram(x[sel], edges, weights=w[sel])[0] / inj["total_generated"]
    # share of the reference population (ln Mc uniform) in each bin of x
    nodes = np.exp(np.linspace(math.log(lo), math.log(hi), 121))
    nodes = np.sqrt(nodes[1:] * nodes[:-1])
    share = law_volumes(edges, nodes).mean(axis=0) * math.log(hi / lo) / math.log(MC_HI / MC_LO)
    return edges, found / (share / _zref_norm()[2])


def inspiral_vt(mc, catalog: str = "GWTC-5.0") -> np.ndarray:
    """VT(Mc) in Gpc^3 yr if the inspiral law held at every chirp mass."""
    edges, p = measured_px(catalog)
    return injections.load(catalog)["total_analysis_time_yr"] * law_volumes(edges, mc) @ p


def vt_evolving(catalog: str, kappa: float, z_ref: float = 0.2, z_max: float = cfg.Z_MAX,
                n_mc: int = 24) -> tuple[np.ndarray, np.ndarray]:
    """(Mc, VT) with the merger rate growing as (1 + z)^kappa: VT such that N = R(z_ref) VT.

    ``kappa = 0`` is the plain VT, which turns a count into the rate averaged over the
    volume in which such binaries are heard."""
    inj = injections.load(catalog)
    w, mc = reference_weights(inj)
    edges = np.geomspace(MC_LO, MC_HI, n_mc + 1)
    ok = (w > 0) & (inj["z"] <= z_max)
    grow = ((1 + inj["z"][ok]) / (1 + z_ref)) ** kappa
    s = np.histogram(mc[ok], edges, weights=w[ok] * grow)[0]
    p_mc = np.diff(np.log(edges)) / math.log(MC_HI / MC_LO)
    vt = inj["total_analysis_time_yr"] * _zref_norm()[2] * s / inj["total_generated"] / p_mc
    return np.sqrt(edges[1:] * edges[:-1]), vt


if __name__ == "__main__":
    g = pdet_grid()
    for run in g["runs"]:
        h = horizon(g, run)
        print(run, f"loud fraction {g['loud_fraction'][run]:.3f}",
              " ".join(f"{m:.0f}:{d:.0f}" for m, d in zip(g["mc_mid"][::3], h[::3])))
    print("VT(Mc) Gpc^3 yr:", " ".join(f"{m:.0f}:{v:.2f}" for m, v in zip(g["mc_mid"][::3],
                                                                          g["vt"][::3])))
