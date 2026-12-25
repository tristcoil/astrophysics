"""Assemble the per-sample arrays the hierarchical likelihood needs.

For each event's posterior samples the population density must be divided
by the prior the LVK used to draw them. That PE prior, written in the
variables of the population model (source-frame m1, q = m2/m1, z), is

    pi_PE(m1, q, z) ∝ (1 + z)^2 m1 x dVc/dz / (1 + z)

* (1 + z)^2 m1: the Jacobian from detector-frame component masses (in which
  the prior is uniform) to source-frame m1 and q;
* dVc/dz / (1 + z): uniform in comoving volume and source-frame time;

with spin magnitudes uniform on [0, 0.99] and isotropic directions (constants
here). The population's redshift density is dVc/dz (1 + z)^(kappa - 1) / Z,
so per sample

    ln(p_pop / pi_PE) = log_p_pop(...)  [kappa ln(1+z) - ln Z included]
                        - 2 ln(1 + z) - ln m1 + ln dVc/dz_pop - ln dVc/dz_PE.

The last two differ only for O4, whose PE used LALSuite's Planck 2015
(H0 = 67.90) while the population model, like the LVK's, uses astropy's
(H0 = 67.74): a 0.7% effect, kept for exactness.

For the injections the draw density is in (m1, m2, z, spin magnitudes,
polar and azimuthal angles), so

    ln(weight p_pop / p_draw) = log_p_pop(...) + ln weight - ln p_draw
                                - ln m1 + ln sin t1 + ln sin t2 - 2 ln(2 pi)
                                + ln dVc/dz - ln(1 + z).
"""

from __future__ import annotations

import hashlib
import json

import numpy as np

import config as cfg
import events as ev_mod
import injections
import pe_samples
from cosmology import PLANCK15, FlatLCDM
from population import HierarchicalLikelihood, Samples, ZGrid

#: The population's redshift range (config.Z_MAX = 1.9, the LVK's choice).
Z_MAX = cfg.Z_MAX

PLANCK15_LAL = FlatLCDM(cfg.H0_PLANCK15_LAL, cfg.OM0_PLANCK15_LAL)
PE_COSMOLOGY = {"GWTC-2.1": PLANCK15, "GWTC-3": PLANCK15,
                "GWTC-4.1": PLANCK15_LAL, "GWTC-5.0": PLANCK15_LAL}


def pe_arrays(names: list[str], n_per_event: int = cfg.N_PE_PER_EVENT,
              seed: int = cfg.RNG_SEED, cache: bool = True) -> dict:
    """Concatenated posterior samples of ``names`` (at most n_per_event each).

    ``cache=False`` neither reads nor writes data/cache (for one-off redraws)."""
    # the key covers the samples' content too, so re-extracting an event invalidates it
    content = "|".join(f"{n}:{pe_samples.load_meta(n)['samples_md5']}" for n in names)
    key = hashlib.md5((content + f"|{n_per_event}|{seed}|{Z_MAX}").encode()).hexdigest()[:10]
    path = cfg.CACHE_DIR / f"pe_arrays_{key}.npz"
    if cache and path.exists():
        with np.load(path, allow_pickle=False) as z:
            out = {k: z[k] for k in z.files}
        out["names"] = list(out["names"])
        return out
    rng = np.random.default_rng(seed)
    parts = {k: [] for k in ("m1", "q", "z", "a1", "a2", "ct1", "ct2", "base")}
    offsets, n_total, labels, catalogs = [0], [], [], []
    for name in names:
        d = pe_samples.load_event(name)
        meta = pe_samples.load_meta(name)
        n = d["mass_1_source"].size
        idx = np.sort(rng.choice(n, n_per_event, replace=False)) if n > n_per_event \
            else np.arange(n)
        m1 = d["mass_1_source"][idx]
        q = d["mass_ratio"][idx]
        z = d["redshift"][idx]
        cosmo = PE_COSMOLOGY[meta["catalog"]]
        with np.errstate(divide="ignore"):
            base = (-2.0 * np.log1p(z) - np.log(m1)
                    + np.log(PLANCK15.dvc_dz(z)) - np.log(cosmo.dvc_dz(z)))
        base[(z > Z_MAX) | ~np.isfinite(base)] = -np.inf
        for k, v in (("m1", m1), ("q", q), ("z", z), ("a1", d["a_1"][idx]),
                     ("a2", d["a_2"][idx]), ("ct1", d["cos_tilt_1"][idx]),
                     ("ct2", d["cos_tilt_2"][idx]), ("base", base)):
            parts[k].append(np.asarray(v, float))
        offsets.append(offsets[-1] + idx.size)
        n_total.append(n)
        labels.append(meta["label"])
        catalogs.append(meta["catalog"])
    out = {k: np.concatenate(v) for k, v in parts.items()}
    out.update(offsets=np.array(offsets), n_total=np.array(n_total), names=np.array(names),
               labels=np.array(labels), catalogs=np.array(catalogs))
    if cache:
        np.savez(path, **out)
    out["names"] = list(names)
    return out


def pe_samples_object(pe: dict) -> Samples:
    return Samples(offsets=pe["offsets"], m1=pe["m1"], lnm1=np.log(pe["m1"]), q=pe["q"],
                   lnq=np.log(pe["q"]), a1=pe["a1"], a2=pe["a2"], ct1=pe["ct1"], ct2=pe["ct2"],
                   l1z=np.log1p(pe["z"]), base=pe["base"])


def injection_samples_object(inj: dict) -> Samples:
    l1z = np.log1p(inj["z"])
    base = inj["ln_weight"] - inj["lnpdraw"] + inj["ln_jac"] + inj["ln_dvdz"] - l1z
    return Samples(m1=inj["m1"], lnm1=np.log(inj["m1"]), q=inj["q"], lnq=np.log(inj["q"]),
                   a1=inj["a1"], a2=inj["a2"], ct1=inj["ct1"], ct2=inj["ct2"], l1z=l1z,
                   base=base)


def build(catalog: str = "GWTC-5.0", n_per_event: int = cfg.N_PE_PER_EVENT,
          max_variance: float = 1.0) -> tuple[HierarchicalLikelihood, dict]:
    """The likelihood of one catalogue's BBH population, plus bookkeeping."""
    names, report = ev_mod.bbh_events(catalog)
    pe = pe_arrays(names, n_per_event)
    inj = injections.load(catalog)
    like = HierarchicalLikelihood(pe_samples_object(pe), injection_samples_object(inj),
                                  inj["total_generated"], ZGrid(Z_MAX),
                                  inj["total_analysis_time_yr"], max_variance=max_variance)
    info = {"catalog": catalog, "events": names, "selection": report,
            "labels": list(pe["labels"]), "pe_catalogs": list(pe["catalogs"]),
            "n_samples_used": np.diff(pe["offsets"]).tolist(),
            "n_samples_total": pe["n_total"].tolist(),
            "n_injections_found_bbh": int(inj["n_found_bbh"]),
            "total_generated": inj["total_generated"],
            "analysis_time_yr": inj["total_analysis_time_yr"], "z_max": Z_MAX}
    return like, info


if __name__ == "__main__":
    import sys
    import time

    cat = sys.argv[1] if len(sys.argv) > 1 else "GWTC-5.0"
    t0 = time.time()
    like, info = build(cat)
    print(f"{cat}: {like.n_events} events, {like.pe.n} PE samples, {like.inj.n} found injections "
          f"({time.time() - t0:.1f} s)")
    print(json.dumps(info["selection"], indent=1))
