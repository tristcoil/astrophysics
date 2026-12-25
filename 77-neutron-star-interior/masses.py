"""The heaviest pulsars: radio-timing masses and what they demand of the EOS.

A pulsar in a binary with a white dwarf delays its own radio pulses when they
pass close to the companion (the Shapiro delay). In nearly edge-on orbits this
measures both masses to a few per cent, independently of any neutron-star
physics. Every EOS must support the heaviest such star: its maximum
non-rotating mass M_TOV has to exceed the measured mass.

The likelihood of an EOS from one measured mass with posterior p(M) is the
probability that the pulsar is lighter than M_TOV,

    L = integral_0^M_TOV p(M) dM,

which is what one gets for a population of neutron-star masses uniform over a
fixed range. A stricter variant assumes masses uniform between 1 Msun and
M_TOV: then each star also pays a factor 1/(M_TOV - 1), which penalises very
stiff EOSs that would predict many stars heavier than any yet seen.
"""

from __future__ import annotations

import pickle
import zipfile

import numpy as np
from scipy.special import ndtr

import config as cfg

#: Published masses (Msun, 68% errors). ``use``: which scenarios include them.
RADIO_MASSES = {
    "J0740_fonseca21": dict(psr="J0740+6620", m=2.08, sig=0.07, ref="Fonseca+2021, ApJL 915, L12",
                            note="model-averaged grid PDF used; already inside the NICER posteriors"),
    "J0348_antoniadis13": dict(psr="J0348+0432", m=2.01, sig=0.04,
                               ref="Antoniadis+2013, Science 340, 1233232"),
    "J0348_saffer25": dict(psr="J0348+0432", m=1.806, sig=0.037, ref="Saffer+2025, ApJL 983, L20",
                           note="proposed ~10% downward revision, not yet confirmed"),
    "J1614_agazie23": dict(psr="J1614-2230", m=1.937, sig=0.014,
                           ref="Agazie+2023 (NANOGrav 15-yr), ApJL 951, L9"),
    "J0952_romani22": dict(psr="J0952-0607", m=2.35, sig=0.17, ref="Romani+2022, ApJL 934, L17",
                           note="black widow, optical light-curve modelling: not used in the baseline"),
}

#: The lightest neutron stars in the 'normalised population' variant.
M_POP_MIN = 1.0

FONSECA_NPZ = cfg.RAW_DIR / "masses" / "fonseca2021" / "gridPDFs.J0740+6620.ModelAveraged.npz"


class _NumpyOnlyUnpickler(pickle.Unpickler):
    """Unpickle numpy arrays and nothing else.

    The Fonseca et al. grid file stores a dict of arrays as a pickled object
    array. Loading it with allow_pickle=True would let the file run any code;
    this unpickler resolves only the four numpy constructors that the file
    references (checked with pickletools) and refuses everything else."""

    ALLOWED = {
        ("numpy", "dtype"): np.dtype,
        ("numpy", "ndarray"): np.ndarray,
        ("numpy.core.multiarray", "_reconstruct"): np._core.multiarray._reconstruct,
        ("numpy._core.multiarray", "_reconstruct"): np._core.multiarray._reconstruct,
        ("numpy.core.multiarray", "scalar"): np._core.multiarray.scalar,
        ("numpy._core.multiarray", "scalar"): np._core.multiarray.scalar,
    }

    def find_class(self, module, name):
        try:
            return self.ALLOWED[(module, name)]
        except KeyError:
            raise pickle.UnpicklingError(f"refusing to load {module}.{name}") from None


def fonseca_j0740() -> dict:
    """Pulsar-mass grid and PDF of PSR J0740+6620 (Fonseca et al. 2021)."""
    with zipfile.ZipFile(FONSECA_NPZ) as z:
        raw = z.read("grid_PDF_data.npy")
    major = raw[6]
    hlen = int.from_bytes(raw[8:10] if major == 1 else raw[8:12], "little")
    start = 10 if major == 1 else 12
    import io
    obj = _NumpyOnlyUnpickler(io.BytesIO(raw[start + hlen:])).load()
    d = obj.item() if isinstance(obj, np.ndarray) else obj
    m = np.asarray(d["M1"], dtype=float)
    pdf = np.asarray(d["pdf_M1"], dtype=float)
    pdf = pdf / np.trapezoid(pdf, m)
    return dict(m=m, pdf=pdf, credible=np.asarray(d["credible_interval_M1"], dtype=float))


def gaussian_cdf(key: str, m_max: float) -> float:
    r = RADIO_MASSES[key]
    return float(ndtr((m_max - r["m"]) / r["sig"]))


class MassLikelihood:
    """Log-likelihood of M_TOV from a set of radio masses."""

    def __init__(self, keys: list[str], normalised: bool = False):
        self.keys = list(keys)
        self.normalised = normalised
        self.grid = None
        if "J0740_fonseca21" in self.keys:
            f = fonseca_j0740()
            cdf = np.concatenate([[0.0], np.cumsum(0.5 * (f["pdf"][1:] + f["pdf"][:-1])
                                                    * np.diff(f["m"]))])
            self.grid = (f["m"], cdf / cdf[-1])

    def loglike(self, m_max: float) -> float:
        total = 0.0
        for key in self.keys:
            if key == "J0740_fonseca21" and self.grid is not None:
                p = float(np.interp(m_max, *self.grid))
                if self.normalised:
                    p -= float(np.interp(M_POP_MIN, *self.grid))
            else:
                p = gaussian_cdf(key, m_max)
                if self.normalised:
                    p -= gaussian_cdf(key, M_POP_MIN)
            if self.normalised:
                p /= max(m_max - M_POP_MIN, 1e-6)
            if p <= 0:
                return -np.inf
            total += np.log(p)
        return total


if __name__ == "__main__":
    f = fonseca_j0740()
    cdf = np.cumsum(f["pdf"]) * np.gradient(f["m"])
    cdf /= cdf[-1]
    lo, med, hi = np.interp([0.15865, 0.5, 0.84135], cdf, f["m"])
    print(f"J0740 (Fonseca+21 grid): median {med:.3f} +{hi - med:.3f} -{med - lo:.3f} "
          f"(published 2.08 +/- 0.07); file's credible interval {f['credible']}")
