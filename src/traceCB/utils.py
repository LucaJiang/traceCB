# Useful functions
import numpy as np
from numba import njit
from scipy.stats import norm


## convert p-value to z-score and vice versa
p2z = lambda p: np.abs(norm.ppf(p / 2))
z2p = lambda z: 2 * norm.sf(abs(z))

## Constants
MIN_FLOAT = np.finfo(float).eps
MIN_HERITABILITY = 1e-12
MAX_CORR = 0.99
P_VAL_THRED = 0.05
P_VAL_THRED_Z = p2z(P_VAL_THRED)  # convert p-value threshold to z-score threshold
eSNP_THRESHOLD = 1e-5

def is_pd(x):
    """Whether a finite symmetric matrix is strictly positive definite."""
    x = np.asarray(x, dtype=float)
    if x.ndim != 2 or x.shape[0] != x.shape[1] or not x.size:
        return False
    if not np.isfinite(x).all() or not np.array_equal(x, x.T):
        return False
    return bool(np.all(np.linalg.eigvalsh(x) > 0))


@njit
def is_pd_numba(x):
    if x.shape[0] != x.shape[1] or x.size == 0:
        return False
    if not np.all(np.isfinite(x)) or not np.all(x == x.T):
        return False
    return np.all(np.linalg.eigvalsh(x) > 0)


## Force a matrix to be positive definite
def make_pd_shrink(Omega, shrink=0.9):
    """shrink off-diagonal elements towards 0
    return Omega
    !NOTE: if the diagonal elements of Omega are negative, return a matrix with MIN_FLOAT on the diagonal.
    """
    if not (0 < shrink < 1):
        raise ValueError("shrink must lie strictly between zero and one")
    if not np.all(np.isfinite(Omega)) or not np.all(Omega == Omega.T):
        raise ValueError("Omega must be finite and symmetric")
    if np.any(np.diag(Omega) <= 0):
        return np.eye(Omega.shape[0]) * MIN_HERITABILITY
    if is_pd(Omega):
        return Omega
    diag_Omega = np.eye(Omega.shape[0]) * Omega
    off_Omega = Omega - diag_Omega
    j = 0
    while not is_pd(Omega):
        # shrink off-diagonal elements towards 0
        off_Omega *= shrink
        Omega = diag_Omega + off_Omega
        j += 1
        if j == 100:
            return np.eye(Omega.shape[0]) * MIN_HERITABILITY
    return Omega


@njit
def make_pd_shrink_numba(Omega, shrink=0.9):
    """Check if a matrix is positive definite using Numba
    !NOTE: if the diagonal elements of Omega are negative, return a matrix with MIN_FLOAT on the diagonal.
    """
    if not (0 < shrink < 1):
        raise ValueError("shrink must lie strictly between zero and one")
    if not np.all(np.isfinite(Omega)) or not np.all(Omega == Omega.T):
        raise ValueError("Omega must be finite and symmetric")
    if np.any(np.diag(Omega) <= 0):
        return np.eye(Omega.shape[0]) * MIN_HERITABILITY
    if is_pd_numba(Omega):
        return Omega
    diag_Omega = np.eye(Omega.shape[0]) * Omega
    off_Omega = Omega - diag_Omega
    j = 0
    while not is_pd_numba(Omega):
        # shrink off-diagonal elements towards 0
        off_Omega *= shrink
        Omega = diag_Omega + off_Omega
        j += 1
        if j == 100:
            return np.eye(Omega.shape[0]) * MIN_HERITABILITY
    return Omega
