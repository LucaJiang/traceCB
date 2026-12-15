# Useful functions
import numpy as np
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
