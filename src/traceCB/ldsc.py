# Functions for running single and cross population LD score regression (LDSC)
import numpy as np
from traceCB.utils import MIN_HERITABILITY, MIN_FLOAT

# Set Threshold
MIN_WEIGHT = 1e-12  # Minimum weight for IRWLS


############################################
#      Functions for IRWLS in LDSC         #
############################################
def get_coef_raw(
    ldscore: np.ndarray,
    sqrt_nprod: np.ndarray,
    zprod: np.ndarray,
    max_intercept: float = 1.0,
) -> tuple[float, float]:
    """Obtain coefficient for heritability / genetic covariance

    Parameters
    ----------
    ldscore : np.array
        ldscore, (N, 1)
    sqrt_nprod : np.array
        sqrt product of n1 and n2, (N, 1)
    zprod : np.array
        product of z1 and z2, (N, 1)
    max_intercept : float, optional
        maximum intercept of regression, default 1

    Returns
    -------
    tuple[float, float]
        A tuple containing (intercept, coef)
    """
    ldscore = _vector(ldscore, "ldscore")
    sqrt_nprod = _vector(sqrt_nprod, "sqrt_nprod", len(ldscore), positive=True)
    zprod = _vector(zprod, "zprod", len(ldscore))
    if len(ldscore) < 2:
        raise ValueError("initial LDSC weights require at least two observations")
    # get averages
    mean_ldscore = np.mean(ldscore)
    mean_nprod = np.mean(sqrt_nprod)
    mean_zprod = np.mean(zprod)
    # estimate intercept
    zprod_sort = np.sort(zprod)
    idx = int(len(zprod) * 0.95)
    mean_val = np.mean(zprod_sort[0:idx])
    intercept = mean_val if mean_val < max_intercept else max_intercept
    # get raw coefficients
    coef = (mean_zprod - intercept) / (mean_ldscore * mean_nprod + MIN_FLOAT)
    return float(intercept), float(coef)


def get_pred(
    coef: float, ldscore: np.ndarray, sqrt_nprod: np.ndarray, intercept: float
) -> np.ndarray:
    """Get prediction from LDSC regression.

    Parameters
    ----------
    coef : float
        coefficient of regression
    ldscore : np.ndarray
        LD scores, shape (N,)
    sqrt_nprod : np.ndarray
        sqrt root of n1*n2, shape (N,)
    intercept : float
        intercept of regression

    Returns
    -------
    np.ndarray
        prediction values, shape (N,)
    """
    return coef * ldscore * sqrt_nprod + intercept


def _regression_data(x, y, intercept):
    """Normalize a single response without allowing NumPy row broadcasting."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.ndim != 2 or x.shape[1] == 0 or x.shape[0] == 0:
        raise ValueError("x must be a nonempty (n, p) design")
    if y.ndim not in (1, 2) or (y.ndim == 2 and y.shape[1] != 1):
        raise ValueError("y must have shape (n,) or (n, 1)")
    if y.shape[0] != x.shape[0]:
        raise ValueError("x and y must contain the same number of observations")
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("regression inputs must be finite")
    if not (np.isnan(intercept) or np.isfinite(intercept)):
        raise ValueError("intercept must be finite or NaN")
    return x, y.reshape(-1, 1)


def regression(
    x: np.ndarray,
    y: np.ndarray,
    intercept: float = np.nan,
    estimate_se: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Least squares on an already weighted design and response.

    With a fixed intercept, the caller MUST subtract it from the raw response
    before weighting (as get_coef does). Column zero is then excluded from the
    fit. Coefficients always have shape (p, 1); SEs have shape (p,).
    Singular free designs raise LinAlgError; SEs require positive residual df.
    """
    x, y = _regression_data(x, y, intercept)
    n, p = x.shape
    fixed = not np.isnan(intercept)
    start = int(fixed)
    free = x[:, start:]
    k = free.shape[1]
    gram = free.T @ free
    rhs = free.T @ y
    coefs = np.zeros((p, 1))
    if fixed:
        coefs[0] = intercept
    if k == 1:
        if gram[0, 0] == 0:
            raise np.linalg.LinAlgError("zero free-design column")
        coefs[start:] = rhs / gram[0, 0]
    elif k:
        coefs[start:] = np.linalg.solve(gram, rhs)
    if not estimate_se:
        return coefs, np.full(p, np.nan)
    if n <= k:
        raise ValueError("standard errors require n > number of free coefficients")
    residual = y - free @ coefs[start:]
    variance = (residual.T @ residual).item() / (n - k)
    se = np.zeros(p)
    if k:
        covariance = variance * np.linalg.solve(gram, np.eye(k))
        se[start:] = np.sqrt(np.diag(covariance))
    return coefs, se


def regression_jk(
    x: np.ndarray,
    y: np.ndarray,
    intercept: float = np.nan,
    estimate_se: bool = True,
    jackknife: bool = True,
    nblocks: int = 200,
) -> tuple[np.ndarray, np.ndarray]:
    """Auxiliary delete-block jackknife, using regression's response convention.

    For B nonempty blocks, variance is (B-1)/B times the sum of squared
    centered delete-block estimates. This is not the production SE estimator.
    """
    x, y = _regression_data(x, y, intercept)
    coefs, se = regression(x, y, intercept, estimate_se and not jackknife)
    if not estimate_se or not jackknife:
        return coefs.ravel(), se
    if not isinstance(nblocks, (int, np.integer)) or nblocks < 2:
        raise ValueError("jackknife requires at least two blocks")
    n, p = x.shape
    edges = np.floor(np.linspace(0, n, min(nblocks, n) + 1)).astype(int)
    blocks = list(zip(edges[:-1], edges[1:]))
    if len(blocks) < 2:
        raise ValueError("jackknife requires at least two observations")
    # Direct deletion avoids cancellation of nearly equal cross-products.
    deleted = np.empty((len(blocks), p))
    for i, (lo, hi) in enumerate(blocks):
        keep = np.r_[0:lo, hi:n]
        deleted[i] = regression(x[keep], y[keep], intercept, False)[0].ravel()
    centered = deleted - deleted.mean(axis=0)
    se = np.sqrt((len(blocks) - 1) / len(blocks) * np.sum(centered**2, axis=0))
    return coefs.ravel(), se


def _vector(value, name, size=None, positive=False):
    value = np.asarray(value, dtype=float)
    if value.ndim != 1 or not len(value) or (size is not None and len(value) != size):
        raise ValueError(f"{name} must be a nonempty vector of length {size}")
    if not np.isfinite(value).all() or (positive and np.any(value <= 0)):
        raise ValueError(f"{name} must be finite" + (" and positive" if positive else ""))
    return value


def get_coef(
    ldscore: np.ndarray,
    sqrt_nprod: np.ndarray,
    zprod: np.ndarray,
    weight: np.ndarray,
    intercept: float = np.nan,
    estimate_se: bool = True,
) -> np.ndarray:
    """Obtain coefficient for heritability / genetic covariance

    Parameters
    ----------
    ldscore : np.ndarray
        LD scores, shape (N,)
    sqrt_nprod : np.ndarray
        Sample size values (n1, n2, or sqrt(n1 * n2)), shape (N,)
    zprod : np.ndarray
        Product of Z-scores, shape (N,)
    weight : np.ndarray
        Regression weights, shape (N,)
    intercept : float, optional
        Fixed value for intercept. If NaN, intercept is estimated.
    estimate_se : bool, optional
        Whether to return standard error, default True

    Returns
    -------
    np.ndarray
        If estimate_se=True: [intercept, coef, intercept_se, coef_se]
        If estimate_se=False: [intercept, coef, NaN, NaN]
    """
    ldscore = _vector(ldscore, "ldscore")
    sqrt_nprod = _vector(sqrt_nprod, "sqrt_nprod", len(ldscore), positive=True)
    zprod = _vector(zprod, "zprod", len(ldscore))
    weight = _vector(weight, "weight", len(ldscore), positive=True)
    zprod_adj = zprod.copy()
    if not np.isnan(intercept):
        zprod_adj -= intercept
    zprod_adj = zprod_adj.reshape(-1, 1)

    # Rescale to improve matrix conditioning
    nbar = np.mean(sqrt_nprod)
    ld_rescale = ldscore * sqrt_nprod / nbar
    ld_rescale_add_column = np.ones((len(ld_rescale), 2))
    ld_rescale_add_column[:, 1] = ld_rescale
    weight = np.maximum(weight, MIN_WEIGHT)
    weight_sqrt = np.sqrt(weight).reshape(-1, 1)

    # Weighted regression
    coefs, coefs_se = regression(
        ld_rescale_add_column * weight_sqrt,
        zprod_adj * weight_sqrt,
        intercept=intercept,
        estimate_se=estimate_se,
    )

    # Rescale coefficient back
    coefs[1] /= nbar
    coefs_se[1] /= nbar  # ok for nan
    return np.append(coefs.flatten(), coefs_se.flatten())


def update_weights(weights: np.ndarray, preds: np.ndarray) -> np.ndarray:
    """Update weights by variance of prediction.

    Parameters
    ----------
    weights : np.ndarray
        Weights array, shape (N, 3)
    preds : np.ndarray
        Predictions array, shape (N, 3)

    Returns
    -------
    np.ndarray
        Updated weights, shape (N, 3)
    """
    var_all = np.zeros((len(preds), 3))
    var_all[:, :2] = 2.0 * np.square(preds[:, :2])
    var_all[:, 2] = preds[:, 0] * preds[:, 1] + np.square(
        preds[:, 2]
    )
    if not np.isfinite(var_all).all() or np.any(var_all <= 0):
        raise ValueError("LDSC working variances must be finite and positive")
    return weights / var_all


##################################################
#     LDSC Regression for Cross Population       #
##################################################
def estimate_gc(
    zscore: np.ndarray,
    n: np.ndarray,
    ldscore: np.ndarray,
    crossld: np.ndarray,
    filter_idx: np.ndarray,
    reg_w1: np.ndarray | None = None,
    reg_w2: np.ndarray | None = None,
    intercept: np.ndarray | None = None,
    estimate_se: bool = True,
) -> np.ndarray:
    """Estimate genetic covariance from LDSC regression.

    Parameters
    ----------
    zscore : np.ndarray
        Z-score matrix, shape (num_SNP, 2)
    n : np.ndarray
        Sample size matrix, shape (num_SNP, 2)
    ldscore : np.ndarray
        LD Score matrix, shape (num_SNP, 2)
    crossld : np.ndarray
        Cross population LD Score, shape (num_SNP,)
    filter_idx : np.ndarray
        Boolean array indicating SNPs with Z-score**2 < 30, if use filtered data.
        Else, all one array.
    reg_w1 : np.ndarray, optional
        Regularization weight for population 1, default 1.0
    reg_w2 : np.ndarray, optional
        Regularization weight for population 2, default 1.0
    intercept : np.ndarray, optional
        Intercepts [h11, h22, h12], default NaN array
    estimate_se : bool, optional
        Whether to estimate standard errors, default True

    Returns
    -------
    np.ndarray
        Coefficients array, always shape (3, 4) with [pop1,
        pop2, popx] x [intercept, coef, intercept_se, coef_se].
        If estimate_se=False, standard errors are set to NaN.
    """
    zscore = np.asarray(zscore, dtype=float)
    n = np.asarray(n, dtype=float)
    ldscore = np.asarray(ldscore, dtype=float)
    num_snp = len(zscore)
    for name, value in [("zscore", zscore), ("n", n), ("ldscore", ldscore)]:
        if value.shape != (num_snp, 2) or not np.isfinite(value).all():
            raise ValueError(f"{name} must be finite with shape (N, 2)")
    if np.any(n <= 0):
        raise ValueError("sample sizes must be positive")
    crossld = _vector(crossld, "crossld", num_snp)
    filter_idx = np.asarray(filter_idx)
    if filter_idx.dtype != np.bool_ or filter_idx.shape != (num_snp,):
        raise ValueError("filter_idx must be a boolean vector of length N")
    if filter_idx.sum() < 2:
        raise ValueError("LDSC filter leaves fewer than two observations")
    reg_w1 = np.ones(num_snp) if reg_w1 is None else np.broadcast_to(reg_w1, (num_snp,))
    reg_w2 = np.ones(num_snp) if reg_w2 is None else np.broadcast_to(reg_w2, (num_snp,))
    _vector(reg_w1, "reg_w1", num_snp, positive=True)
    _vector(reg_w2, "reg_w2", num_snp, positive=True)
    intercept = np.full(3, np.nan) if intercept is None else np.array(intercept, dtype=float, copy=True)
    if intercept.shape != (3,) or np.isinf(intercept).any():
        raise ValueError("intercept must contain three finite or NaN values")
    # Prepare data arrays
    z1 = zscore[:, 0]
    z2 = zscore[:, 1]
    n1 = n[:, 0]
    n2 = n[:, 1]

    sqrt_nprods = np.zeros((num_snp, 3))
    sqrt_nprods[:, 0] = n1
    sqrt_nprods[:, 1] = n2
    sqrt_nprods[:, 2] = np.sqrt(n1 * n2)

    zprods = np.zeros((num_snp, 3))
    zprods[:, 0] = z1**2
    zprods[:, 1] = z2**2
    zprods[:, 2] = z1 * z2

    ldscores = np.zeros((num_snp, 3))
    ldscores[:, 0] = ldscore[:, 0]
    ldscores[:, 1] = ldscore[:, 1]
    ldscores[:, 2] = crossld

    # Select data based on filter_idx
    sqrt_nprods_use = sqrt_nprods[filter_idx]
    zprods_use = zprods[filter_idx]
    ldscores_use = ldscores[filter_idx]
    # Get initial predictions for weights
    preds = np.zeros_like(ldscores_use)
    max_ints = np.array([1.0, 1.0, 0.0])
    for i in range(3):
        int_i, tau_i = get_coef_raw(
            ldscores_use[:, i], sqrt_nprods_use[:, i], zprods_use[:, i], max_ints[i]
        )
        preds[:, i] = get_pred(tau_i, ldscores_use[:, i], sqrt_nprods_use[:, i], int_i)
    # Update weights
    weights = np.zeros((len(preds), 3))
    weights[:, 0] = np.maximum(reg_w1[filter_idx], MIN_WEIGHT)
    weights[:, 1] = np.maximum(reg_w2[filter_idx], MIN_WEIGHT)
    weights[:, 2] = np.sqrt(weights[:, 0] * weights[:, 1])
    new_weights = update_weights(weights, preds)
    # Get final estimates
    taus = np.zeros((3, 4))
    for i in range(3):
        result = get_coef(
            ldscores_use[:, i],
            sqrt_nprods_use[:, i],
            zprods_use[:, i],
            new_weights[:, i],
            intercept[i],
            estimate_se,
        )
        taus[i, :] = result

    return taus


def ldscore_regression_gc(
    zscore: np.ndarray,
    n: np.ndarray,
    ldscore: np.ndarray,
    crossld: np.ndarray,
    filter_idx: np.ndarray,
    intercept: np.ndarray | None = None,
    estimate_se: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """LDSC regression for genetic covariance between two populations.

    Parameters
    ----------
    zscore : np.ndarray
        Z-score matrix of 2 pop, shape (num_SNP, 2)
    n : np.ndarray
        Sample size matrix of 2 pop, shape (num_SNP, 2)
    ldscore : np.ndarray
        LD Score matrix of 2 pop, shape (num_SNP, 2)
    crossld : np.ndarray
        Cross population LD Score, shape (num_SNP,)
    filter_idx : np.ndarray
        Boolean array indicating SNPs with Z-score**2 < 30
    intercept : np.ndarray, optional
        Intercept values [I1, I2, Ix], default NaN array
    estimate_se : bool, optional
        Whether to estimate standard errors, default True

    Returns
    -------
    tuple[np.ndarray, np.ndarray, np.ndarray]
        Arrays for population 1, population 2, and cross-population results,
        each with shape (4,) containing [intercept, coef, intercept_se, coef_se]
    """
    # Estimate missing intercepts independently for each fit, without changing
    # the caller's array or the shared default used by subsequent calls.
    intercept = np.full(3, np.nan) if intercept is None else np.array(intercept, dtype=float, copy=True)
    reg_w1 = 1.0 / np.maximum(ldscore[:, 0], 1.0)
    reg_w2 = 1.0 / np.maximum(ldscore[:, 1], 1.0)

    # If any intercept is NaN, estimate intercept
    if np.any(np.isnan(intercept)):
        # coefs shape (3, 4) for [pop1, pop2, popx]
        # x [intercept, coef, intercept_se, coef_se]
        coefs = estimate_gc(
            zscore,
            n,
            ldscore,
            crossld,
            filter_idx,
            reg_w1,
            reg_w2,
            intercept,
            False,
        )
        for i in range(3):
            if np.isnan(intercept[i]):
                intercept[i] = coefs[i, 0]

    # Estimate genetic covariance with full data
    coefs = estimate_gc(
        zscore,
        n,
        ldscore,
        crossld,
        np.full(len(zscore), True, dtype=np.bool_),
        reg_w1,
        reg_w2,
        intercept,
        estimate_se,
    )
    return coefs[0], coefs[1], coefs[2]  # shape (4, ) for pop1, pop2, cross-population


###################################################
#         LDSC Regression Main Function           #
###################################################
def Run_Single_LDSC(
    zscore: np.ndarray,
    n: np.ndarray,
    ldscore: np.ndarray,
    intercept: float = np.nan,
) -> tuple[float, float]:
    """Run LDSC regression for heritability in a single population.

    Parameters
    ----------
    zscore : np.ndarray
        Z-score of SNPs, shape (num_SNP,)
    n : np.ndarray
        Sample size of Z-score, shape (num_SNP,)
    ldscore : np.ndarray
        LD Score of SNPs, shape (num_SNP,)
    intercept : float, optional
        Intercept value, default NaN

    Returns
    -------
    tuple[float, float]
        Heritability and its standard error.
    """
    zscore = _vector(zscore, "zscore")
    n = _vector(n, "n", len(zscore), positive=True)
    ldscore = _vector(ldscore, "ldscore", len(zscore), positive=True)

    # Filter SNPs with Z-score squared > 30
    filter_idx = zscore**2 < 30

    # Prepare data
    zprod = zscore**2
    sqrt_nprod = n

    # Get intercept if not provided
    if np.isnan(intercept):
        # Get initial prediction for weights
        max_int = 1.0
        int_init, tau_init = get_coef_raw(
            ldscore[filter_idx], sqrt_nprod[filter_idx], zprod[filter_idx], max_int
        )
        pred = get_pred(tau_init, ldscore[filter_idx], sqrt_nprod[filter_idx], int_init)

        # Calculate initial weights
        reg_w = np.maximum(1.0 / ldscore[filter_idx], MIN_WEIGHT)
        var = 2.0 * np.square(pred)
        weights = reg_w / var
        # Initial estimation of intercept
        result_init = get_coef(
            ldscore[filter_idx],
            sqrt_nprod[filter_idx],
            zprod[filter_idx],
            weights,
            intercept=np.nan,
            estimate_se=False,
        )
        intercept = result_init[0]
    # Final estimation with all data
    int_all, tau_all = get_coef_raw(ldscore, sqrt_nprod, zprod, 1.0)
    pred_all = get_pred(tau_all, ldscore, sqrt_nprod, int_all)
    reg_w_all = np.maximum(1.0 / ldscore, MIN_WEIGHT)
    var_all = 2.0 * np.square(pred_all)
    weights = reg_w_all / var_all
    result = get_coef(
        ldscore,
        sqrt_nprod,
        zprod,
        weights,
        intercept=intercept,
        estimate_se=True,
    )

    h2 = max(result[1], MIN_HERITABILITY)
    h2_se = result[3]
    return h2, h2_se


def Run_Cross_LDSC(
    zscore1: np.ndarray,
    n1: np.ndarray,
    ldscore1: np.ndarray,
    zscore2: np.ndarray,
    n2: np.ndarray,
    ldscore2: np.ndarray,
    crossld: np.ndarray,
    intercept: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Run LDSC regression for genetic covariance between two populations.
    Note: heritability have been clipped to >0, while genetic correlation maintains original estimates.

    Parameters
    ----------
    zscore1 : np.ndarray
        Z-score of SNPs in population 1, shape (num_SNP,)
    n1 : np.ndarray
        Sample size of Z-score in population 1, shape (num_SNP,)
    ldscore1 : np.ndarray
        LD Score of SNPs in population 1, shape (num_SNP,)
    zscore2 : np.ndarray
        Z-score of SNPs in population 2, shape (num_SNP,)
    n2 : np.ndarray
        Sample size of Z-score in population 2, shape (num_SNP,)
    ldscore2 : np.ndarray
        LD Score of SNPs in population 2, shape (num_SNP,)
    crossld : np.ndarray
        Cross population LD Score, shape (num_SNP,)
    intercept : np.ndarray, optional
        Intercept values [h11, h22, h12], default NaN array

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        Genetic covariance matrix Omega and its standard error Omega_se,
        both shape (2, 2) indicating [[pop1, popx], [popx, pop2]].
    """
    num_snp = len(zscore1)
    zscore = np.zeros((num_snp, 2))
    zscore[:, 0] = zscore1
    zscore[:, 1] = zscore2

    n = np.zeros((num_snp, 2))
    n[:, 0] = n1
    n[:, 1] = n2

    ldscore = np.zeros((num_snp, 2))
    ldscore[:, 0] = ldscore1
    ldscore[:, 1] = ldscore2

    # Filter SNPs with Z-score squared > 30
    z1_filter = zscore[:, 0] ** 2 < 30
    z2_filter = zscore[:, 1] ** 2 < 30
    filter_idx = z1_filter & z2_filter

    pop1, pop2, cross = ldscore_regression_gc(
        zscore, n, ldscore, crossld, filter_idx, intercept, estimate_se=True
    )  # each shape (4,) [intercept, coef, intercept_se, coef_se]

    # Format results
    Omega = np.zeros((2, 2))
    Omega_se = np.zeros((2, 2))
    Omega[0, 0] = pop1[1]
    Omega_se[0, 0] = pop1[3]
    Omega[1, 1] = pop2[1]
    Omega_se[1, 1] = pop2[3]
    Omega[0, 1] = cross[1]
    Omega_se[0, 1] = cross[3]
    Omega[1, 0] = cross[1]
    Omega_se[1, 0] = cross[3]

    # Clip to suitable range, optional
    # Omega = np.maximum(Omega, MIN_HERITABILITY)
    Omega[0, 0] = max(Omega[0, 0], MIN_HERITABILITY)
    Omega[1, 1] = max(Omega[1, 1], MIN_HERITABILITY)
    # thred = np.sqrt(Omega[0, 0] * Omega[1, 1] + MIN_FLOAT) * MAX_CORR
    # Omega[0, 1] = np.minimum(np.maximum(Omega[0, 1], -thred), thred)
    # Omega[1, 0] = Omega[0, 1]
    return Omega, Omega_se


def main(*, result_dir, output_dir):
    """Summarize single-ancestry cis-heritability fits for the manuscript table.

    Upstream fits use Run_Single_LDSC with intercept 1 and ancestry-matched
    reference LD. Counts are recalculated using one-sided Wald p < 0.05.
    """
    from pathlib import Path
    import pandas as pd
    from scipy.stats import norm
    result_dir, output_dir = Path(result_dir), Path(output_dir)
    rows = []
    for ancestry, dataset in [("EAS", "BBJ_eQTL"), ("EUR", "OneK1K")]:
        for cell_type in ["B_cells", "CD4+T_cells", "CD8+T_cells", "Monocytes", "NK_cells"]:
            files = sorted((result_dir / ancestry / "gene_h2_by_chr" / dataset / cell_type).glob("chr*.csv"))
            if len(files) != 22:
                raise ValueError(f"Expected 22 chromosomes for {dataset}/{cell_type}; found {len(files)}")
            data = pd.concat([pd.read_csv(path) for path in files], ignore_index=True)
            data["one_sided_p"] = norm.sf(data.H2 / data.H2_SE)
            data = data.sort_values(["GENE", "CHR", "one_sided_p"]).drop_duplicates("GENE")
            valid = data.STATUS.eq("ok") & data.NSNP_LDSC.ge(100) & data.H2_SE.gt(0)
            rows.append({"Dataset": dataset, "Reference": ancestry, "Cell type": cell_type,
                         "Total genes": len(data), "Tested genes": int(valid.sum()),
                         "Significant genes": int((valid & data.one_sided_p.lt(.05)).sum())})
    table = pd.DataFrame(rows)
    output_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(output_dir / "single_ancestry_heritability.csv", index=False)
    return table


if __name__ == "__main__":
    # Minimum example usage
    ## Attention: inputs MUST be numpy array
    zscore1 = np.array([-1.2, 5, -0.3])
    n1 = np.array([1000, 1500, 1200])
    ldscore1 = np.array([0.2, 0.3, 0.4])
    zscore2 = np.array([-1.5, 4, -0.6])
    n2 = np.array([1100, 1400, 1300])
    ldscore2 = np.array([0.25, 0.35, 0.45])
    crossld = np.array([0.15, 0.25, 0.35])
    intercept = np.array([np.nan, np.nan, np.nan])

    h2, h2_se = Run_Single_LDSC(zscore1, n1, ldscore1, np.nan)
    print("Single-pop h2, h2_se:", h2, h2_se)

    print("\nCross-pop LDSC:")
    Omega, Omega_se = Run_Cross_LDSC(
        zscore1, n1, ldscore1, zscore2, n2, ldscore2, crossld, intercept
    )
    print("Omega:", Omega)
    print("Omega_se:", Omega_se)

    print("\nCross-pop LDSC with fixed intercept:")
    intercept_fixed = np.array([1.0, 1.0, 0.0])
    Omega_fixed, Omega_se_fixed = Run_Cross_LDSC(
        zscore1, n1, ldscore1, zscore2, n2, ldscore2, crossld, intercept_fixed
    )
    print("Omega with fixed intercept:", Omega_fixed)
    print("Omega_se with fixed intercept:", Omega_se_fixed)

# Cross-pop LDSC:
# Omega: [[0.04083435 0.03087531]
#  [0.03087531 0.01751813]]
# Omega_se: [[0.05597719 0.0417875 ]
#  [0.0417875  0.03179019]]

# Cross-pop LDSC with fixed intercept:
# Omega with fixed intercept: [[0.01868951 0.02262149]
#  [0.02262149 0.01160651]]
# Omega_se with fixed intercept: [[0.04651772 0.03957807]
#  [0.03957807 0.03175546]]
