"""Check the fixed-intercept WLS result against scalar analytic formulas."""
import numpy as np
import pytest

from traceCB.ldsc import get_coef, regression


@pytest.mark.parametrize("intercept", [0.0, 1.0, 0.37])
def test_fixed_intercept_matches_weighted_scalar_formula(intercept):
    rng = np.random.default_rng(572)
    ell = np.linspace(0.25, 5.0, 80)
    weight = rng.uniform(0.15, 2.5, len(ell))
    nprod = np.full(len(ell), 100.0)
    raw_y = intercept + 0.2 * ell + rng.normal(0, 0.1, len(ell))
    slope = np.sum(weight * ell * (raw_y - intercept)) / np.sum(weight * ell**2)
    residual = raw_y - intercept - slope * ell
    expected_se = np.sqrt(np.sum(weight * residual**2) / (len(ell) - 1)
                          / np.sum(weight * ell**2))
    actual = get_coef(ell, nprod, raw_y, weight, intercept)
    np.testing.assert_allclose(actual, [intercept, slope / 100, 0, expected_se / 100],
                               rtol=1e-12, atol=1e-15)


def test_free_intercept_remains_ordinary_weighted_least_squares():
    rng = np.random.default_rng(982)
    ell = np.linspace(0.25, 5.0, 80)
    weights = rng.uniform(0.15, 2.5, len(ell))
    raw_y = 1.4 + 0.2 * ell + rng.normal(0, 0.1, len(ell))
    x = np.column_stack([np.ones(len(ell)), ell]) * np.sqrt(weights)[:, None]
    y = (raw_y * np.sqrt(weights))[:, None]
    expected, _, _, _ = np.linalg.lstsq(x, y, rcond=None)
    residual = y - x @ expected
    variance = (residual.T @ residual).item() / (len(ell) - 2)
    expected_se = np.sqrt(np.diag(variance * np.linalg.inv(x.T @ x)))
    actual, actual_se = regression(x, y)
    np.testing.assert_allclose(actual, expected, rtol=1e-12)
    np.testing.assert_allclose(actual_se, expected_se, rtol=1e-12)
