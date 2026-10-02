"""Tissue and auxiliary cells share population 2, hence the same LD design."""
import importlib
import inspect
from pathlib import Path
import sys
import numpy as np
import pytest

SIM = Path(__file__).resolve().parents[1] / 'src/simulation'
sys.path[:0] = [str(SIM), str(SIM / 'experiments')]


@pytest.mark.parametrize('name', ['simulation', 'simulate_robustness', 'simulate_masked_omega'])
def test_auxiliary_tissue_regression_uses_population2_ld(name, monkeypatch, tmp_path):
    mod = importlib.import_module(name)
    ld1 = np.arange(20.) + 1
    ld2 = np.arange(20.) + 2
    ldx = np.arange(20.) + 3
    calls = []

    class ReachedTissue(Exception):
        pass

    def ldsc(*args):
        calls.append(args)
        if len(calls) == 1:
            for actual, expected in zip([args[2], args[5], args[6]], [ld1, ld2, ldx]):
                np.testing.assert_array_equal(actual, expected)
            return np.array([[.01, .005], [.005, .01]]), np.full((2, 2), 1e-6)
        for actual in [args[2], args[5], args[6]]:
            np.testing.assert_array_equal(actual, ld2)
        raise ReachedTissue

    monkeypatch.setattr(mod, 'Run_Cross_LDSC', ldsc)
    ones = np.ones(20)
    if name == 'simulate_masked_omega':
        with pytest.raises(ReachedTissue):
            mod.estimate_omega_terms(ones, ones, ones, ones, ones, ones,
                                     ld1, ld2, ldx, 100, 200, 300, .2, .1, True)
    else:
        generated = [np.eye(3) * .01] + [ones] * 9 + [np.array([0])]
        if name == 'simulate_robustness':
            generated.append(np.zeros(20))
        generated.append(np.array([.2, .8]))
        monkeypatch.setattr(mod, 'generate_data', lambda *a, **k: tuple(generated))
        values = dict(runname='test', G1=None, G2=None, ld1=ld1, ld2=ld2, ldx=ldx,
                      h1sq=.1, h2sq=.1, gc=.7, n1=100, n2=200, nt=300, nsnp=20,
                      propt=.2, pcausal=.05, out_dir=str(tmp_path), true_omega=False,
                      id_sim=0, gmm_propt_mode='exact', gmm_propt_normal_var=0,
                      gmm_propt_mode_scale=0, causal_overlap=None,
                      causal_max_abs_cor=None, causal_corr=None,
                      causal_partition_mode='none', null_region_prop=.5)
        kwargs = {k: v for k, v in values.items() if k in inspect.signature(mod.simulation).parameters}
        with pytest.raises(ReachedTissue):
            mod.simulation(**kwargs)
    assert len(calls) == 2


def test_same_population_ld_from_independent_effect_covariance():
    # Marginal genetic effects are R beta. Independent SNP effects have
    # Cov(beta_aux, beta_tissue) = omega I, so their marginal cross-moment
    # equals diag(R (omega I) R.T), i.e. omega times the within-population LD.
    r2 = np.array([[1., .4, .1], [.4, 1., .3], [.1, .3, 1.]])
    r1 = np.array([[1., .1, .05], [.1, 1., .2], [.05, .2, 1.]])
    omega = .02
    expected = np.diag(r2 @ (omega * np.eye(3)) @ r2.T)
    ld2 = np.sum(r2**2, axis=1)
    ldx = np.sum(r1 * r2, axis=1)
    np.testing.assert_allclose(expected, omega * ld2, rtol=1e-14)
    recovered = np.linalg.lstsq(ld2[:, None], expected, rcond=None)[0][0]
    wrong = np.linalg.lstsq(ldx[:, None], expected, rcond=None)[0][0]
    assert recovered == pytest.approx(omega, rel=1e-14)
    assert abs(wrong / omega - 1) > .05
