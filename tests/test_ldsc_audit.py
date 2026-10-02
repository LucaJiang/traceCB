"""Independent normal-equation and delete-block references, including invalid inputs."""
import numpy as np
import pytest
from traceCB.ldsc import regression, regression_jk, get_coef, estimate_gc, Run_Cross_LDSC

@pytest.mark.parametrize('fixed', [np.nan, 0., 1., .37])
@pytest.mark.parametrize('column', [False, True])
def test_multivariate_regression(fixed, column):
    rng = np.random.default_rng(73)
    x = np.column_stack([np.ones(40), rng.normal(size=(40, 3))])
    y = rng.normal(size=40)
    design = x if np.isnan(fixed) else x[:, 1:]
    b = np.linalg.lstsq(design, y, rcond=None)[0]
    err = y - design @ b
    se = np.sqrt(np.diag(np.linalg.inv(design.T @ design)) * (err @ err) / (40-design.shape[1]))
    if not np.isnan(fixed):
        b=np.r_[fixed,b];se=np.r_[0.,se]
    actual, actual_se = regression(x, y[:,None] if column else y, fixed)
    np.testing.assert_allclose(actual.ravel(), b, atol=1e-14)
    np.testing.assert_allclose(actual_se, se, atol=1e-14)

@pytest.mark.parametrize('fixed', [np.nan, 1.])
@pytest.mark.parametrize('p', [1, 2, 4])
def test_jackknife_direct_delete_formula(fixed, p):
    rng=np.random.default_rng(18)
    x=np.column_stack([np.ones(20),rng.normal(size=(20,p-1))]);y=rng.normal(size=20)
    design=x if np.isnan(fixed) else x[:,1:]
    estimates=[]
    for block in np.array_split(np.arange(20),4):
        keep=np.setdiff1d(np.arange(20),block)
        b=np.linalg.lstsq(design[keep],y[keep],rcond=None)[0]
        estimates.append(b if np.isnan(fixed) else np.r_[fixed,b])
    estimates=np.array(estimates)
    expected=np.sqrt(3/4*np.sum((estimates-estimates.mean(0))**2,axis=0))
    _,actual=regression_jk(x,y,fixed,nblocks=4)
    np.testing.assert_allclose(actual,expected,atol=1e-14)
    _,ols=regression_jk(x,y,fixed,jackknife=False)
    np.testing.assert_allclose(ols,regression(x,y,fixed)[1])

def test_heterogeneous_sample_sizes_scalar_reference():
    ld=np.linspace(-.5,4,30);n=np.linspace(50,200,30);w=np.linspace(.2,2,30)
    y=1+.003*n*ld+.1*np.sin(np.arange(30));x=n*ld
    b=np.sum(w*x*(y-1))/np.sum(w*x*x)
    se=np.sqrt(np.sum(w*(y-1-b*x)**2)/29/np.sum(w*x*x))
    np.testing.assert_allclose(get_coef(ld,n,y,w,1),[1,b,0,se],rtol=1e-12)

@pytest.mark.parametrize('bad', [0., -1., np.nan, np.inf])
def test_bad_weights_and_n_are_explicit(bad):
    ld=np.arange(1.,6.);n=np.ones(5)*100;y=ld+1;w=np.ones(5)
    w[0]=bad
    with pytest.raises(ValueError): get_coef(ld,n,y,w,1)
    n[0]=bad
    with pytest.raises(ValueError): get_coef(ld,n,y,np.ones(5),1)

def test_singular_and_empty_inputs():
    with pytest.raises(np.linalg.LinAlgError): regression(np.ones((10,2)),np.ones(10))
    with pytest.raises(ValueError): regression(np.eye(2),np.ones(2))
    with pytest.raises(ValueError): regression(np.ones((4,2)),np.ones((1,4)))
    with pytest.raises(ValueError): get_coef(np.array([]),np.array([]),np.array([]),np.array([]))
    with pytest.raises(ValueError,match='filter'): estimate_gc(np.ones((5,2)),np.ones((5,2)),np.ones((5,2)),np.ones(5),np.zeros(5,dtype=bool))

def test_estimate_gc_default_weights_broadcast():
    rng=np.random.default_rng(53);z=rng.normal(size=(30,2));n=np.ones((30,2))*100;ld=np.column_stack([np.linspace(1,4,30)]*2)
    args=(z,n,ld,ld[:,0],np.ones(30,dtype=bool))
    a=estimate_gc(*args);b=estimate_gc(*args,reg_w1=np.ones(30),reg_w2=np.ones(30))
    np.testing.assert_allclose(a,b)
