"""Independent conditional Gaussian GLS moments, including sample overlap."""
import numpy as np
import pytest
from traceCB.gmm import GMM, GMMtissue, GMMtissueBoth
from traceCB.utils import is_pd, is_pd_numba, make_pd_shrink, make_pd_shrink_numba


def reference(omega, a, c, b, se, other):
    covariance=a@omega@a.T + np.diag(se)@c@np.diag(se) + other
    result=[]
    for k in range(2):
        moment=a@omega[:,k]/omega[k,k]
        conditional=covariance - omega[k,k]*np.outer(moment,moment)
        # Whiten and solve a one-predictor regression, independently of inverse GLS.
        chol=np.linalg.cholesky(conditional)
        x=np.linalg.solve(chol,moment); y=np.linalg.solve(chol,b)
        result.extend([np.dot(x,y)/np.dot(x,x),1/np.sqrt(np.dot(x,x))])
    return result

@pytest.mark.parametrize('kind', [2,3,4])
def test_gls_moments_with_overlap(kind):
    rng=np.random.default_rng(155)
    for i in range(20):
        omega=np.array([[.2,.035],[.035,.3]])
        ld1,ld2,ldx=1.2,1.8,.8
        oj=omega*np.array([[ld1,ldx],[ldx,ld2]])
        b=rng.normal(size=kind);se=rng.uniform(.04,.3,size=kind)
        u=rng.normal(size=(kind,kind));c=u@u.T+np.eye(kind)
        other=np.zeros((kind,kind))
        if kind==2:
            a=np.eye(2)
            actual=GMM(omega,c,b[0],se[0],ld1,b[1],se[1],ld2,ldx)
        elif kind==3:
            a=np.array([[1,0],[0,1],[0,.4]])
            other[2,2]=.06*ld2
            actual=GMMtissue(omega,c,b[0],se[0],ld1,b[1],se[1],ld2,ldx,b[2],se[2],.06,.4)
        else:
            a=np.array([[1,0],[.3,0],[0,1],[0,.4]])
            other[1,1]=.04*ld1;other[3,3]=.06*ld2;other[1,3]=other[3,1]=.01*ldx
            actual=GMMtissueBoth(omega,c,b[0],se[0],ld1,b[1],se[1],b[2],se[2],ld2,ldx,b[3],se[3],.04,.06,.01,.3,.4)
        np.testing.assert_allclose(actual,reference(oj,a,c,b,se,other),rtol=2e-12,atol=1e-14)

def test_zero_ld_native_fallback():
    native=(.2,.1,.3,.2)
    assert GMM(np.eye(2),np.eye(2),.2,.1,0.,.3,.2,1.,0.)==native

@pytest.mark.parametrize('fn', [is_pd,is_pd_numba])
def test_positive_definite_means_strictly_positive(fn):
    assert not fn(np.zeros((2,2)))
    assert not fn(np.ones((2,2)))
    assert not fn(np.array([[1.,1.],[0.,1.]]))
    assert not fn(np.array([[np.nan,0.],[0.,1.]]))
    assert fn(np.eye(2))

@pytest.mark.parametrize('fn', [make_pd_shrink,make_pd_shrink_numba])
def test_shrink_does_not_mutate_and_rejects_bad_parameters(fn):
    x=np.array([[1.,2.],[2.,1.]])
    original=x.copy();assert is_pd(fn(x));np.testing.assert_array_equal(x,original)
    with pytest.raises(ValueError):fn(x,1.)
