"""Exact-arithmetic support-function certificate, float64 reference."""
import numpy as np


def scalar_max(y, a, p, lo, hi, t):
    """Maximum of -log(1-t*(a-(y-u)^2))/t-p*u on [lo,hi]."""
    assert 0 < t < .25
    A = 1-t*a
    assert np.all(A > 0)
    l, r = y-hi, y-lo
    def val(z):
        return -np.log(A+t*z*z)/t-p*(y-z)
    d = 1-p*p*t*A
    z = p*A/(1+np.sqrt(np.maximum(0,d)))
    return np.maximum(np.maximum(val(l),val(r)),np.where((d>=0)&(z>=l)&(z<=r),val(z),-np.inf))


def upper(y, f, p, s, lo, hi, t):
    return s+scalar_max(y,(y-f)**2,p,lo,hi,t).mean()


if __name__ == '__main__':
    rng=np.random.default_rng(31)
    slack=np.inf
    for t in [.025,.1,.15,.2,.24]:
        for _ in range(20):
            A=rng.uniform(-1,1,(50,10));y=rng.uniform(-1,1,50);f=rng.uniform(-1,1,50);p=rng.normal(size=50)
            s=np.max(A.T@p)/len(y);lo=A.min(1);hi=A.max(1)
            U=upper(y,f,p,s,lo,hi,t)
            g=A@rng.dirichlet(np.ones(10),size=500).T
            Q=(-np.log1p(-t*((y-f)[:,None]**2-(y[:,None]-g)**2))/t).mean(0)
            slack=min(slack,U-Q.max());assert U>=Q.max()-1e-10
    print('100 explicit hull checks, min upper slack',slack)
