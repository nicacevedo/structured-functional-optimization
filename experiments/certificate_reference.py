"""Small independent reference for comparator gap envelopes and pruning.
Research prototype, exact-arithmetic formulas evaluated in float64.
The timed experiments use different compiled kernels, not this script.
"""
import numpy as np
from functools import lru_cache


def log_coefficient(t):
    if not 0 < t < .25:
        raise ValueError('normalize all predictions/outcomes to [-1,1]')
    return (-np.log1p(-4*t)-4*t)/(16*t)

def leaf_score(y, f, t):
    """Polynomial maximum on [-1,1] via all real stationary points."""
    a=log_coefficient(t); d=f*f-2*f*y; n=len(y)
    c=np.array([(d+a*d*d).sum(),(2*y+4*a*d*y).sum(),
                -n+a*(4*y*y-2*d).sum(),-4*a*y.sum(),a*n])
    roots=np.roots([4*c[4],3*c[3],2*c[2],c[1]]) if n else []
    u=[-1.,1.]+[r.real for r in roots if abs(r.imag)<1e-8 and abs(r.real)<=1]
    return max(np.polynomial.polynomial.polyval(v,c) for v in u)

def exact_gain(w,k):
    """Maximum ancestor-closed gain for a complete binary heap, at most k nodes."""
    @lru_cache(None)
    def dp(i,b):
        if i>=len(w) or b==0:return 0.
        return max(0.,w[i]+max(dp(2*i+1,j)+dp(2*i+2,b-1-j) for j in range(b)))
    return dp(0,k)

def penalty_upper(w,k,lam):
    """Any nonnegative penalty yields an upper bound on exact gain."""
    if lam<0:raise ValueError('negative penalty')
    a=np.r_[np.zeros(len(w)),np.zeros(len(w)+1)]
    for i in range(len(w)-1,-1,-1):a[i]=max(0.,w[i]-lam+a[2*i+1]+a[2*i+2])
    return a[0]+lam*k

def reference(y,f,cells,depth,k,t,delta):
    """Fixed complete binary hierarchy, cells=terminal IDs, 0..2**depth-1."""
    n=2**depth-1; vals=np.empty(2*n+1)
    for i in range(n,2*n+1):
        ix=cells==i-n; vals[i]=leaf_score(y[ix],f[ix],t)
    def members(i):
        if i>=n:return [i-n]
        return members(2*i+1)+members(2*i+2)
    for i in range(n-1,-1,-1):
        ix=np.isin(cells,members(i));vals[i]=leaf_score(y[ix],f[ix],t)
    w=np.maximum(0,vals[1::2]+vals[2::2]-vals[:n])
    g=exact_gain(w,k); part=np.partition(w,n-k)[n-k:];ub=penalty_upper(w,k,part.min())
    assert g<=ub+1e-8
    conf=np.log(1/delta)/(len(y)*t)
    return (vals[0]+g)/len(y)+conf,(vals[0]+ub)/len(y)+conf


if __name__=='__main__':
    rng=np.random.default_rng(51);error=0.
    for _ in range(100):
        n=100;y=rng.uniform(-1,1,n);f=rng.uniform(-1,1,n);g=rng.uniform(-1,1,n);t=.1;D=(y-f)**2-(y-g)**2
        assert np.all(-np.log1p(-t*D)/t<=D+log_coefficient(t)*D*D+1e-10)
        cell=rng.integers(8,size=n);a,b=reference(y,f,cell,3,3,t,.05);assert a<=b+1e-8;error=max(error,b-a)
    print('100 log-envelope and reference-pruning checks passed; max one-pass relaxation gap',error)
