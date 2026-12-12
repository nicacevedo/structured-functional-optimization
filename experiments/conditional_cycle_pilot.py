"""Exploratory null pilot for the lower-envelope conditional certificate.
Python 3, numpy, scipy. Run: python conditional_cycle_pilot.py
Synthetic uniform even cycles, independent +/-1 residuals; 1000 repetitions.
"""
import numpy as np
from scipy.stats import beta

def upper(T,a,b):
    z=np.maximum(T,0)
    return z+a/2+np.sqrt(a*z+a*a/4+b)

def lower_counts(counts,total,eta):
    return np.nan_to_num(beta.ppf(eta/counts.shape[1],counts,total-counts+1),nan=0.)

def pilot(n,d,m,reps=1000):
    rng=np.random.default_rng(20261211+n+d+m)
    s=d+1; w=np.full(s,1/s); z=np.r_[np.ones(d),-1.]
    N=rng.multinomial(n,w,size=reps)
    R=2*rng.binomial(N,.5)-N
    mu=np.divide(R,N,out=np.zeros_like(R,dtype=float),where=N>0)
    u=np.divide(R**2-N,N*(N-1),out=np.zeros_like(R,dtype=float),where=N>1)
    def bound(q,delta):
        mask=(q>0); allobs=mask.all(axis=1)
        invq=np.divide(1,q,out=np.zeros_like(q),where=mask)
        invden=np.divide(1,invq.sum(axis=1),out=np.zeros(reps),where=allobs)
        # K=diag(q)-zz^T/sum(1/q) on an intact cycle; diagonal otherwise.
        T=(q*u).sum(axis=1)-invden*((mu*z).sum(axis=1)**2+(u-mu**2).sum(axis=1))
        rank=mask.sum(axis=1)-allobs
        k=(1-delta)/delta
        mass=1-q.sum(axis=1)
        U=np.minimum(1,upper(T,4*k/n,4*k*rank/n**2)+mass)
        return np.median(U),np.median(mass),np.quantile(U,.9)
    obs=N/n
    source=N if m==0 else rng.multinomial(m,w,size=reps)
    q=np.where(N>=2,np.minimum(obs,lower_counts(source,n if m==0 else m,.01)),0)
    q_oracle=np.where(N>=2,np.minimum(obs,w),0)
    # Exact known-geometry kernel for a uniform cycle: s I - z z^T.
    Tknown=(s*(R**2).sum(axis=1)-(R*z).sum(axis=1)**2-(s-1)*n)/(n*(n-1))
    Uknown=np.minimum(1,upper(Tknown,4*19/n,2*19*d/(n*(n-1))))
    return (*bound(q,.04),*bound(q_oracle,.05),np.median(Uknown))

if __name__=='__main__':
    print('n,d,m,median_U,median_mass,p90_U,oracle_q_median_U,oracle_q_median_mass,oracle_q_p90_U,known_geometry_median_U')
    for d in [63,255]:
        for n in [4096,16384]:
            for m in [0,65536,262144]:
                print(n,d,m,*(f'{v:.6f}' for v in pilot(n,d,m)),sep=',')
