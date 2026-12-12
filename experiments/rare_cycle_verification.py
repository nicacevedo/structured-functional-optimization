"""Reproduce the rare-cycle, edge-insertion and conditional U-statistic checks.
Python 3, numpy, scipy. Run: python rare_cycle_verification.py
All inputs synthetic; no private data. These are numerical sanity checks, not proof.
"""
import numpy as np
from scipy.stats import binom, beta
from scipy.optimize import brentq

def gap(B,w,mu):
    X=np.sqrt(w)[:,None]*B
    y=np.sqrt(w)*mu
    v=np.linalg.lstsq(X,y,rcond=None)[0]
    return float(np.dot(X@v,X@v)),v

def cycle(L):
    B=np.zeros((L+1,L+1))
    for i in range(L): B[i,i]=1; B[i,i+1]=-1
    B[L,0]=1; B[L,L]=-1
    return B

def formula(L,p): return (1-p)**2/(1-p+p*L**2)

def lower_n(L,p0,p1,delta=.05,gamma=.05):
    return np.log(1/(delta+gamma))/-np.log1p(-abs(p0-p1))

def cycle_checks():
    print('L,small_gap,large_gap,TV_lower_N,N_test,power')
    err=0.
    for L in [7,15,31,63,127,255,511]:
        p0,p1=9/L**2,1/L**4
        if L<=127:
            B=cycle(L); mu=np.r_[np.ones(L),0.]
            for p in [p0,p1,1/(L+1),.2]:
                v,_=gap(B,np.r_[np.full(L,(1-p)/L),p],mu)
                err=max(err,abs(v-formula(L,p)))
        threshold=brentq(lambda p:formula(L,p)-.25,0,1)
        N=2*L**2
        k=int(binom.isf(.05,N,threshold))+1
        power=binom.sf(k-1,N,p0)
        print(f'{L},{formula(L,p0):.8f},{formula(L,p1):.8f},{lower_n(L,p0,p1):.3f},{N},{power:.8f}')
    assert err<1e-8
    print('cycle max absolute error',err)

def random_checks():
    rng=np.random.default_rng(20261211)
    err=0.; maxviol=0.; ve=0.
    for _ in range(500):
        a,b=4,5
        edges=[(i,a+j) for i in range(a) for j in range(b)]
        B=np.zeros((len(edges),a+b))
        for i,(u,v) in enumerate(edges):B[i,u]=1;B[i,v]=-1
        w=np.exp(rng.uniform(-8,0,len(edges)));w/=w.sum()
        mu=rng.uniform(-1,1,len(edges))
        idx=rng.integers(len(edges)); w0=w.copy();w0[idx]=0
        d0,t=gap(B,w0,mu); d1,t1=gap(B,w,mu)
        R=B[idx]@np.linalg.pinv(B.T@(w0[:,None]*B))@B[idx]
        rhs=d0+w[idx]*mu[idx]**2-w[idx]*(mu[idx]-B[idx]@t)**2/(1+w[idx]*R)
        err=max(err,abs(d1-rhs))
        maxviol=max(maxviol,abs(B@t1).max()-(a+b-1))
        q=w*rng.uniform(0,1,len(w));dq,_=gap(B,q,mu)
        ve=max(ve,d1-dq-(1-q.sum()))
    assert err<1e-8 and maxviol<1e-8 and ve<1e-8
    print('500 random weighted graphs: insertion max error',err,'range violation',maxviol,'lower-envelope violation',ve)

def conditional_checks():
    rng=np.random.default_rng(20261212)
    max_err=0.; max_ratio=0.
    # Exact expectation/variance using independent +/-1 residuals with arbitrary means.
    for _ in range(500):
        a,b=3,4; E=a*b
        B=np.zeros((E,a+b))
        for e in range(E):B[e,e//b]=1;B[e,a+e%b]=-1
        N=rng.integers(2,13,E);n=N.sum();q=N/n*rng.uniform(.1,1,E)
        X=np.sqrt(q)[:,None]*B; H=X@np.linalg.pinv(X)
        K=np.sqrt(q)[:,None]*H*np.sqrt(q)[None,:]
        mu=rng.uniform(-1,1,E); cell=np.repeat(np.arange(E),N); t=mu[cell]
        F=K[cell[:,None],cell[None,:]]/(N[cell[:,None]]*N[cell[None,:]])
        same=cell[:,None]==cell[None,:]
        F[same]*=(N[cell[:,None]]/(N[cell[:,None]]-1)*np.ones((1,n)))[same]
        np.fill_diagonal(F,0)
        target=mu@K@mu; expectation=t@F@t
        sig=1-t*t
        variance=4*np.dot(sig,(F@t)**2)+2*np.sum(F*F*sig[:,None]*sig[None,:])
        rank=np.linalg.matrix_rank(X); bound=4*target/n+4*rank/n**2
        max_err=max(max_err,abs(expectation-target));max_ratio=max(max_ratio,variance/bound)
    assert max_err<1e-10 and max_ratio<=1+1e-10
    print('500 conditional quadratic checks: max expectation error',max_err,'max exact variance/bound',max_ratio)

if __name__=='__main__':
    cycle_checks();random_checks();conditional_checks()
