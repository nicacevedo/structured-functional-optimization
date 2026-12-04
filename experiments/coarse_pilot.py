"""Fixed-hierarchy coarse augmentation pilot; NumPy only, no timing claims."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from functools import lru_cache
import numpy as np
N,K,M=31,7,3
@lru_cache(None)
def supports(i,k):
    if k==0:return ((),)
    if i>=N:return ()
    return tuple((i,)+l+r for j in range(k) for l in supports(2*i+1,j) for r in supports(2*i+2,k-1-j))
S={k:np.array(supports(0,k)) for k in (M,K,K+M)}
def dp(weights,budget):
    @lru_cache(None)
    def solve(i,k):
        if k==0:return 0.,()
        if i>=N:return -np.inf,()
        best=(-np.inf,())
        for j in range(k):
            l,ls=solve(2*i+1,j);r,rs=solve(2*i+2,k-1-j)
            v=l+r+weights[i]
            if v>best[0]:best=(v,(i,)+ls+rs)
        return best
    return np.array(solve(0,budget)[1])
def error(x,A,rho,w):
    e=w-x;return .5*(e@e+rho*np.sum((A.T@e)**2))
def refit(x,A,rho,ix):
    w=np.zeros(N);w[ix]=x[ix]; r=A.T@(x-w);Ac=A[ix]
    w[ix]+=Ac@np.linalg.solve(np.eye(A.shape[1])/rho+Ac.T@Ac,r)
    return w
def all_errors(x,A,rho,ix):
    Ax=A[ix]; xx=x[ix]; r=A.T@x-np.einsum('skq,sk->sq',Ax,xx)
    G=np.eye(A.shape[1])/rho+np.einsum('skq,skr->sqr',Ax,Ax)
    sol=np.linalg.solve(G,r[...,None])[...,0]
    return .5*(x@x-np.sum(xx**2,axis=1)+np.sum(r*sol,axis=1))
def main():
    rng=np.random.default_rng(122);maxerr=0.;maxmoment=0.; print('numpy',np.__version__,'support counts', {k:len(v) for k,v in S.items()})
    for q in [1,2]:
        for regime,noise in [('localized',.03),('mixed',.3),('diffuse',None)]:
            for rho in [1.,1000.]:
                rows=[]
                for seed in range(30):
                    raw=rng.normal(size=(N,q))
                    if noise is not None:
                        raw*=noise;raw[[0,1,2]]+=rng.normal(size=(3,q))
                    A=np.linalg.qr(raw)[0];y=rng.normal(size=N);d=rng.normal(size=q)
                    x=y-A@(rho/(1+rho)*(A.T@y-d))
                    C=dp(np.sum(A*A,axis=1),M);V=dp(x*x,K);ix=np.union1d(C,V)
                    wt=x*x; wt[C]+=1+wt.sum();chosen=dp(wt,K+M);assert set(C)<=set(chosen)
                    w=np.zeros(N);w[chosen]=x[chosen];e=x-w;Ac=A[C];G=Ac.T@Ac
                    moment=A.T@e;w[C]+=Ac@np.linalg.solve(G,moment)
                    maxmoment=max(maxmoment,np.linalg.norm(A.T@(w-x)))
                    E=error(x,A,rho,w); R=error(x,A,rho,refit(x,A,rho,chosen))
                    theta=np.linalg.eigvalsh(G)[0]; factor=1/theta
                    Ap=A.copy();Ap[C]=0;Mmat=np.eye(q)/rho+G
                    eps=np.linalg.eigvalsh(Ap@np.linalg.solve(Mmat,Ap.T))[-1]
                    Ebase=.5*(x@x-np.sum(x[V]**2));Ediag=.5*(x@x-np.sum(x[chosen]**2))
                    optK=np.min(all_errors(x,A,rho,S[K]));optT=np.min(all_errors(x,A,rho,S[K+M]))
                    plain=error(x,A,rho,refit(x,A,rho,dp(x*x,K+M)))
                    assert E<=factor*Ebase+1e-8 and R<=(1+eps)*Ediag+1e-8
                    assert R>=optT-1e-8 and optK>=Ebase-1e-8
                    H=np.eye(N)+rho*A@A.T;W=np.eye(N)[:,chosen];ww=W@np.linalg.solve(W.T@H@W,W.T@H@x)
                    maxerr=max(maxerr,abs(R-error(x,A,rho,ww)))
                    rows.append([theta,factor,R/optK,R/optT,plain/optT,E/optK,(1+eps),len(ix),R/plain])
                z=np.array(rows); print(q,regime,rho,'medians',np.round(np.median(z,axis=0),4),'worst_vs_k',round(z[:,2].max(),4),'worst_same_budget',round(z[:,3].max(),4),'beat_k',int(np.sum(z[:,2]<=1+1e-9)), 'beat_plain',int(np.sum(z[:,8]<1-1e-9)))
    print('max dense error',maxerr,'max moment residual',maxmoment)
if __name__=='__main__':main()
