"""Rank-one coupling in a fixed binary hierarchy of 31 orthonormal contrasts.
Exact enumeration is only for validation; DP gives the separable pricing oracle.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from functools import lru_cache

N=31; K=7
@lru_cache(None)
def supports(i,k):
    if k==0:return ((),)
    if i>=N:return ()
    return tuple((i,)+l+r for j in range(k) for l in supports(2*i+1,j) for r in supports(2*i+2,k-1-j))
S=np.array(supports(0,K))

def gain(b,a,ix):
    u=b[ix];v=a[ix];return .5*(np.sum(u*u,axis=-1)-np.sum(u*v,axis=-1)**2/(1+np.sum(v*v,axis=-1)))

def dp(weights):
    @lru_cache(None)
    def f(i,k):
        if k==0:return 0.,()
        if i>=N:return -np.inf,()
        best=(-np.inf,())
        for j in range(k):
            l,ls=f(2*i+1,j);r,rs=f(2*i+2,k-1-j);v=l+r+weights[i]
            if v>best[0]:best=(v,(i,)+ls+rs)
        return best
    return f(0,K)

def dual(b,a):
    seen=[]; upper=np.inf
    def calc(t):
        nonlocal upper
        v,s=dp((b+a*t)**2); ix=np.array(s);seen.append(ix); val=.5*(t*t+v);upper=min(upper,val); return t+np.dot(a[ix],b[ix]+a[ix]*t)
    lo,hi=-1.,1.
    while calc(lo)>0:lo*=2
    while calc(hi)<0:hi*=2
    for _ in range(45):
        mid=(lo+hi)/2
        if calc(mid)>0:hi=mid
        else:lo=mid
    return upper,max(gain(b,a,ix) for ix in seen)

def greedy(b,a):
    s=[]; candidates={0}
    for _ in range(K):
        j=max(candidates,key=lambda j:gain(b,a,np.array(s+[j]))); s.append(j);candidates.remove(j); candidates.update(x for x in [2*j+1,2*j+2] if x<N)
    return gain(b,a,np.array(s))

if __name__=='__main__':
    rng=np.random.default_rng(19);print('supports',len(S),'n',N,'budget',K)
    for strength in [.1,1,10,100]:
        for aligned in [False,True]:
            rows=[]
            for _ in range(30):
                b=rng.normal(size=N); a=(b+.2*rng.normal(size=N) if aligned else rng.normal(size=N))*strength/np.sqrt(N)
                opt=max(gain(b,a,S)); ub,rec=dual(b,a); base=gain(b,a,np.array(dp(b*b)[1])); gr=greedy(b,a)
                assert ub>=opt-1e-8 and rec<=opt+1e-8
                rows.append([(ub-opt)/opt,rec/opt,base/opt,gr/opt])
            z=np.array(rows); print(strength,aligned,'median gap/recover/separable/greedy',np.round(np.median(z,axis=0),5),'worst gap',round(z[:,0].max(),5),'worst recover',round(z[:,1].min(),5),'worst greedy',round(z[:,3].min(),5),'certified',int(np.sum(z[:,0]<1e-8)),'recovered',int(np.sum(z[:,1]>1-1e-8)),flush=True)
