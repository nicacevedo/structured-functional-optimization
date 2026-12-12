"""Shared fixed-optimizer event and SRS finite-population quadratic bound.
Exact rational arithmetic for integer aggregates. Training-frozen full frame,
valid global cap, iid or uniform SRS from fixed population; no cluster extrapolation.
Each returned portfolio is jointly valid at total, conditional on training.
"""
import numpy as np
from math import isqrt
from fractions import Fraction as F
from sympy import Matrix
from frozen_frame import spectral, pd_integer
from verified_pooled import bounded_kl, sqrt_up, log_up

def fpc_variance_factors(P,n):
    if P is None:return F(1),F(1)
    return F(P-n,P-1), F((P-n)*(P-n-1),(P-2)*(P-3))

def fp_quad(T,ell,u,tr,d,n,eta,P=None):
    """T unbiased for Q; return Q upper. Norm(y)<=1. P>=4, n>=2."""
    f1,f2=fpc_variance_factors(P,n)
    c=F(1) if P is None else F(P-1,P-2)
    v=min(d*u*u,u*tr)
    # Minkowski over centered kernel and linear correction, conservative sum of SDs.
    a=2*c*sqrt_up(f1*u/n)
    b=F(0) if P is None else c*sqrt_up(f1*tr/n)/(P-1)
    b+=sqrt_up(2*f2/F(n*(n-1)))*(sqrt_up(v) if P is None else sqrt_up(F(P-1,P)*v)+2*sqrt_up(tr)/P)
    k=sqrt_up((1-eta)/eta);a*=k;b*=k
    z=max(F(0),T+b);root=(a+sqrt_up(a*a+4*z))/2
    return root*root

def shared(B,N,V,R,R2,L,RS=65536,total=F(1,40),P=None,rounding=F(1,1<<17)+F(1,1<<52),quad=True):
    """Two simultaneous upper bounds via SAME fixed normalized population optimizer.
    Optional U-stat adds one event (trace bound is deterministic <= min(1,d*u)).
    For SRS, N and V disjoint labeled and extra covariate subsets of same random sample.
    P=None iid, else known fixed finite population count. No independent sample assumption between bounds.
    """
    B=np.asarray(B);arr=list(map(np.asarray,(N,V,R,R2)))
    if B.ndim!=2 or B.dtype.kind not in 'iu' or not B.shape[1] or any(x.ndim!=1 or x.dtype.kind not in 'iu' or len(x)!=len(B) for x in arr):raise ValueError('integer aligned inputs required')
    if not(isinstance(L,int) and L>0 and isinstance(RS,int) and 0<RS<=65536 and isinstance(total,F) and 0<total<1 and isinstance(rounding,F) and rounding>=0):raise ValueError('bad contract')
    B=B.astype(object);N,V,R,R2=[a.astype(object) for a in arr];n=int(sum(N));M=n+int(sum(V));d=B.shape[1]
    if any(k<0 or v<0 or abs(r)>k*RS or not 0<=r2<=k*RS*RS or r*r>k*r2 for k,v,r,r2 in zip(N,V,R,R2)):raise ValueError('bad statistics')
    if P is not None and (not isinstance(P,int) or P<4 or M>P):raise ValueError('bad population size')
    if n<2 or M>10**7 or any(sum(int(x)**2 for x in row)>L for row in B):return dict(mean=F(1),projection=F(1),quadratic=F(1),portfolio=F(1),ell=F(0))
    H=B.T@((N+V)[:,None]*B);Hn=B.T@(N[:,None]*B);A=B.T@(R2[:,None]*B);z=B.T@R;zz=sum(int(x)**2 for x in z);traceA=sum(int(A[i,i]) for i in range(d));den=n*RS*RS*L
    # Shared events: curvature, moment spectral norm, h^2, rh, optional U-stat tail.
    eta=total/(5 if quad else 4)
    sh=spectral(H,M*L,False);sa=spectral(A,den,True)
    ell=bounded_kl(sh,M,eta,False);u=bounded_kl(sa,n,eta,True)
    if P is not None:
        ell=max(ell,F(M,P)*sh);u=min(u,F(n,P)*sa+F(P-n,P))
    if ell<=0:return dict(mean=F(1),projection=F(1),quadratic=F(1),portfolio=F(1),ell=F(0))
    k=1/ell;log=log_up(1/eta);t=log/n
    # Complement is a deterministic sampling-design choice, not outcome selection.
    if P is not None and 2*n>P:
        tvar=log*F(P-n,n*n);tnorm=tvar;range_norm=F(1)
    else:tvar=t;tnorm=t;range_norm=k-1
    if P==n:tvar=tnorm=t=F(0)
    norm2=1+sqrt_up(2*(k-1)*tnorm)+range_norm*t/3
    moment=sqrt_up(2*u/ell*tvar)+(sqrt_up(k)+1)*t/3
    mean=min(F(1),(sqrt_up(F(zz,n*n*RS*RS*L)/ell)+moment+rounding)**2)
    projection=F(1)
    if pd_integer(Hn):
        v=Matrix([int(x) for x in z]);a=(v.T*Matrix(Hn.tolist()).inv()*v)[0];emp=F(int(a.p),int(a.q)*n*RS*RS)
        projection=min(F(1),(sqrt_up(emp*norm2)+moment+rounding)**2)
    quadratic=F(1)
    if quad:
        T=F(zz-traceA,n*(n-1)*RS*RS*L)
        if P is not None:T=F(P-1,P)*T+F(traceA,P*den)
        q=fp_quad(T,ell,u,min(F(1),d*u),d,n,eta,P)
        quadratic=min(F(1),(sqrt_up(q/ell)+rounding)**2)
    return dict(mean=mean,projection=projection,quadratic=quadratic,portfolio=min(mean,projection,quadratic),ell=ell)

def finite_deterministic(B,N,R,RS,P,rounding=F(1,1<<17)+F(1,1<<52)):
    """No confidence expenditure; requires actual distinct sampled row IDs upstream.
    Exact labeled-span reduction; positive-count rows only. On a census yields exact
    rounded target even with singular full-frame geometry. For bounded residuals.
    """
    B=np.asarray(B);N=np.asarray(N);R=np.asarray(R)
    if B.ndim!=2 or B.dtype.kind not in 'iu' or any(a.ndim!=1 or a.dtype.kind not in 'iu' or len(a)!=len(B) for a in (N,R)):raise ValueError('integer aligned inputs required')
    if not (isinstance(P,int) and P>0 and isinstance(RS,int) and RS>0 and isinstance(rounding,F) and rounding>=0):raise ValueError('bad parameters')
    if any(int(k)<0 or abs(int(v))>int(k)*RS for k,v in zip(N,R)):raise ValueError('bad stats')
    n=sum(map(int,N));
    if n>P:raise ValueError('sample exceeds population')
    if n==0:return F(1)
    # On observed labeled rows, exact independent columns preserve all feasible predictions.
    keep=N>0;X=B[keep].astype(object);Ns=N[keep].astype(object);Rs=R[keep].astype(object)
    from verified_pooled import exact_columns
    piv=exact_columns(B[keep]);E=F(0)
    if len(piv):
        X=X[:,piv];G=Matrix((X.T@(Ns[:,None]*X)).tolist());c=Matrix([int(x) for x in X.T@Rs]);e=(c.T*G.inv()*c)[0];E=F(int(e.p),int(e.q)*P*RS*RS)
    return min(F(1),(sqrt_up(E+F(P-n,P))+rounding)**2)
