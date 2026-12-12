"""Fixed-frame leverage transfer for conditional empirical-design gaps.
Exact rational reference, conditional on independent training. Requires known
integer basis for full declared space and deterministic ||phi||^2<=L globally.
Same labels used for energy, design and conditional quadratic inference; union.
"""
from factorized import *

def leverage_upper(B,N,V,R,R2,RS=1<<16,L=None,total=F(1,40),Q=1<<24,rounding=F(1,1<<17)+F(1,1<<52)):
    # B fixed frame (not chosen from audit), all rows supplied here; support need not be enumerated in real use if L known.
    if not (isinstance(total,F) and 0<total<1 and isinstance(RS,int) and 0<RS<=1<<16 and isinstance(Q,int) and 0<Q<=1<<30 and isinstance(rounding,F) and rounding>=0 and isinstance(L,(int,F)) and L>0):raise ValueError('invalid parameter contract')
    B=np.asarray(B);N,V,R,R2=map(np.asarray,(N,V,R,R2))
    if B.ndim!=2 or B.dtype.kind not in 'iu' or B.shape[1]==0 or any(x.ndim!=1 or x.dtype.kind not in 'iu' or len(x)!=len(B) for x in (N,V,R,R2)):raise ValueError('integer aligned statistics required')
    if any(int(k)<0 or int(v)<0 or abs(int(r))>int(k)*RS or not 0<=int(r2)<=int(k)*RS*RS or int(r)**2>int(k)*int(r2) for k,v,r,r2 in zip(N,V,R,R2)):raise ValueError('invalid statistics')
    n=sum(map(int,N));M=n+sum(map(int,V));L=F(L);d=B.shape[1]
    if n<2 or M>10**7 or any(sum(int(x)**2 for x in row)>L for row in B):return F(1),None
    N=N.astype(np.int64);V=V.astype(np.int64);R=R.astype(np.int64);R2=R2.astype(np.int64);C=N+V
    # Fixed population minimum eigenvector: observed Gershgorin lower <= empirical min <= empirical Rayleigh quotient.
    X=B.astype(object);G=X.T@(C.astype(object)[:,None]*X);lo=max(0,min(2*G[i,i]-sum(abs(v) for v in G[i]) for i in range(d)))
    eta=total/8;lam=L*bounded_kl(F(int(lo),M)/L,M,eta,False,Q)
    if lam<=0:return F(1),None
    k=L/lam
    if k<1:return F(1),None
    # Direct empirical-design gap: no lower population weights needed. Upper relaxation when omitted or rounding-down weights.
    a=np.array([int(c)*Q//M if N[i]>=2 else 0 for i,c in enumerate(C)],np.int64);ix=np.flatnonzero(a>0)
    T=v=be=cap2=F(0)
    if len(ix):
        diag,W,den,infl,_=safe_factor(B[ix],a[ix],a[ix],Q)
        T,v,be,cap2=factor_stats(diag,W,den,N[ix],R[ix],R2[ix],RS,a[ix],Q,infl)
    ell=log_up(F(2)/(total/2));z=max(F(0),T+sqrt_up(2*v*ell)+sqrt_up(cap2)*ell);h=8*be*ell
    Uj=min(F(1),z+h/2+sqrt_up(h*z+h*h/4)+1-F(int(a.sum()),Q))
    # Bound R_ref<=E[r^2]. All targets refer to rounded residual law.
    risk=bounded_kl(F(sum(map(int,R2)),n*RS*RS),n,eta,True,Q)
    t=log_up(1/eta)/M
    # Bernstein for fixed normalized population optimizer h: E h^2=1, |h|^2<=k.
    norm2=1+sqrt_up(2*(k-1)*t)+(k-1)*t/3
    moment=sqrt_up(2*k*risk*t)+(sqrt_up(k)+1)*t/3
    U=min(F(1),(sqrt_up(Uj*norm2)+moment+rounding)**2)
    return U,dict(k=float(k),emp_upper=float(Uj),risk_upper=float(risk))
