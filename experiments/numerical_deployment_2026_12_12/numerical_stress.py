"""Exact rational operator checks and fault injection, fixed seeds."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import time,math
import numpy as np,pandas as pd
from scipy.linalg import qr
from scipy.stats import beta
import sympy as sp
from verified_pooled import *
from pathlib import Path
OUT=Path(__file__).parent

def psd(A):
    # Exact rational Schur complement, no eigenvalue tolerance.
    A=sp.Matrix(A)
    while A.rows:
        x=A[0,0]
        if x<0:return False
        v=A[1:,0];tail=A[1:,1:]
        if x==0:
            if any(v):return False
            A=tail
        else:A=tail-v*v.T/x
    return True

def exact_K(B,a,q,Q):
    D=sp.diag(*map(int,q));W=sp.diag(*map(int,a));ix=np.flatnonzero(q>0)
    if not len(ix):return W/Q
    piv=exact_columns(B[ix]);X=sp.Matrix(B[:,piv].tolist())
    return (W-D+D*X*(X.T*D*X).inv()*X.T*D)/Q if len(piv) else (W-D)/Q

def stress():
    rng=np.random.default_rng(98213);rec=[];Q=1<<24
    for scenario in ('ordinary','scaled','near_dependent','rare','fault_injected'):
        for rep in range(60):
            s=8;d=4;B=rng.integers(-2,3,size=(s,d),dtype=np.int64);B[:,0]=1
            if scenario=='scaled':B=B*np.array([1,10**3,10**6,10**9],dtype=np.int64)
            if scenario=='near_dependent':B[:,3]=10**9*B[:,1]+B[:,3]
            B=np.c_[B,B[:,0]+B[:,1],B[:,2]]
            p=rng.dirichlet(np.ones(s));a=np.maximum(1,(p*Q*.8).astype(int));q=np.maximum(1,(a*.9).astype(int))
            if scenario=='rare':q[0]=1;q[1]=2
            q=np.minimum(q,a);t=time.perf_counter();K,den,infl,state=safe_block(B,a,q,Q,scenario=='fault_injected');secs=time.perf_counter()-t
            A=sp.Matrix(K.tolist())/den;E=exact_K(B,a,q,Q);cap=sp.diag(*map(int,a))*sp.Rational(infl.numerator,infl.denominator)/Q
            assert psd(A-E) and psd(cap-A) and psd(A)
            r=rng.uniform(-1,1,s);Af=np.array(A,float);Ef=np.array(E,float);delta=float(r@(Af-Ef)@r)
            cols=modular_columns(B);exact_rank=len(exact_columns(B));assert cols is None or len(cols)==exact_rank
            rec.append(dict(scenario=scenario,rep=rep,state=state,inflation=float(infl),exact_psd_verified=True,excess_gap=delta,seconds=secs,modular_ok=cols is not None))
    pd.DataFrame(rec).to_csv(OUT/'numerical_operator_stress.csv',index=False)
    print(pd.DataFrame(rec).groupby('scenario').agg({'inflation':['max','median'],'excess_gap':['max','median'],'seconds':'median'}))
    rec=[]
    for M in [2,10,100,1024,4096,20480,81920]:
        ks=np.unique(np.r_[np.arange(2,min(101,M+1)),np.geomspace(2,M,100).astype(int),M])
        for k in ks:
            j=lower_int(M,int(k));assert cher_ok(M,int(k),j,Q,F(1,100));cp=beta.ppf(.01*k/M,k-1,M-k+1)
            assert j/Q<=cp+1e-10
            rec.append(dict(M=M,k=k,verified_lower=j/Q,cp=cp,ratio=(j/Q)/cp))
    pd.DataFrame(rec).to_csv(OUT/'numerical_probability_stress.csv',index=False);print('prob thresholds',len(rec))
    # Modular span reconstruction must reject fractional/nonrepresentable coefficients.
    B=np.array([[2,1],[4,2],[6,3]],np.int64);assert modular_columns(B) is None and len(exact_columns(B))==1
    # Unlucky modulus inside allowed entry range: determinant divisible by prime.
    B=np.array([[257,1],[14,255]],np.int64) # det=65521 exactly
    assert round(np.linalg.det(B))==65521 and modular_columns(B) is None and len(exact_columns(B))==2
    # Log / sqrt bounds checked against high precision; algebraic proof is exact series.
    import mpmath as mp;mp.mp.dps=90
    maxwidth=0
    for i in range(1000):
        x=int(rng.integers(1,2**50));y=int(rng.integers(1,2**50));l,u=log_bounds(x,y);z=mp.log(mp.mpf(x)/y)*SLOG
        assert l<=z<=u;maxwidth=max(maxwidth,u-l)
        f=F(x,y);r=sqrt_up(f);assert r*r>=f
    print('1000 log/sqrt checks, maximum log interval width',maxwidth/SLOG)
if __name__=='__main__':stress()
