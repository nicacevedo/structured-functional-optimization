"""Exact finite-pool midpoint action certificate on frozen integer-grid actions.
All covariates/feature rows known. SRS of distinct labeled row identifiers.
Numerical guarantee applies to the declared integer-grid f,g and exact B.
"""
import os,sys,math
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from fractions import Fraction as F
from pathlib import Path
from sympy import Matrix
import numpy as np,pandas as pd
OUT=Path(__file__).parent
sys.path[:0]=[str(OUT/'deps'),str(OUT/'deps'/'dependencies')]
from verified_pooled import exact_columns,log_up,sqrt_up
from benchmark import actions
from statsmodels.datasets import randhie
RS=65536

def frac(x):return F(int(x.p),int(x.q))
def prep(B,f,g):
    B=np.asarray(B);f=np.asarray(f);g=np.asarray(g)
    if B.ndim!=2 or B.dtype.kind not in 'iu' or any(a.ndim!=1 or a.dtype.kind not in 'iu' or len(a)!=len(B) for a in (f,g)):raise ValueError('integer-grid inputs')
    if np.any(B>1) or (B.dtype.kind=='i' and np.any(B< -1)):raise ValueError('signed/indicator leaf basis required')
    P=len(B);X=B[:,exact_columns(B)].astype(object);f=f.astype(object);g=g.astype(object);d=X.shape[1]
    if P<2 or d<1 or any(not 0<=int(z)<=RS for z in f):raise ValueError('contract')
    I=Matrix((X.T@X).tolist()).inv();inv=[[frac(I[i,j]) for j in range(d)] for i in range(d)];den=math.lcm(*(z.denominator for row in inv for z in row));J=np.array([[int(z*den) for z in row] for row in inv],object)
    vn=X@(J@(X.T@g));hn=den*g-vn;Hden=den*RS
    assert all(int(z)==0 for z in X.T@hn)
    h2=F(int(hn@hn),P*Hden**2);hm=F(max(abs(int(z)) for z in hn),Hden)
    # exact full-pool covariance G inverse = P*J/den
    K=max(F(P*int(row@J@row),den) for row in np.unique(np.asarray(X,dtype=np.int64),axis=0).astype(object))
    C0=[F(int(z),P*2*Hden) for z in X.T@(den*(RS-2*f)-2*vn)]
    Z0=h2-F(int(hn@(RS-2*f)),P*Hden*RS) # orthogonality removes v_g
    return dict(X=X,P=P,J=J,den=den,hn=hn,Hden=Hden,h2=h2,hm=hm,K=K,C0=C0,Z0=Z0,f=f,g=g)

def evaluate(m,idx,Y,delta=F(1,20),joint_interval=False):
    idx=np.asarray(idx);Y=np.asarray(Y);P=m['P'];n=len(idx)
    if idx.dtype.kind not in 'iu' or len(np.unique(idx))!=n or any(int(i)<0 or int(i)>=P for i in idx) or not n>=2 or Y.ndim!=1 or len(Y)!=n or not np.isin(Y,[0,1]).all():raise ValueError('distinct row identifiers and binary labels required')
    if not isinstance(delta,F) or not 0<delta<1:raise ValueError('confidence contract')
    X=m['X'];e=2*Y.astype(object)-1
    c=np.array([v+F(int(z),2*n) for v,z in zip(m['C0'],X[idx].T@e)],object)
    Q=F(P,m['den'])*(c@m['J']@c);Z=m['Z0']-F(int(m['hn'][idx]@e),n*m['Hden']);D=Q+Z
    if n==P:return dict(paired=D,joint=D,lower=D,plugin=D,UQ=Q)
    eta=delta/(3 if joint_interval else 2);l=log_up(1/eta);tv=l*F(min(n,P-n),n*n);t=l/n
    root=sqrt_up(Q)+sqrt_up(tv/2)+sqrt_up(m['K'])*t/3;UQ=root*root
    penZ=sqrt_up(2*m['h2']*tv)+2*m['hm']*t/3
    penJ=sqrt_up(2*(UQ+m['h2'])*tv)+2*(sqrt_up(m['K'])*root+m['hm'])*t/3
    return dict(paired=UQ+Z+penZ,joint=D+penJ,lower=Z-penZ,plugin=D,UQ=UQ)

def independent_truth(B,f,g,y):
    # Direct original residual projection, no anchor or auxiliary estimator.
    X=B[:,exact_columns(B)].astype(object);P=len(B);r=RS*np.asarray(y,dtype=object)-np.asarray(f,dtype=object);gg=np.asarray(g,dtype=object)
    G=Matrix((X.T@X).tolist());c=Matrix([int(x) for x in X.T@r]);q=frac((c.T*G.inv()*c)[0])/ (P*RS*RS)
    return q+F(int(gg@gg-2*r@gg),P*RS*RS)

def main():
    z=randhie.load_pandas();X=np.asarray(z.exog);y=np.asarray(z.endog>0,int);rows=[]
    for seed in [101,203,307]:
      rng=np.random.default_rng(seed+512);ix=rng.permutation(len(y));tr,au=ix[:6000],ix[6000:];P=len(au)
      for nt in [4,32]:
        B,_,_,f,v,g,_=actions(X,tr,y[tr],seed,nt);B=B[au];f=np.rint(f[au]*RS).astype(np.int64);v=np.rint(v[au]*RS).astype(np.int64);g=np.rint(g[au]*RS).astype(np.int64);yy=y[au]
        for kind,gg in [('trained',g),('reverse',2*v-g)]:
          m=prep(B,f,gg);truth=independent_truth(B,f,gg,yy);assert evaluate(m,np.arange(P),yy)['plugin']==truth;
          for n in [2048,4096,8192,P]:
            for rep in range(10 if n<P else 1):
              j=rng.choice(P,n,replace=False);a=evaluate(m,j,yy[j]);b=evaluate(m,j,yy[j],joint_interval=True);assert a['paired']>=truth and a['joint']>=truth and b['lower']<=truth<=b['joint'];rows.append(dict(seed=seed,trees=nt,action=kind,n=n,rep=rep,D=float(truth),paired=float(a['paired']),joint=float(a['joint']),joint_lo=float(b['lower']),joint_hi=float(b['joint']),covered=True))
        pd.DataFrame(rows).to_csv(OUT/'exact_known_pool.csv',index=False);print(seed,nt,'done',flush=True)
    print('exact audited draws',len(rows),flush=True)
if __name__=='__main__':main()
