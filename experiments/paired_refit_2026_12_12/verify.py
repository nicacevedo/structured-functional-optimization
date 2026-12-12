"""Exact anchor identity, finite-scalar enumeration, and input contract checks."""
from fractions import Fraction as F
from itertools import combinations
import numpy as np,pandas as pd
from sympy import Matrix,diag,Rational
from exact_action import action,scalar_interval,RS
from pathlib import Path
OUT=Path(__file__).parent

def verify():
 rng=np.random.default_rng(41782);rows=[]
 for j in range(200):
    s=int(rng.integers(2,10));d=int(rng.integers(1,6));B=Matrix(rng.integers(-2,3,(s,d)).tolist());cols=B.rref()[1];C=B[:,list(cols)] if cols else Matrix.zeros(s,0);w=rng.integers(1,7,s);W=diag(*[Rational(int(x),int(sum(w))) for x in w]);r=Matrix(rng.integers(-4,5,(s,1)).tolist())/4;theta=Matrix(rng.integers(-3,4,(d,1)).tolist())/4;v=B*theta;g=Matrix(rng.integers(-3,4,(s,1)).tolist())/4
    def gap(y):
        if not cols:return Rational(0)
        c=C.T*W*y;return (c.T*(C.T*W*C).inv()*c)[0]
    def gain(v):return (2*r.T*W*v-v.T*W*v)[0]
    q=gap(r);s0=gap(r-v);z=((r-g).T*W*(r-g)-(r-v).T*W*(r-v))[0];assert q==gain(v)+s0 and q-gain(g)==z+s0 and s0>=0
    rows.append(dict(case=j,rows=s,columns=d,rank=len(cols),gap=float(q),remainder=float(s0),identity=True))
 pd.DataFrame(rows).to_csv(OUT/'anchor_verification.csv',index=False)
 # Exhaustively enumerate fixed small scalar populations for both SRS one-sided tails.
 out=[]
 for j in range(24):
    P=int(rng.integers(4,9));n=[2,P-1,P][j%3];z=rng.integers(-3,4,P)*RS**2//4;truth=F(sum(map(int,z)),P*RS**2);fail={k:[0,0] for k in ('kl','variance')};cnt=0
    for inds in combinations(range(P),n):
        a=z[list(inds)];N=np.ones(n,np.int64);Y=np.zeros(n,np.int64);cnt+=1
        for k in fail:
            l,u=scalar_interval(N,Y,a,a,-RS**2,RS**2,F(1,20),P,k);fail[k][0]+=l>truth;fail[k][1]+=u<truth
    for k,(l,u) in fail.items():
        assert F(l,cnt)<=F(1,20) and F(u,cnt)<=F(1,20);out.append(dict(case=j,P=P,n=n,subsets=cnt,method=k,lower_failure=l,upper_failure=u))
 pd.DataFrame(out).to_csv(OUT/'scalar_verification.csv',index=False)
 Z=np.ones((2,1),np.int64);N=np.ones(2,np.int64);Y=np.zeros(2,np.int64);r=np.array([0,1],np.int64);v=np.zeros(2,np.int64)
 tests=[dict(Z=Z.astype(float)),dict(N=np.array([-1,3])),dict(N=np.array([0,1])),dict(Y=np.array([2,0])),dict(lo=np.array([0,RS+1])),dict(g=np.array([0,RS]),caps=(0,0,0)),dict(P=1),dict(L=0),dict(delta=F(1)),dict(v=np.array([0.,0.]))]
 args=dict(Z=Z,N=N,Y=Y,lo=r,hi=r,v=v,g=v,L=1,caps=(0,0,0))
 for patch in tests:
    try:action(**(args|patch))
    except ValueError:pass
    else:raise AssertionError(patch)
 print('200 exact anchor identities; 24 finite scalar populations; 10 invalid input checks')
if __name__=='__main__':verify()
