"""Exact integer checks of spectral proposals and threshold group caps."""
import numpy as np,pandas as pd
from itertools import product,combinations
from pathlib import Path
from frozen_frame import pd_integer,global_cap,spectral,F
from sympy import Matrix
rng=np.random.default_rng(667012);rows=[]
for i in range(300):
 d=int(rng.integers(2,9));B=rng.integers(-5,6,(d+3,d),dtype=np.int64);H=B.T@B;den=int(np.trace(H));lo=spectral(H,den,False);hi=spectral(H,den,True);A=Matrix(H.tolist());E=Matrix.eye(d)
 assert (A-lo*den*E).is_positive_semidefinite and (hi*den*E-A).is_positive_semidefinite
 # Inject negative shift: exact test cannot accept negative definite matrix.
 assert not pd_integer(-H-np.eye(d,dtype=int))
 rows.append(dict(kind='spectral',case=i,d=d,ok=True))
for i in range(120):
 # 6^5=7776 possible patterns: force pairwise cap, plus some exact small cases.
 sizes=[int(rng.integers(1,4)) for j in range(3)] if i<60 else [5]*5;d=1+sum(sizes);S=rng.integers(-3,4,(d,4));groups=[];start=1
 for k in sizes:groups.append(list(range(start,start+k)));start+=k
 cap=global_cap(S,groups);states=[]
 for g in groups:
  a=-S[g].sum(0);z=[a.copy()]
  for j in g:a=a+2*S[j];z.append(a.copy())
  states.append(z)
 actual=max(int((x:=S[0]+sum(v))@x) for v in product(*states));assert cap>=actual
 rows.append(dict(kind='cap',case=i,d=d,ok=True,ratio=cap/actual))
pd.DataFrame(rows).to_csv(Path(__file__).parent/'verification.csv',index=False);print('passed',len(rows))
