"""Known-identity geometry diagnostic, exact Rademacher sufficient-stat simulation.
Population X independent signed coordinates; E[r|X]=sqrt(q)*X_1, r in {-1,1}.
Then r*X_1 has mean sqrt(q); remaining r*X_j independent Rademachers.
Independent binomial coordinate sums exactly simulate the mean; no raw rows needed.
Known geometry (not comparable to unknown-geometry validation costs).
"""
import numpy as np,pandas as pd
from pathlib import Path
rng=np.random.default_rng(139312);rows=[];reps=2000;delta=.05;k=(1-delta)/delta;t=np.log(1/delta)
for n in [4096,16384]:
 for d in [4,16,64,256,1024,4096]:
  for q in [0.,.01,.10]:
   # row norms squared d; covariance <=I; first coordinate mean sqrt(q)
   ss=[]
   for start in range(0,reps,100):
    s=2*rng.binomial(n,.5,size=(min(100,reps-start),d))-n;s[:,0]=2*rng.binomial(n,(1+np.sqrt(q))/2,len(s))-n;ss.extend(np.sum(s*s,axis=1))
   sq=np.asarray(ss)/n**2;T=(n*sq-d)/(n-1);T=np.maximum(T,0);a=4*k/n;b=2*k*d/(n*(n-1));U=np.minimum(1,T+a/2+np.sqrt(a*T+a*a/4+b));M=np.minimum(1,(np.sqrt(sq)+np.sqrt(2*t/n)+2*np.sqrt(d)*t/(3*n))**2)
   for tag,val in [('Ustat_Cantelli',U),('directional_mean',M)]:rows.append(dict(n=n,d=d,q=q,method=tag,reps=reps,median_U=np.median(val),coverage=np.mean(val+1e-12>=q),useful025=np.mean(val<=.025)))
pd.DataFrame(rows).to_csv(Path(__file__).parent/'dimension_summary.csv',index=False)
