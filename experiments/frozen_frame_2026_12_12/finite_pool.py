"""RAND HIE finite row-pool audit. NOT independent-person or deployment inference.
Without replacement: only scalar-mgf-based mean and energy bounds are scored.
With replacement: paired direct mean and pooled iid certificate.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd,statsmodels.api as sm,time
from pathlib import Path
from deployment_benchmark import fit,RS
from verified_pooled import F,sqrt_up,log_up,bounded_kl,certified
from frozen_frame import frames,transform,direct
from benchmark import compress
OUT=Path(__file__).parent

def main():
 z=sm.datasets.randhie.load_pandas();X=np.asarray(z.exog);y=np.asarray(z.endog>0,float);rec=[];pop=[]
 for seed in [17,41,83]:
  rng=np.random.default_rng(seed+20261212);ix=rng.permutation(len(y));tr,au=ix[:6000],ix[6000:];P=len(au)
  for nt in [8,32]:
   mod=fit(X[tr],y[tr],seed,1,nt);B,groups=frames(mod,X);S,L=transform(B[tr],groups);f=np.clip(mod.predict(X),0,1);r=y-f;g=np.clip(fit(X[tr],r[tr],seed+1,2,1).predict(X),-.5,.5);vi=np.rint(g*RS).astype(np.int64);g=vi/RS
   B0=B[au];r0=r[au];ri=np.rint(r0*RS).astype(np.int64);vi=vi[au];gain=np.mean(2*r0*g[au]-g[au]**2);gap=np.mean((B0@np.linalg.lstsq(B0,r0,rcond=None)[0])**2);risk=np.mean(r0*r0);name=f's{seed}_t{nt}';pop.append(dict(case=name,n_pool=P,d=B0.shape[1],gap=gap,gain=gain,risk=risk));rm=F(1,2);err=F(1,1<<17)+F(1,1<<52)
   for replace in [False,True]:
    for n,m in [(2048,0),(4096,4096),(8192,0)]:
     for rep in range(20):
      a=rng.choice(P,n+m,replace=replace);j,k=a[:n],a[n:];B1=np.vstack([B0[j],B0[k]]);N=np.r_[np.ones(n,np.int64),np.zeros(m,np.int64)];V=1-N;R=np.r_[ri[j],np.zeros(m,np.int64)];R2=R*R;B1,N,V,R,R2=compress(B1,N,V,R,R2)
      lo=float(F(sum(2*int(a)*int(b)-int(b)**2 for a,b in zip(ri[j],vi[j])),n*RS*RS)-4*rm*sqrt_up(log_up(F(40))/(2*n))-2*rm*err)
      for tag,BB,cap in [('raw',B1,B1.shape[1]),('white',B1@S,L)]:
       t=time.perf_counter();u,um,info=direct(BB,N,V,R,R2,cap,total=F(1,40));t=time.perf_counter()-t
       # direct() also computes an iid U-statistic; intentionally DO NOT use it for without replacement.
       for method,U in [(tag+'_mean',um)]+([(tag+'_Ustat',u)] if replace else []):rec.append(dict(case=name,replace=replace,n=n,m=m,rep=rep,method=method,U=float(U),lower=lo,gap=gap,gain=gain,covered=float(U)+1e-10>=gap and lo<=gain+1e-10,useful025=float(U)<=.025,separated=float(U)<lo,seconds=t,validated=info is not None))
      methods=[('energy',min(F(1),(sqrt_up(bounded_kl(F(sum(map(int,R2)),n*RS*RS),n,F(1,40)))+err)**2))]
      if replace:methods.append(('pooled',certified(B1,N,V,R,R2,total=F(1,40))[0]))
      for method,U in methods:rec.append(dict(case=name,replace=replace,n=n,m=m,rep=rep,method=method,U=float(U),lower=lo,gap=gap,gain=gain,covered=float(U)+1e-10>=gap and lo<=gain+1e-10,useful025=float(U)<=.025,separated=float(U)<lo,seconds=np.nan,validated=False))
   pd.DataFrame(rec).to_csv(OUT/'finite_pool.csv',index=False);pd.DataFrame(pop).to_csv(OUT/'finite_populations.csv',index=False);print(name,flush=True)
if __name__=='__main__':main()
