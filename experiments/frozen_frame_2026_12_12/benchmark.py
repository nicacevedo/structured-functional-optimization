"""Paired exploratory public holdouts and fresh ordinal-interaction populations."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd,time,sys
from pathlib import Path
from deployment_benchmark import public_data,fit,RS
from verified_pooled import certified,F,sqrt_up,log_up,bounded_kl
from leverage_transfer import leverage_upper
from frozen_frame import frames,transform,direct,alternatives
from action_audit import train_candidate
OUT=Path(__file__).parent

def compress(B,N,V,R,R2):
    U,idx=np.unique(B,axis=0,return_inverse=True);a=[]
    for v in [N,V,R,R2]:
        z=np.zeros(len(U),np.int64);np.add.at(z,idx,v);a.append(z)
    keep=a[0]+a[1]>0
    return U[keep],*[z[keep] for z in a]

def audit(B,N,V,R,R2,S,L,total):
    B,N,V,R,R2=compress(B,N,V,R,R2);n=int(N.sum());out=[]
    for name,Z,cap in [('raw',B,B.shape[1]),('white',B@S,L)]:
        start=time.perf_counter();u,v,info=direct(Z,N,V,R,R2,cap,total=total);t=time.perf_counter()-start
        out.extend([(name+'_Ustat',float(u),info,t),(name+'_mean',float(v),info,t)])
        start=time.perf_counter();eb,plug=alternatives(Z,N,V,R,R2,cap,total=total);t=time.perf_counter()-start
        out.extend([(name+'_EB',float(eb),None,t),(name+'_plug',float(plug),None,t)])
        start=time.perf_counter();u,info=leverage_upper(Z,N,V,R,R2,L=cap,total=total);out.append((name+'_transfer',float(u),info,time.perf_counter()-start))
    start=time.perf_counter();u,_=certified(B,N,V,R,R2,total=total);out.append(('pooled',float(u),None,time.perf_counter()-start))
    en=bounded_kl(F(sum(map(int,R2)),n*RS*RS),n,total);out.append(('energy',float(min(F(1),(sqrt_up(en)+F(1,1<<17)+F(1,1<<52))**2)),None,np.nan))
    return out

def public():
    rec=[]
    for name,X,y in public_data():
      for seed in [17,41,83]:
       rng=np.random.default_rng(seed+938);idx=rng.permutation(len(y));tr,au=idx[:len(y)//2],idx[len(y)//2:]
       for nt in [8,32]:
        mod=fit(X[tr],y[tr],seed,1,nt);B,groups=frames(mod,X);S,L=transform(B[tr],groups);r=np.rint((y[au]-np.clip(mod.predict(X[au]),0,1))*RS).astype(np.int64)
        for method,u,info,t in audit(B[au],np.ones(len(au),int),np.zeros(len(au),int),r,r*r,S,L,F(1,20)):
            rec.append(dict(case=name,seed=seed,trees=nt,n=len(au),m=0,d=B.shape[1],method=method,U=u,validated=info is not None,k=info['k'] if info else np.nan,seconds=t))
      pd.DataFrame(rec).to_csv(OUT/'public.csv',index=False);print(name,flush=True)

def synthetic():
    rec=[];pop=[];X=np.array(np.meshgrid(*[np.linspace(-1,1,5)]*4,indexing='ij')).reshape(4,-1).T;mu=.5+.03*X.sum(1)+.32*np.sign(X[:,0])*np.sign(X[:,1]);assert min(mu)>=0 and max(mu)<=1
    for corr in [0,2,6]:
     p=np.exp(-corr*(X[:,0]-X[:,1])**2);p/=p.sum()
     for seed in [13,37]:
      rng=np.random.default_rng(78231+seed+corr*100);tr=rng.choice(len(X),15000,p=p);y=rng.binomial(1,mu[tr]);mod=fit(X[tr],y,seed,1,32);B,groups=frames(mod,X);S,L=transform(B[tr],groups);f=np.clip(mod.predict(X),0,1);z=np.sqrt(p)[:,None]*B;v=np.sqrt(p)*(mu-f);gap=np.sum((z@np.linalg.lstsq(z,v,rcond=None)[0])**2);i,j,vi=train_candidate(X,tr,y-f[tr]);g=vi/RS;gain=p@(2*(mu-f)*g-g*g);plus=np.rint((1-f)*RS).astype(np.int64);minus=np.rint(-f*RS).astype(np.int64);name=f'corr{corr}_s{seed}';pop.append(dict(case=name,d=B.shape[1],gap=gap,gain=gain,k_true=max(np.einsum('ij,jk,ik->i',B,np.linalg.inv(B.T@(p[:,None]*B)),B))))
      for n,m in [(4096,0),(8192,32768),(16384,0)]:
       for rep in range(10):
        N=rng.multinomial(n,p);V=rng.multinomial(m,p);Y=rng.binomial(N,mu);R=Y*plus+(N-Y)*minus;R2=Y*plus*plus+(N-Y)*minus*minus
        rmax=F(int(max(abs(vi))),RS);low=F(sum(2*int(a)*int(b)-int(c)*int(b)**2 for a,b,c in zip(R,vi,N)),n*RS*RS)-4*rmax*sqrt_up(log_up(F(40))/(2*n))-2*rmax*(F(1,1<<17)+F(1,1<<52))
        for method,u,info,t in audit(B,N,V,R,R2,S,L,F(1,40)):
            rec.append(dict(case=name,corr=corr,seed=seed,n=n,m=m,rep=rep,d=B.shape[1],method=method,U=u,lower=float(low),gap=gap,gain=gain,covered=u+1e-10>=gap and float(low)<=gain+1e-10,separated=u<float(low),strict=u<=.025 and float(low)>=.05,validated=info is not None,k=info['k'] if info else np.nan,seconds=t))
      pd.DataFrame(rec).to_csv(OUT/'synthetic.csv',index=False);pd.DataFrame(pop).to_csv(OUT/'populations.csv',index=False);print(name,flush=True)
if __name__=='__main__':globals()[sys.argv[1]]()
