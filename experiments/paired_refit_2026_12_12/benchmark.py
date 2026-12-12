"""Exploratory frozen-anchor action comparison; float64 statistical prototypes.
All actions frozen on training. Paired and separate methods target same contrast.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd
from scipy.special import xlogy
from scipy.optimize import brentq
from pathlib import Path
from deployment_benchmark import fit,public_data,RS
from frozen_frame import frames,transform
from lightgbm import LGBMRegressor
OUT=Path(__file__).parent

def kl(x,n,eta,upper):
    x=float(np.clip(x,0,1));t=np.log(1/eta)/n
    if upper and x==1 or not upper and x==0:return x
    if x==0:return -np.expm1(-t)
    if x==1:return np.exp(-t)
    fn=lambda p:xlogy(x,x/p)+xlogy(1-x,(1-x)/(1-p))-t
    if upper:return 1. if fn(1-1e-15)<=0 else brentq(fn,x,1-1e-15)
    return 0. if fn(1e-300)<=0 else brentq(fn,1e-300,x,xtol=1e-15)

def shared_float(Z,N,R,R2,L,Mres=1.,delta=.025):
    n=N.sum();H=Z.T@(N[:,None]*Z);A=Z.T@(R2[:,None]*Z)/(n*L*Mres**2);z=Z.T@R;eta=delta/4
    ell=kl(np.linalg.eigvalsh(H)[0]/(n*L),n,eta,False)
    if ell<=0:return Mres*Mres
    u=kl(np.linalg.eigvalsh(A)[-1],n,eta,True);t=np.log(1/eta)/n;k=1/ell
    b=np.sqrt(2*u*k*t)+(np.sqrt(k)+1)*t/3;C=1+np.sqrt(2*(k-1)*t)+(k-1)*t/3
    mean=np.linalg.norm(z)/(n*np.sqrt(L*ell)*Mres)
    try:emp=max(0,z@np.linalg.solve(H,z)/n/Mres**2);proj=np.sqrt(emp*C)
    except np.linalg.LinAlgError:proj=np.inf
    return Mres*Mres*min(1,(min(mean,proj)+b)**2)

def eb(S,S2,n,width,delta):
    return S/n+np.sqrt(2*max(0,(S2-S*S/n)/(n-1))*np.log(2/delta)/n)+7*width*np.log(2/delta)/(3*(n-1))

def stats(N,Y,minus,plus):return Y*plus+(N-Y)*minus,Y*plus**2+(N-Y)*minus**2

def scalar_upper(N,Y,lo,hi,width,delta=.025):
    r,r2=stats(N,Y,lo,hi);return eb(r.sum(),r2.sum(),N.sum(),width,delta)

def actions(X,tr,y,seed,nt):
    mod=fit(X[tr],y,seed,1,nt);B,groups=frames(mod,X);S,L=transform(B[tr],groups);Z=(B@S).astype(float);f=np.clip(mod.predict(X),0,1)
    theta=np.rint(np.linalg.lstsq(B[tr],y-f[tr],rcond=None)[0]*RS).astype(np.int64);v=B@theta/RS
    tree=LGBMRegressor(n_estimators=1,max_depth=2,num_leaves=4,learning_rate=1.,min_child_samples=20,n_jobs=1,verbosity=-1,random_state=seed+1).fit(X[tr],y-f[tr]-v[tr]);h=np.rint(np.clip(tree.predict(X),-.5,.5)*RS)/RS;g=v+h
    # conservative cap over all possible stump patterns, triangle inequality
    vcap=np.sum(abs(theta))/RS
    return B,Z,L,f,v,g,vcap

def evaluate(Z,L,f,v,g,N,Y,blockN=None,blockY=None,caps=None):
    lo=-f;hi=1-f;R,R2=stats(N,Y,lo,hi);RR,RR2=stats(N,Y,lo-v,hi-v)
    d0=g*g-2*lo*g;d1=g*g-2*hi*g;z0=(lo-g)**2-(lo-v)**2;z1=(hi-g)**2-(hi-v)**2
    if caps is None:
        width0=max(d0.max(),d1.max())-min(d0.min(),d1.min());widthv=max(z0.max(),z1.max())-min(z0.min(),z1.min());Mres=max(np.max(abs(lo-v)),np.max(abs(hi-v)))
    else:
        vcap,gcap,hcap=caps;width0=2*gcap*(2+gcap);widthv=2*hcap*(2+vcap+gcap);Mres=1+vcap
    U0=shared_float(Z,N,R,R2,L);Uv=shared_float(Z,N,RR,RR2,L,Mres)
    A=scalar_upper(N,Y,d0,d1,width0);C=scalar_upper(N,Y,z0,z1,widthv)
    out={'separate':U0+A,'paired':Uv+C,'feasible_lower':-scalar_upper(N,Y,-z0,-z1,widthv,.05)}
    out['portfolio']=min(shared_float(Z,N,R,R2,L,delta=.0125)+scalar_upper(N,Y,d0,d1,width0,.0125),shared_float(Z,N,RR,RR2,L,Mres,delta=.0125)+scalar_upper(N,Y,z0,z1,widthv,.0125))
    if blockN is not None:
        for b in [128,512]:
            k=b//128;j=len(blockN)//k;NN=blockN[:j*k].reshape(j,k,-1).sum(1);YY=blockY[:j*k].reshape(j,k,-1).sum(1);Zb=[]
            for a,y in zip(NN,YY):
                rr,_=stats(a,y,lo,hi);H=Z.T@(a[:,None]*Z);z=Z.T@rr;T=max(0,z@np.linalg.pinv(H)@z/b);Zb.append(T+(a@d0+y@(d1-d0))/b)
            Zb=np.array(Zb);boundlo=min(d0.min(),d1.min());boundhi=max(np.max((lo-g)**2),np.max((hi-g)**2));out[f'saa{b}']=eb(Zb.sum(),Zb@Zb,j,boundhi-boundlo,.05) if j>1 else boundhi
    return out,U0,Uv,C

def synthetic():
    X=np.array(np.meshgrid(*[[-1.,0.,1.]]*4,indexing='ij')).reshape(4,-1).T;rows=[];pops=[]
    for corr in [0,2]:
     for inter in [0,.12,.24]:
      for nt in [4,32]:
       for seed in [31,73]:
        p=np.exp(-corr*(X[:,0]-X[:,1])**2);p/=p.sum();mu=.5+.06*X.sum(1)+inter*X[:,0]*X[:,1];assert mu.min()>=0 and mu.max()<=1
        rng=np.random.default_rng(seed+1000*corr+int(inter*10000));tr=rng.choice(len(X),12000,p=p);y=rng.binomial(1,mu[tr]);B,Z,L,f,v,g,_=actions(X,tr,y,seed,nt);G=B.T@(p[:,None]*B);c=B.T@(p*(mu-f));gap=c@np.linalg.pinv(G)@c;gain=p@(2*(mu-f)*g-g*g);vg=p@(2*(mu-f)*v-v*v);case=f'c{corr}_i{inter}_t{nt}_s{seed}';D=gap-gain
        pops.append(dict(case=case,corr=corr,interaction=inter,trees=nt,seed=seed,d=B.shape[1],gap=gap,gain=gain,refit_gain=vg,remainder=gap-vg,contrast=D))
        for n in [1024,4096,8192]:
         for rep in range(30):
          bn=rng.multinomial(128,p,size=n//128);by=rng.binomial(bn,mu);N=bn.sum(0);Y=by.sum(0);res,u,uv,c=evaluate(Z,L,f,v,g,N,Y,bn,by)
          for name,val in res.items():rows.append(dict(case=case,corr=corr,interaction=inter,trees=nt,seed=seed,n=n,rep=rep,method=name,bound=val,contrast=D,feasible_contrast=vg-gain,covered=val<=vg-gain+1e-10 if name=='feasible_lower' else val>=D-1e-10,expansion=val<0 if name!='feasible_lower' else False,refit=val>0 if name=='feasible_lower' else False,original_U=u,remainder_U=uv,paired_U=c))
        print(case,round(gap,5),round(gain,5),flush=True);pd.DataFrame(rows).to_csv(OUT/'synthetic.csv',index=False);pd.DataFrame(pops).to_csv(OUT/'populations.csv',index=False)

if __name__=='__main__':synthetic()
