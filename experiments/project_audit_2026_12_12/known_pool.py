"""Full-covariate finite-pool audit, float64 exploratory implementation.
All label sampling SRS from frozen pool. Geometry supplied to both new methods.
No iid or deployment extrapolation. Import prior frozen model training recipe.
"""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd
from pathlib import Path
OUT=Path(__file__).parent
sys.path[:0]=[str(OUT/'deps'),str(OUT/'deps'/'dependencies')]
from benchmark import actions
from statsmodels.datasets import randhie

def prep(B,f,v,g,y):
    P=len(y);U,s,_=np.linalg.svd(B,full_matrices=False);rank=np.sum(s>1e-11*s[0]);W=U[:,:rank]*np.sqrt(P)
    # Projection of g onto original comparator; use only known covariates and g.
    vg=W@(W.T@g/P);r=y-f;D=np.mean((W@(W.T@r/P))**2)-np.mean(2*r*g-g*g)
    return W,vg,D

def make(W,f,v,g,aux):
    P=len(f);h=g-v;b=np.maximum(aux,1-aux);c0=W.T@(aux-f-v)/P;z0=np.mean(h*h-2*h*(aux-f-v));H=W.T@((b*b)[:,None]*W)/P
    beta=np.linalg.eigvalsh(H)[-1];cross=np.linalg.norm(W.T@(b*b*h)/P);vz=np.mean(b*b*h*h);wn=np.linalg.norm(W,axis=1)
    return dict(c0=c0,z0=z0,h=h,aux=aux,b=b,beta=beta,cross=cross,vz=vz,L=np.max(b*wn),H=np.max(b*abs(h)),wn=wn)

def bounds(W,m,y,idx,delta=.05):
    P=len(y);n=len(idx);e=y[idx]-m['aux'][idx];c=m['c0']+W[idx].T@e/n;z=m['z0']-2*np.mean(m['h'][idx]*e);t=np.log(2/delta);tv=t*min(n,P-n)/n**2;tr=t/n if n<P else 0.
    u=np.linalg.norm(c)+np.sqrt(2*m['beta']*tv)+2*m['L']*tr/3
    direct=c@c+z
    paired=u*u+z+np.sqrt(8*m['vz']*tv)+4*m['H']*tr/3
    joint=direct+np.sqrt(8*(m['beta']*u*u+2*m['cross']*u+m['vz'])*tv)+4*(m['L']*u+m['H'])*tr/3
    return paired,joint,direct,u*u

def run():
    z=randhie.load_pandas();X=np.asarray(z.exog);y=np.asarray(z.endog>0,float);rows=[];pops=[]
    for seed in [101,203,307]:
      rng=np.random.default_rng(seed+512);ix=rng.permutation(len(y));tr,au=ix[:6000],ix[6000:];P=len(au)
      for nt in [4,32]:
       B,Z,L,f,v,g,_=actions(X,tr,y[tr],seed,nt);B,f,v,g,yy=B[au],f[au],v[au],g[au],y[au];W,vg,D=prep(B,f,v,g,yy)
       # Reverse action deliberately worsens the expansion by reversing its increment.
       for action,gg in [('trained',g),('reverse',2*v-g)]:
        W,vg,D=prep(B,f,v,gg,yy);pops.append(dict(seed=seed,trees=nt,action=action,rank=W.shape[1],D=D))
        ms={(tag,auxname):make(W,f,a,gg,aux) for tag,a in [('refit',v),('projection',vg),('zero',np.zeros(P))] for auxname,aux in [('midpoint',np.full(P,.5)),('prediction',np.clip(f+v,0,1))]}
        for n in [1024,2048,4096,8192,P-1,P]:
         for rep in range(30 if n<P-1 else 1):
          idx=rng.choice(P,n,replace=False);cache={}
          for (tag,aux),m in ms.items():
           pa,jo,emp,uq=bounds(W,m,yy,idx);cache.setdefault(aux,emp);assert abs(cache[aux]-emp)<1e-9
           for method,U in [('paired',pa),('joint',jo)]:rows.append(dict(seed=seed,trees=nt,action=action,n=n,rep=rep,anchor=tag,aux=aux,method=method,U=U,D=D,covered=U>=D-1e-10,resolved=U<0,plugin=emp,remainder_upper=uq))
        pd.DataFrame(rows).to_csv(OUT/'known_pool_raw.csv',index=False);pd.DataFrame(pops).to_csv(OUT/'known_pool_populations.csv',index=False)
       print(seed,nt,'done',flush=True)
    d=pd.DataFrame(rows);s=d.groupby(['action','trees','n','anchor','aux','method']).agg(reps=('U','size'),median_U=('U','median'),coverage=('covered','mean'),resolved=('resolved','mean')).reset_index();s.to_csv(OUT/'known_pool_summary.csv',index=False);print(len(d),len(d[['seed','trees','action','n','rep']].drop_duplicates()),'fail',sum(~d.covered),flush=True)
if __name__=='__main__':run()
