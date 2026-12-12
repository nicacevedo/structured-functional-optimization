"""Matched-budget exploratory comparison of matrix and scalar geometry validation.
Public datasets are finite empirical populations; not external generalization tests.
Run: OPENBLAS_NUM_THREADS=1 python geometry_validation_benchmark.py <group>.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd,lightgbm as lgb
from scipy.special import xlogy
from scipy.optimize import brentq
from sklearn.datasets import load_diabetes,load_breast_cancer,load_wine
from weighted_geometry_pilot import basis,true_gap,upper_mean,cantelli,ustat,spectral,pilot_frame,cellwise,make_circuit,tree_population
ETA=.015;DELTA=.025;LOSS=.01
CAPS=('full','clip2','f8')
def kl(x,y):return xlogy(x,x/y)+xlogy(1-x,(1-x)/(1-y))
def limits(x,L,m,eta):
    x=float(np.clip(x/L,0,1));t=np.log(2/eta)/m;eps=1e-15
    if x==0:return 0.,L*(-np.expm1(-t))
    if x==1:return L*np.exp(-t),L
    lo=0. if x<=eps or kl(x,eps)<=t else brentq(lambda y:kl(x,y)-t,eps,x,xtol=eps)
    hi=1. if x>=1-eps or kl(x,1-eps)<=t else brentq(lambda y:kl(x,y)-t,x,1-eps,xtol=eps)
    return max(0,lo-2*eps)*L,min(1,hi+2*eps)*L

def frame(B,P,cap):
    f=pilot_frame(B,P,8 if cap=='f8' else 1)
    if f is None:return None
    Z,ell,inside=f
    if cap=='full':
        if not inside.all():return None
        a=np.ones(len(B));L=ell.max()
    else:
        L=P.sum()/8 if cap=='f8' else 2*Z.shape[1];a=inside*np.minimum(1,L/np.maximum(ell,1e-300))
    return Z,a,L

def geometry(f,V,p,eta):
    if f is None:return [None,None]
    Z,a,L=f;m=V.sum();S=Z.T@((V*a/m)[:,None]*Z);ev,U,e=spectral(S,L,m,eta);D=Z.T@((p*a)[:,None]*Z);Q=U.T@D@U
    lower=limits(max(0,ev[0]),L,m,eta)[0];upper=limits(max(0,ev[-1]),L,m,eta)[1];out=[]
    for lo,hi in [(ev-e,ev+e),(np.full(len(ev),lower),np.full(len(ev),upper))]:
        if lo[0]<=1e-10:out.append(None);continue
        H=(a[:,None]*Z@U)/np.sqrt(lo);C=hi/lo
        valid=(np.linalg.eigvalsh(Q-np.diag(lo))[0]>=-1e-9 and np.linalg.eigvalsh(np.diag(hi)-Q)[0]>=-1e-9)
        out.append((H,1-a,C.max(),C@C,valid))
    return out

def upper(g,N,R,R2):
    if g is None:return 1.,1.,1.,0.,True
    H,loss,b,t,valid=g;n=N.sum();T=ustat(H,R2,R,n);U=0. if not loss.any() else upper_mean(R2@loss/n,n,LOSS)
    return min(1,cantelli(T,n,b,t,DELTA)+U),U,b,float(not valid),False

def sample(rng,n,p,mu,raw):
    if raw is None:
        N=rng.multinomial(n,p);R=2*rng.binomial(N,(1+mu)/2)-N;return N,R,N
    pg,inv,mean,noise=raw;ng=rng.multinomial(n,pg);plus=rng.binomial(ng,.5);minus=ng-plus;s=len(p)
    return np.bincount(inv,weights=ng,minlength=s).astype(int),np.bincount(inv,weights=plus*(mean+noise)+minus*(mean-noise),minlength=s),np.bincount(inv,weights=plus*(mean+noise)**2+minus*(mean-noise)**2,minlength=s)

def public_population(name,seed,depth,k):
    data={'diabetes':load_diabetes,'cancer':load_breast_cancer,'wine':load_wine}[name]();X=data.data;y=data.target.astype(float);y=2*(y-y.min())/(y.max()-y.min())-1
    rng=np.random.default_rng(seed);ix=rng.integers(len(y),size=2*len(y));model=lgb.train(dict(objective='regression',learning_rate=.1,max_depth=depth,num_leaves=2**depth,min_data_in_leaf=12,verbosity=-1,num_threads=1,seed=seed,deterministic=True,force_col_wise=True),lgb.Dataset(X[ix],label=y[ix]),num_boost_round=k)
    leaf=model.predict(X,pred_leaf=True);f=model.predict(X);e,inv=np.unique(leaf,axis=0,return_inverse=True);pg=np.ones(len(y))/len(y);w=np.bincount(inv,weights=pg);r=(y-f)/(1+np.max(abs(f)));mu=np.bincount(inv,weights=pg*r)/w
    B=np.concatenate([(e[:,j,None]==np.unique(e[:,j])[None,:]).astype(float) for j in range(k)],axis=1)
    return basis(B),w,mu,(pg,inv,r,0.)

def run(name,B,p,mu,raw,n,m,reps,seed):
    rng=np.random.default_rng(seed);d=B.shape[1];q=true_gap(B,p,mu);s=len(p);X=np.sqrt(p)[:,None]*B;U,sv,_=np.linalg.svd(X,full_matrices=False);H0=U[:,:d]/np.sqrt(p)[:,None];out=[]
    for j in range(reps):
        P=rng.multinomial(4096,p);V=rng.multinomial(m,p);N,R,R2=sample(rng,n,p,mu,raw)
        rec={'oracle':(min(1,cantelli(ustat(H0,R2,R,n),n,1,d,.05)),0.,1.,0.,False)}
        u,l=cellwise(B,V,N,R,R2,p,mu);rec['cellwise']=(u,l,np.nan,0.,False)
        means=np.divide(R,N,out=np.zeros_like(R,dtype=float),where=N>0);rec['empirical_not_U']=(true_gap(B,N/n,means),0.,np.nan,0.,False)
        fs=[frame(B,P,c) for c in CAPS]
        for c,f in zip(CAPS,fs):
            for typ,g in zip(('matrix','scalar'),geometry(f,V,p,ETA)):rec[c+'_'+typ]=upper(g,N,R,R2)
        gs=[geometry(f,V,p,ETA/len(CAPS)) for f in fs]
        for i,typ in enumerate(('matrix','scalar')):
            gg=[g[i] for g in gs];g=min(gg,key=lambda g:np.inf if g is None else cantelli(.01,n,g[2],g[3],DELTA)+V@g[1]/m);rec['select_'+typ]=upper(g,N,R,R2)
        for method,(u,l,b,fail,fallback) in rec.items():out.append((name,d,s,n,m,seed,j,q,method,u,l,b,fail,fallback))
    return out

def main(group):
    cases=[]
    if group=='partition':
        for d in (16,64):
            for shape in ('uniform','skew'):
                p=np.ones(d)/d if shape=='uniform' else np.arange(1,d+1)**-1.3;p/=p.sum()
                for signal in (0.,.1,.4):cases.append((f'partition{d}_{shape}_{signal}',np.eye(d),p,np.sqrt(signal)*np.where(np.arange(d)%2,1.,-1.),None,100))
    elif group=='circuit':
        for k in (4,8,12):
            for sc in ('null','misspecified_null','positive'):cases.append((f'triple{k}_{sc}',*make_circuit(k,sc),200))
    else:
        for seed in (71,103):
            if group=='tree':
                for corr in (False,True):
                    for depth in (2,3):cases.append((f'tree_{seed}_{corr}_{depth}',*tree_population(seed,depth,corr,k=12),20))
            else:
                for ds in ('diabetes','cancer','wine'):
                    for depth in (2,4):cases.append((f'{ds}_{seed}_{depth}',*public_population(ds,seed,depth,16),20))
    cols='geometry d s n m seed rep true_gap method U loss beta sandwich_fail fallback'.split();path=os.path.join(os.path.dirname(__file__),f'geometry_validation_{group}_raw.csv');first=True
    for i,(name,B,p,mu,raw,reps) in enumerate(cases):
        for n,m in [(4096,4096),(4096,16384),(4096,65536),(16384,262144)]:
            a=run(name,B,p,mu,raw,n,m,reps,202612120+i*100000+n+m);pd.DataFrame(a,columns=cols).to_csv(path,index=False,mode='w' if first else 'a',header=first);first=False
        print('done',name,flush=True)
if __name__=='__main__':
    import sys;main(sys.argv[1])
