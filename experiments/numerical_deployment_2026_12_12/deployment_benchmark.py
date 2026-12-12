"""Natural residual audit, independently trained models. Public held-out law
replay is not a deployment test. All reported bounds individually nominal 95%."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import time,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import qr
from scipy.optimize import brentq
from scipy.special import xlogy
from scipy.stats import beta
from sklearn.datasets import load_diabetes,load_breast_cancer,load_digits,load_wine
from lightgbm import LGBMRegressor
from verified_pooled import certified,modular_columns,exact_columns,lower_int,F
from functools import lru_cache
OUT=Path(__file__).parent;RS=1<<16

def leaf(model,X):
    J=model.predict(X,pred_leaf=True);return J.reshape(len(X),-1).astype(int)
def rows(J):return np.concatenate([(J[:,j,None]==np.unique(J[:,j])[None,:]).astype(np.int64) for j in range(J.shape[1])],axis=1)
def compress(Jl,Jv,r):
    J,idx=np.unique(np.vstack([Jl,Jv]),axis=0,return_inverse=True);n=len(r)
    N=np.bincount(idx[:n],minlength=len(J));V=np.bincount(idx[n:],minlength=len(J));R=np.bincount(idx[:n],weights=r,minlength=len(J));R2=np.bincount(idx[:n],weights=r*r,minlength=len(J));B=rows(J)
    ri=np.rint(r*RS).astype(np.int64);IR=np.zeros(len(J),np.int64);IR2=IR.copy();np.add.at(IR,idx[:n],ri);np.add.at(IR2,idx[:n],ri*ri)
    return B,N,V,R,R2,IR,IR2

def kl_upper(x,n,delta=.05):
    x=float(np.clip(x,0,1));t=np.log(1/delta)/n
    if x==1:return 1.
    if x==0:return -np.expm1(-t)
    f=lambda y:xlogy(x,x/y)+xlogy(1-x,(1-x)/(1-y))-t
    return 1. if f(1-1e-14)<=0 else brentq(f,x,1-1e-14)
def exp_bound(T,v,be,cap,ell):
    z=max(0,T+np.sqrt(2*v*ell)+cap*ell);h=8*be*ell
    return z+h/2+np.sqrt(h*z+h*h/4)
@lru_cache(None)
def lower_table(M):
    k=np.arange(2,M+1);q=np.zeros(M+1);q[2:]=beta.ppf(.01*k/M,k-1,M-k+1);return q

def pooled(B,N,V,R,R2,mode='exact',singleton=False,block=0,lower='cp'):
    n=N.sum();C=N+V;M=C.sum();p=C/M;emp=N/n;keep=N>=2
    a=np.where(keep,np.minimum(p,2*emp),0.);lo=lower_table(int(M))[C] if lower=='cp' else np.array([lower_int(int(M),int(c))/(1<<24) for c in C]);q=np.minimum(a,lo)
    mu=np.divide(R,N,out=np.zeros(len(N)),where=N>0);u=np.divide(R*R-R2,N*(N-1),out=np.zeros(len(N)),where=N>=2)
    ix=np.flatnonzero(keep);T=vv=be=cap=0.;statuses=[];rank=0
    for start in range(0,len(ix),block or max(1,len(ix))):
        jx=ix[start:start+(block or len(ix))];aj=a[jx];qj=q[jx];b=N[jx]//2;c=N[jx]-b;B0=B[jx];active=qj>0;H=np.zeros((len(jx),0));diag=aj-qj
        if active.any():
            X=B0[active];weighted=np.sqrt(qj[active])[:,None]*X
            if mode=='raw':cols=np.arange(X.shape[1]);statuses.append('raw')
            else:
                cols=modular_columns(X)
                if cols is None:
                    if X.size<=50000:cols=exact_columns(X);statuses.append('rational')
                    else:statuses.append('fallback')
                else:statuses.append('modular')
            if cols is None:diag=aj.copy()
            elif len(cols):
                Q,_=qr(weighted[:,cols],mode='economic');H=np.zeros((len(jx),Q.shape[1]));H[active]=np.sqrt(qj[active])[:,None]*Q;rank+=Q.shape[1]
        hd=(H*H).sum(1);T+=diag@u[jx]+np.sum((mu[jx]@H)**2)+hd@(u[jx]-mu[jx]**2)
        i=1/b;j=1/c;vv+=np.sum(diag*diag*i*j)+2*np.sum(diag*i*j*hd)+np.sum((H.T@(i[:,None]*H))*(H.T@(j[:,None]*H)))
        be=max(be,np.max(aj/N[jx]));cap=max(cap,np.sqrt(np.max(aj/b)*np.max(aj/c)))
    sing=N==1 if singleton else np.zeros(len(N),bool);sa=p[sing];ell=np.log(100 if sing.any() else 200/3)
    Es=sa@R2[sing]+np.sqrt(np.sum(sa*sa)*ell/2) if sing.any() else 0.
    lost=max(0,1-a.sum()-sa.sum());U=min(1,exp_bound(T,vv,be,cap,ell)+Es+lost+np.sqrt(np.log(100)/(2*M)))
    return U,dict(rank=rank,qmass=q.sum(),lost=lost,status=';'.join(statuses),T=T)
def refinement(N,R,R2):
    n=N.sum();a=N/n;keep=N>=2;w=a[keep];b=N[keep]//2;c=N[keep]-b;u=np.divide(R*R-R2,N*(N-1),out=np.zeros(len(N)),where=keep)
    v=np.sum(w*w/b/c);cap=np.sqrt(np.max(w/b,initial=0)*np.max(w/c,initial=0));ell=np.log(2/.04)
    Uj=min(1,exp_bound(a@u+np.sum(N==1)/n,v,1/n,cap,ell));t=np.log(100)/n;return min(1,Uj+t+np.sqrt(t*t+2*t*Uj))
def oracle(J,p,mu):
    U,idx=np.unique(J,axis=0,return_inverse=True);w=np.bincount(idx,weights=p);c=np.bincount(idx,weights=p*mu);m=c/w;B=rows(U)
    X=np.sqrt(w)[:,None]*B;U0,s,_=np.linalg.svd(X,full_matrices=False);rank=np.sum(s>1e-12*s[0]);g=np.linalg.norm(U0[:,:rank].T@(np.sqrt(w)*m))**2
    return g,w@(m*m),len(w),rank

def fit(X,y,seed,depth,trees):
    model=LGBMRegressor(n_estimators=trees,max_depth=depth,num_leaves=2**depth,learning_rate=.1,min_child_samples=20,n_jobs=1,verbosity=-1,random_state=seed);model.fit(X,y);return model

def eval_audit(Jl,Jv,r,methods,meta):
    t0=time.perf_counter();B,N,V,R,R2,IR,IR2=compress(Jl,Jv,r);prep=time.perf_counter()-t0;out=[]
    for method in methods:
        t=time.perf_counter();diag={}
        if method=='energy':U=kl_upper(np.mean(r*r),len(r))
        elif method=='refinement':U=refinement(N,R,R2)
        elif method.startswith('pooled'):
            U,diag=pooled(B,N,V,R,R2,mode='raw' if method=='pooled_raw' else 'exact',singleton=method in ('pooled_single','pooled_block64'),block=64 if method=='pooled_block64' else 0)
        elif method=='verified64':
            x,diag=certified(B,N,V,IR,IR2,block=64);U=float(x)
        else:raise ValueError(method)
        out.append(dict(**meta,method=method,U=U,seconds=time.perf_counter()-t,prep_seconds=prep,observed=len(N),repeated=int((N>=2).sum()),singleton=int((N==1).sum()),unlabeled_only=int((N==0).sum()),**{k:v for k,v in diag.items() if k in ('rank','qmass','lost','inflation','states','status')}))
    return out

def synthetic_run(start,end):
    records=[];diag=[];X=np.array(np.meshgrid(*[np.linspace(0,1,12)]*3,indexing='ij')).reshape(3,-1).T;spec=[(c,h,z,d,t) for c in [False,True] for h in [False,True] for z in [17,41,83] for d,t in [(2,8),(3,32),(5,64)]]
    for ix,(corr,high,seed,depth,trees) in enumerate(spec):
        if not start<=ix<end or depth==5:continue
        p=np.exp(-40*(X[:,0]-X[:,1])**2) if corr else np.ones(len(X));p=p/p.sum();m=np.clip(.5+.26*np.sin(2*np.pi*X[:,0])+.16*(2*X[:,1]-1)*(2*X[:,2]-1),.02,.98)
        rng=np.random.default_rng(seed+int(corr)*1000+high*100);tr=rng.choice(len(X),size=6000,p=p);Y=rng.binomial(1,m[tr]) if high else m[tr]
        mod=fit(X[tr],Y,seed,depth,trees);f=np.clip(mod.predict(X),0,1);J=leaf(mod,X);mu=m-f;g,ref,s,d=oracle(J,p,mu);risk=p@(mu*mu+(m*(1-m) if high else 0));name=f'{"corr" if corr else "uniform"}_{"high" if high else "low"}_d{depth}_t{trees}_s{seed}'
        diag.append(dict(case=name,true_gap=g,refinement_gap=ref,risk=risk,cells=s,rank=d));print(name,g,ref,risk,s,d,flush=True)
        for n,u in [(1024,0),(4096,16384),(16384,65536)]:
            rng=np.random.default_rng(418112+ix*100000+n)
            for rep in range(5):
                l=rng.choice(len(X),size=n,p=p);v=rng.choice(len(X),size=u,p=p);y=rng.binomial(1,m[l]) if high else m[l];r=y-f[l]
                meth=['energy','refinement','pooled_raw','pooled_exact','pooled_single','pooled_block64']+(['verified64'] if rep==0 else [])
                if depth==5:meth=['energy','refinement','pooled_block64']+(['verified64'] if rep==0 else [])
                records+=eval_audit(J[l],J[v],r,meth,dict(case=name,n=n,m=u,rep=rep,true_gap=g,refinement_gap=ref,risk=risk,cells=s,pop_rank=d))
        pd.DataFrame(records).to_csv(OUT/f'synth_{start}_{end}.csv',index=False);pd.DataFrame(diag).to_csv(OUT/f'synthpop_{start}_{end}.csv',index=False)

def public_data():
    import statsmodels.api as sm
    # Fixed target transformations; no held-out label extrema. For diabetes
    # declare a clipped response in [0,400], and use unscaled raw covariates.
    X,y=load_diabetes(return_X_y=True,scaled=False);yield 'diabetes',X,np.clip(y/400.,0,1)
    for name,loader,scale in [('breast_cancer',load_breast_cancer,1.),('digits',load_digits,9.),('wine',load_wine,2.)]:
        X,y=loader(return_X_y=True);yield name,X,np.clip(y/scale,0,1)
    z=sm.datasets.fair.load_pandas();yield 'fair',np.asarray(z.exog),np.asarray(z.endog>0,float)

def public_run(start,end):
    rec=[];pop=[];ix=-1
    for name,X,y in public_data():
        for seed in [17,41,83]:
            rng=np.random.default_rng(seed);idx=rng.permutation(len(y));a=len(y)//2;b=3*len(y)//4;tr,au,te=idx[:a],idx[a:b],idx[b:]
            for depth,trees in [(2,8),(3,32),(5,64)]:
                ix+=1
                if not start<=ix<end or depth==5:continue
                mod=fit(X[tr],y[tr],seed,depth,trees);f=np.clip(mod.predict(X),0,1);J=leaf(mod,X);r=y-f
                features=lambda z:np.concatenate([(z[:,j,None]==np.unique(J[tr,j])[None,:]) for j in range(J.shape[1])],axis=1).astype(float)
                Bt=features(J[tr]);theta=np.linalg.lstsq(Bt,r[tr],rcond=1e-10)[0];v=features(J[te])@theta
                bound=0.;off=0
                for j in range(J.shape[1]):
                    k=len(np.unique(J[tr,j]));bound+=np.max(abs(theta[off:off+k]),initial=0);off+=k
                shrink=min(1.,1/max(bound,1e-300));v*=shrink;gain=2*r[te]*v-v*v;bound*=shrink
                lo=max(0.,np.mean(gain)-(1+2*bound+bound*bound)*np.sqrt(np.log(20)/(2*len(te))))
                tag=f'{name}_d{depth}_t{trees}_s{seed}';rec+=eval_audit(J[au],J[:0],r[au],['energy','refinement','pooled_raw','pooled_exact','pooled_single','verified64'],dict(case=tag,n=len(au),m=0,rep=0,split='onepass',true_gap=np.nan,confirmation_gain=np.mean(gain),confirmation_L=lo,confirmation_n=len(te),train_n=len(tr),audit_risk=np.mean(r[au]**2)))
                hold=np.r_[au,te];p=np.full(len(hold),1/len(hold));g,ref,s,d=oracle(J[hold],p,r[hold]);pop.append(dict(case=tag,true_gap=g,refinement_gap=ref,risk=p@(r[hold]**2),cells=s,rank=d,heldout=len(hold)))
                for n,u in [(1024,0),(4096,16384)]:
                    for rep in range(3):
                        l=rng.choice(hold,n);v=rng.choice(hold,u);rec+=eval_audit(J[l],J[v],r[l],['energy','refinement','pooled_exact','pooled_single','pooled_block64']+(['verified64'] if rep==0 else []),dict(case=tag,n=n,m=u,rep=rep,split='empirical_replay',true_gap=g,refinement_gap=ref,risk=p@(r[hold]**2)))
                print(tag,g,ref,s,d,flush=True);pd.DataFrame(rec).to_csv(OUT/f'public_{start}_{end}.csv',index=False);pd.DataFrame(pop).to_csv(OUT/f'publicpop_{start}_{end}.csv',index=False)
if __name__=='__main__':
    (synthetic_run if sys.argv[1]=='synthetic' else public_run)(int(sys.argv[2]),int(sys.argv[3]))
