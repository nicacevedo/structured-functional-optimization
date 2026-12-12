"""Support-free lower weights and localized transfer. Exploratory float64."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd
from scipy.stats import beta,binom
from scipy.linalg import qr
from exponential_consistency_benchmark import exp_upper,counts
from consistency_benchmark import cases,stats,true_gap
from functools import lru_cache
@lru_cache(None)
def lower_table(M,eta):
    k=np.arange(2,M+1);out=np.zeros(M+1);out[2:]=beta.ppf(eta*k/M,k-1,M-k+1);return out

def lower(C,eta=.01,kind='occupancy',s=None):
    M=int(C.sum());s=len(C) if s is None else s
    if kind=='occupancy':return lower_table(M,eta)[C]
    return np.nan_to_num(beta.ppf(eta/s,C,M-C+1),nan=0.)

def choices(B,N,V,kind,localized,eta=.01,delta=.03,design=.01,s=None):
    n=int(N.sum());C=N+V;M=int(C.sum());w=C/M;emp=N/n;low=lower(C,eta,kind,s);i,j=counts(N);best=None
    for tau in (1.,2.,4.,np.inf):
        a=np.where(N>=2,np.minimum(w,tau*emp if np.isfinite(tau) else w),0.);q=np.minimum(a,low);ix=np.flatnonzero(q>0)
        H=np.zeros((len(N),0))
        if len(ix):
            Q,_=qr(np.sqrt(q[ix])[:,None]*B[ix],mode='economic');H=np.zeros((len(N),Q.shape[1]));H[ix]=np.sqrt(q[ix])[:,None]*Q
        hd=(H*H).sum(1);vv=np.sum((H.T@(i[:,None]*H))*(H.T@(j[:,None]*H)))
        bm=np.max(np.divide(a,emp,out=np.zeros_like(a),where=emp>0));cap=np.sqrt(np.max(a*i)*np.max(a*j));mass=max(0,1-a.sum())
        ts=[(1.,np.sqrt(np.log(1/design)/(2*M)),0.)]
        if localized:
            for lam in (.02,.05,.1,.2,.4,.8,1.6):
                den=-np.expm1(-lam);ts.append((lam/den,np.log(1/design)/(M*den),lam))
        for c,pen,lam in ts:
            h=c*a-q;vc=max(0,np.sum(h*h*i*j)+2*np.sum(h*i*j*hd)+vv)
            proxy=exp_upper(.01+(c-1)*.05,n,c*bm,vc,c*cap,delta)+c*mass+pen
            cand=(proxy,c,pen,lam,tau,a,q,H,vc,c*bm,c*cap,mass)
            if best is None or proxy<best[0]:best=cand
    return best

def eval_choice(ch,N,R,R2,delta=.03):
    _,c,pen,lam,tau,a,q,H,vc,bm,cap,mass=ch;mu,u=stats(N,R,R2);h=c*a-q
    T=h@u+np.sum((mu@H)**2)+(H*H).sum(1)@(u-mu*mu)
    return min(1,min(c*a.sum(),exp_upper(T,int(N.sum()),bm,vc,cap,delta))+c*mass+pen)

def verify():
    rows=[]
    for M in (2,5,20,100,1000,4096,16384,81920):
        L=lower_table(M,.01);k=np.arange(2,M+1);v=L[2:];rat=binom.sf(k-1,M,v)/v
        assert np.all(np.diff(L)>=-1e-15) and rat.max()<=.01+1e-9
        rows.append(dict(M=M,max_ratio=rat.max(),min_ratio=rat.min(),monotone=True))
    pd.DataFrame(rows).to_csv('/mnt/data/occupancy_exact.csv',index=False)
    rng=np.random.default_rng(21571);rows=[]
    for s in (10,100,1000,10000):
        for shape in ('uniform','zipf','spike'):
            p=np.ones(s) if shape=='uniform' else 1/np.arange(1,s+1)**1.3 if shape=='zipf' else np.r_[.7,np.repeat(.3/(s-1),s-1)];p=p/p.sum()
            for M in (256,4096):
                L=lower_table(M,.01);k=np.arange(M+1);cp=np.nan_to_num(beta.ppf(.01/s,k,M-k+1),nan=0.);cpM=np.nan_to_num(beta.ppf(.01/M,k,M-k+1),nan=0.);reps=1000;bad=np.zeros(3);mass=np.zeros(3)
                for _ in range(10):
                    C=rng.multinomial(M,p,size=reps//10)
                    for j,l in enumerate((L,cp,cpM)):
                        q=l[C];bad[j]+=np.any(q>p,axis=1).sum();mass[j]+=q.sum()
                for j,method in enumerate(('occupancy','known_support','naive_M_CP_diagnostic')):rows.append(dict(s=s,shape=shape,M=M,reps=reps,method=method,failure=bad[j]/reps,mean_lower_mass=mass[j]/reps))
    pd.DataFrame(rows).to_csv('/mnt/data/occupancy_stress.csv',index=False)

def main(group,start,end):
    rows=[]
    for ix,(case,B,p,mu,_) in enumerate(cases(group)):
        if not start<=ix<end:continue
        qtrue=true_gap(B,p,mu);s=len(p);print(case,flush=True)
        for n,m in ((4096,0),(16384,0),(16384,65536)):
            rng=np.random.default_rng(326001+n+m+sum(map(ord,case)))
            for rep in range(20):
                N=rng.multinomial(n,p);V=rng.multinomial(m,p);R=2*rng.binomial(N,(1+mu)/2)-N;R2=N
                seen=N+V>0;Bobs=B[seen];No=N[seen];Vo=V[seen];Ro=R[seen];R2o=R2[seen]
                for name,kind,loc,sdecl in [('known_hoeff','known',False,s),('known_kl','known',True,s),('unknown_hoeff','occupancy',False,None),('unknown_kl','occupancy',True,None),('padded_100_kl','known',True,s*100)]:
                    ch=choices(Bobs,No,Vo,kind,loc,s=sdecl);U=eval_choice(ch,No,Ro,R2o)
                    rows.append(dict(case=case,n=n,m=m,rep=rep,method=name,U=U,true_gap=qtrue,coverage=U+1e-9>=qtrue,useful=U<=.05,lam=ch[3],tau=ch[4],qmass=ch[6].sum(),mass=ch[-1],seen=seen.sum(),s=s,ref_gap=p@(mu*mu),geometry_ok=np.all(ch[6]<=p[seen]+1e-12)))
    pd.DataFrame(rows).to_csv(f'/mnt/data/occupancy_joint_{group}_{start}_{end}.csv',index=False)
if __name__=='__main__':
    import sys
    if sys.argv[1]=='verify':verify()
    else:main(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
