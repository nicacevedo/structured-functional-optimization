"""Algebra, bounded-eigenvalue confidence and numerical rank stress checks.
Python numpy scipy. All simulations independent of the main audit sweep.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd
from scipy.special import xlogy
from scipy.stats import beta
from geometry_validation_benchmark import true_gap

def kl_vec(x,y):
    if y==0:return np.where(x==0,0,np.inf)
    if y==1:return np.where(x==1,0,np.inf)
    return xlogy(x,x/y)+xlogy(1-x,(1-x)/(1-y))

def spectral_stress():
    rng=np.random.default_rng(202612140);out=[];eta=.015;reps=20000
    cases=[('bernoulli_rare',np.array([[0.],[1.]]),np.array([.999,.001])),('bernoulli_mid',np.array([[0.],[1.]]),np.array([.5,.5])),('bernoulli_high',np.array([[0.],[1.]]),np.array([.01,.99])),('diagonal2',np.eye(2),np.array([.01,.99])),('uniform8',np.eye(8),np.ones(8)/8),('skew8',np.eye(8),np.arange(1,9)**-2.)]
    B=rng.normal(size=(12,4));B[:,3]=B[:,0]+1e-4*B[:,3];cases.append(('near_collinear4',B,np.ones(12)/12))
    for name,B,p in cases:
        p=p/p.sum();L=np.max((B*B).sum(1));B=B/np.sqrt(L);D=B.T@(p[:,None]*B);ev=np.linalg.eigvalsh(D);l=max(0,ev[0]);u=min(1,ev[-1]);Dij=np.einsum('si,sj->sij',B,B)
        for m in (32,256,4096):
            N=rng.multinomial(m,p,size=reps);S=np.einsum('rs,sij->rij',N/m,Dij);ee=np.linalg.eigvalsh(S);a=np.clip(ee[:,0],0,1);b=np.clip(ee[:,-1],0,1);t=np.log(2/eta)
            lf=(a>l)&(m*kl_vec(a,l)>t+1e-8);uf=(b<u)&(m*kl_vec(b,u)>t+1e-8);fail=lf|uf;k=fail.sum();hi=beta.ppf(.95,k+1,reps-k) if k<reps else 1
            out.append((name,B.shape[1],m,reps,l,u,lf.sum(),uf.sum(),k,k/reps,hi))
    return pd.DataFrame(out,columns='design d m reps lambda_min lambda_max lower_fail upper_fail either_fail failure_rate one_sided_95_upper'.split())

def algebra():
    rng=np.random.default_rng(202612141);worst={k:0. for k in ('relaxation_identity','relaxation_negative','relaxation_witness','split_weight_violation','variance_violation','expectation_error')};ratio=0.
    for _ in range(1000):
        s,d=15,5;B=rng.normal(size=(s,d));p=rng.dirichlet(np.ones(s)*.5);mu=rng.uniform(-1,1,s);a=rng.uniform(0,1,s);a[rng.random(s)<.2]=0.;b=np.sqrt(a);q=true_gap(B,p,mu);qa=true_gap(B,p,mu,a);w=p*a;X=np.sqrt(w)[:,None]*B;y=np.sqrt(w)*mu;v=B@np.linalg.lstsq(X,y,rcond=1e-12)[0];qrel=qa+p@((1-a)*mu*mu)-q
        eq=p@((mu-B@np.linalg.lstsq(np.sqrt(p)[:,None]*B,np.sqrt(p)*mu,rcond=1e-12)[0])**2)-p@(a*(mu-v)**2)
        worst['relaxation_identity']=max(worst['relaxation_identity'],abs(eq-qrel));worst['relaxation_negative']=max(worst['relaxation_negative'],-qrel);worst['relaxation_witness']=max(worst['relaxation_witness'],qrel-p@((1-a)*(mu-v)**2))
        G=B.T@(w[:,None]*B);c=B.T@(p*b*mu);lost=np.divide((1-b)**2,1-a,out=np.zeros(s),where=a<1);rhs=c@np.linalg.pinv(G)@c+p@(lost*mu*mu);worst['split_weight_violation']=max(worst['split_weight_violation'],q-rhs)
        # Exact label distribution: +/-1 given cell, known geometry plus conservative lower matrix.
        ev,U=np.linalg.eigh(G);H=(b[:,None]*B@U)/np.sqrt(np.maximum(ev,1e-30)*.8);C=(U.T@G@U)/np.sqrt(np.outer(ev,ev))/.8;mean=H.T@(p*mu);Q=mean@mean;cov=H.T@(p[:,None]*H)-np.outer(mean,mean);n=40
        var=4*mean@cov@mean/n+2*np.sum(cov*cov)/(n*(n-1));bd=4*np.linalg.eigvalsh(C)[-1]*Q/n+2*np.sum(C*C)/(n*(n-1));ratio=max(ratio,var/bd);worst['variance_violation']=max(worst['variance_violation'],var-bd)
        # Matrix-valued U-stat: exact expectation via pair kernel on all label states.
        z=np.vstack((H,-H));pp=np.r_[p*(1+mu)/2,p*(1-mu)/2];expect=pp@(z@z.T)@pp;worst['expectation_error']=max(worst['expectation_error'],abs(expect-Q))
    assert max(worst.values())<1e-7;return {**worst,'max_variance_ratio':ratio,'trials':1000}

def rank_stress():
    rng=np.random.default_rng(202612142);out=[];s,d=80,8
    for k in (0,4,8,12,16):
        errs=[];scaled=[];ranks=[];sr=[]
        for _ in range(100):
            B=rng.normal(size=(s,d));p=rng.dirichlet(np.ones(s));mu=rng.uniform(-1,1,s);q=true_gap(B,p,mu);Z=B*np.geomspace(1,10.**(-k),d);w=np.sqrt(p)[:,None]*Z;ranks.append(np.linalg.matrix_rank(w));errs.append(abs(true_gap(Z,p,mu)-q));Zn=Z/np.linalg.norm(w,axis=0);sr.append(np.linalg.matrix_rank(np.sqrt(p)[:,None]*Zn));scaled.append(abs(true_gap(Zn,p,mu)-q))
        out.append((k,np.median(ranks),np.median(sr),max(errs),max(scaled)))
    return pd.DataFrame(out,columns='decimal_scale_range median_rank median_scaled_rank max_gap_error max_scaled_gap_error'.split())
if __name__=='__main__':
    path=os.path.dirname(__file__);a=spectral_stress();a.to_csv(path+'/geometry_spectral_stress.csv',index=False);r=rank_stress();r.to_csv(path+'/geometry_rank_stress.csv',index=False);b=algebra();pd.DataFrame([b]).to_csv(path+'/geometry_algebra_stress.csv',index=False);print(a.to_string(index=False));print(r.to_string(index=False));print(b)
