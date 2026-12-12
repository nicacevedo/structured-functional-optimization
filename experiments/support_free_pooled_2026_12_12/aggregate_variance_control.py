"""Aggregate conditional variance confidence for multi-source quadratic control variates.
Two fixed population directions; all-pairs sample variance by pairing averaging.
Replays same draws from conditional_control_variate.py. Float64 pilot.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd
from conditional_control_variate import moments,choices,eval_choice,true_gap,cases,var_bound

def root(x,h):
    x=max(0,x);return x+h/2+np.sqrt(h*x+h*h/4)

def agg_bound(K,groups,eta_v=.01,delta=.02):
    s=len(K);mean=np.zeros(s);di=np.zeros(s);dmax=np.zeros(s);D0=np.diag(K);cap=0.
    for S,S2,N,span in groups:
        m,v=moments(S,S2,N);mean+=m
        di+=np.divide(v,N,out=np.zeros(s),where=N>=2);dmax+=np.divide(span**2/4,N,out=np.zeros(s),where=N>=2)
        cap=max(cap,np.max(np.divide(span**2*D0/2,N*(N//2),out=np.zeros(s),where=N>=2)))
    T=mean@K@mean-D0@di
    H=np.sqrt(di)[:,None]*K*np.sqrt(di)[None,:];Hd=np.sqrt(dmax)[:,None]*K*np.sqrt(dmax)[None,:]
    rad=2*cap*np.log(2/eta_v);b=min(root(np.linalg.eigvalsh(H)[-1],rad),max(0,np.linalg.eigvalsh(Hd)[-1]));f=min(root(np.linalg.norm(H,'fro'),rad),np.linalg.norm(Hd,'fro'))
    k=(1-delta)/delta;a=4*k*b;z=max(T,0);U=z+a/2+np.sqrt(a*z+a*a/4+4*k*f*f)
    return U,T,b,f,cap

def run_case(name,B,p,mu,n,m,t,reps=100):
    rng=np.random.default_rng(553601+n+m+int(100*t)+sum(map(ord,name)));s=len(p);rows=[];qtrue=true_gap(B,p,mu)
    prob=np.linspace(.45,.55,s);h=.6;hs=h*np.array([-1,-1,1,1]);noise=.05*np.array([-1,1,-1,1]);eh=h*(2*prob-1)
    r=mu[:,None]+t*(hs[None,:]-eh[:,None])+noise[None,:];assert abs(r).max()<=1+1e-12
    P=np.stack([(1-prob)/2,(1-prob)/2,prob/2,prob/2],axis=1)
    for rep in range(reps):
        N=rng.multinomial(n,p);V=rng.multinomial(m,p);C=np.array([rng.multinomial(int(k),pe) for k,pe in zip(N,P)]);plus=rng.binomial(V,prob);Sh=h*(2*plus-V);Sh2=V*h*h
        R=np.sum(C*r,axis=1);R2=np.sum(C*r*r,axis=1);ch=choices(B,N,V,'occupancy',False);_,c,pen,lam,tau,a,q,H,vc,bm,cap,mass=ch;K=np.diag(a-q)+H@H.T
        for name0,power in [('agg_raw',0.),('agg_cv_full',1.),('agg_cv_count',-1.)]:
            l=np.where(V>=2,np.divide(V,N+V,out=np.zeros(s,dtype=float),where=N+V>0) if power<0 else power,0.)
            A=r-l[:,None]*hs;Sa=np.sum(C*A,axis=1);Sa2=np.sum(C*A*A,axis=1);groups=[(Sa,Sa2,N,2+2*h*l),(l*Sh,l*l*Sh2,V,2*h*l)]
            U,T,b,f,cap=agg_bound(K,groups);U=min(1,min(a.sum(),U)+mass+pen)
            dh=h*h-eh*eh;vr=(t-l)**2*dh+.05**2;d=np.divide(vr,N,out=np.zeros(s),where=N>0)+np.divide(l*l*dh,V,out=np.zeros(s),where=V>0);Htrue=np.sqrt(d)[:,None]*K*np.sqrt(d)[None,:];bt=np.linalg.eigvalsh(Htrue)[-1];ft=np.linalg.norm(Htrue,'fro')
            rows.append(dict(case=name,n=n,m=m,t=t,rep=rep,method=name0,U=U,true_gap=qtrue,coverage=U+1e-9>=qtrue,useful=U<=.05,beta=b,frob=f,beta_true=bt,frob_true=ft,geometry_ok=b+1e-12>=bt and f+1e-12>=ft,cap=cap,T=T))
    return rows

def main():
    rows=[];_,B,p,mu,_=cases('circuit')[-2];z=np.tile([1,1,-1,-1],16)
    for name,m0 in [('conditional_null',np.zeros(len(p))),('cancel_small',.1+.1*z)]:
        for n,m in ((4096,16384),(16384,65536)):
            for t in (0.,.5,1.):rows+=run_case(name,B,p,m0,n,m,t,100)
    df=pd.DataFrame(rows);df.to_csv('/mnt/data/aggregate_variance_raw.csv',index=False);df.groupby(['case','n','m','t','method']).agg(median_U=('U','median'),coverage=('coverage','mean'),useful=('useful','mean'),variance_coverage=('geometry_ok','mean'),median_beta=('beta','median'),median_frob=('frob','median'),median_true_beta=('beta_true','median'),median_true_frob=('frob_true','median')).reset_index().to_csv('/mnt/data/aggregate_variance_summary.csv',index=False)
if __name__=='__main__':main()
