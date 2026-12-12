"""Conditional two-source control variate quadratic inference, float64 pilot.
Frozen auxiliary h; no oracle mean or variance used in implemented intervals.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd
from scipy.linalg import qr
from scipy.special import xlogy
from occupancy_joint import lower,choices,eval_choice
from consistency_benchmark import true_gap,cases
from exponential_consistency_benchmark import exp_upper

def upper_var(v,k,span,eta):
    # All-pairs sample variance, random disjoint-pair averaging => bounded mean KL.
    vmax=span**2/2; x=np.clip(v/np.maximum(vmax,1e-300),0,1);t=np.log(1/eta)/np.maximum(k,1)
    lo=x.copy();hi=np.ones_like(lo)
    for _ in range(42):
        p=(lo+hi)/2;p=np.clip(p,1e-15,1-1e-15)
        kl=xlogy(x,x/p)+xlogy(1-x,(1-x)/(1-p));ok=kl<=t;lo=np.where(ok,p,lo);hi=np.where(ok,hi,p)
    return np.minimum(span**2/4,vmax*hi)

def moments(S,S2,N):
    m=np.divide(S,N,out=np.zeros_like(S,dtype=float),where=N>0)
    v=np.divide(S2-N*m*m,N-1,out=np.zeros_like(m),where=N>1)
    return m,np.maximum(0,v)

def var_bound(K,mu,V,groups,eta_v=.01,delta=.02):
    # groups: (sum, sumsq, count, deterministic span), all independent by source/cell.
    s=len(mu);mean=np.zeros(s);di=np.zeros(s);dv=np.zeros(s);D0=np.diag(K);valid=D0>0
    ng=sum(np.count_nonzero(valid&(g[2]>=2)&(g[3]>0)) for g in groups)
    for S,S2,N,span in groups:
        m,v=moments(S,S2,N);mean+=m
        di+=np.divide(v,N,out=np.zeros(s),where=N>=2)
        vv=upper_var(v,N//2,span,eta_v/max(1,ng));dv+=np.divide(vv,N,out=np.zeros(s),where=N>=2)
    T=mean@K@mean-D0@di;B=np.sqrt(dv)[:,None]*K*np.sqrt(dv)[None,:];b=np.linalg.eigvalsh(B)[-1] if len(B) else 0.;tr=np.sum(B*B);k=(1-delta)/delta;a=4*k*max(0,b);z=max(T,0);U=z+a/2+np.sqrt(a*z+a*a/4+4*k*tr)
    return U,T,dv

def run_case(name,B,p,mu,n,m,t,reps=100):
    rng=np.random.default_rng(553601+n+m+int(100*t)+sum(map(ord,name)));s=len(p);rows=[];qtrue=true_gap(B,p,mu)
    # Binary h, with heterogeneous unknown within-cell means; bounded r=mu+t(h-Eh)+noise.
    prob=np.linspace(.45,.55,s);h=.6;hs=h*np.array([-1,-1,1,1]);noise=.05*np.array([-1,1,-1,1]);eh=h*(2*prob-1)
    r=mu[:,None]+t*(hs[None,:]-eh[:,None])+noise[None,:];assert abs(r).max()<=1+1e-12
    P=np.stack([(1-prob)/2,(1-prob)/2,prob/2,prob/2],axis=1)
    for rep in range(reps):
        N=rng.multinomial(n,p);V=rng.multinomial(m,p);C=np.array([rng.multinomial(int(k),pe) for k,pe in zip(N,P)]);plus=rng.binomial(V,prob);Sh=h*(2*plus-V);Sh2=V*h*h
        R=np.sum(C*r,axis=1);R2=np.sum(C*r*r,axis=1)
        ch=choices(B,N,V,'occupancy',False);_,c,pen,lam,tau,a,q,H,vc,bm,cap,mass=ch;K=np.diag(a-q)+H@H.T
        rec={'exponential':(eval_choice(ch,N,R,R2),np.nan,np.nan)}
        for name0,power in [('variance_raw',0.),('cv_full',1.),('cv_count',-1.)]:
            l=np.where(V>=2, np.divide(V,N+V,out=np.zeros(s,dtype=float),where=N+V>0) if power<0 else power,0.)
            A=r-l[:,None]*hs;Sa=np.sum(C*A,axis=1);Sa2=np.sum(C*A*A,axis=1)
            groups=[(Sa,Sa2,N,2+2*h*l),(l*Sh,l*l*Sh2,V,2*h*l)]
            U,T,dv=var_bound(K,mu,V,groups);U=min(1,min(a.sum(),U)+mass+pen)
            # exact conditional variance proxy for diagnostic only.
            dh=h*h-eh*eh;vr=(t-l)**2*dh+.05**2;d0=np.divide(vr,N,out=np.zeros(s),where=N>0)+np.divide(l*l*dh,V,out=np.zeros(s),where=V>0)
            rec[name0]=(U,T,np.sum(dv*np.diag(K)))
            if name0=='cv_count':
                dtrue=d0
        for method,(U,T,vd) in rec.items():rows.append(dict(case=name,n=n,m=m,t=t,rep=rep,method=method,U=U,true_gap=qtrue,coverage=U+1e-9>=qtrue,useful=U<=.05,variance_diag_upper=vd,T=T))
    return rows

def verify():
    # independent exact moments from finite outcome counts (two independent sources per cell).
    import itertools
    from scipy.stats import binom
    rng=np.random.default_rng(8281);worst=0.;ratio=0.;states=0
    for _ in range(200):
        s=2;N=rng.integers(2,5,size=s);V=rng.integers(2,5,size=s);p=rng.uniform(.05,.95,(2,s));amp=rng.uniform(.1,.5,(2,s));K0=rng.normal(size=(s,s));K=K0@K0.T;mu=(amp*(2*p-1)).sum(0);J=mu@K@mu;d=(amp[0]**2*4*p[0]*(1-p[0]))/N+(amp[1]**2*4*p[1]*(1-p[1]))/V;D=np.sqrt(d)[:,None]*K*np.sqrt(d)[None,:];b=np.linalg.eigvalsh(D)[-1];bound=4*b*J+4*np.sum(D*D);mean=0.;second=0.
        for c in itertools.product(*(range(int(x)+1) for x in np.r_[N,V])):
            c=np.array(c).reshape(2,s);Ns=np.stack([N,V]);prob=np.prod(binom.pmf(c,Ns,p));m=amp*(2*c/Ns-1);samplevar=Ns/(Ns-1)*(amp*amp-m*m);T=m.sum(0)@K@m.sum(0)-np.diag(K)@(samplevar/Ns).sum(0);mean+=prob*T;second+=prob*T*T;states+=1
        worst=max(worst,abs(mean-J));ratio=max(ratio,(second-mean*mean)/bound);assert abs(mean-J)<1e-10 and second-mean*mean<=bound+1e-10
    pd.DataFrame([dict(configs=200,states=states,max_mean_error=worst,max_variance_ratio=ratio)]).to_csv('/mnt/data/control_exact.csv',index=False)

def main():
    verify();rows=[]
    # 16 disjoint short cycles, null or small positive represented signal.
    _,B,p,mu,_=cases('circuit')[-2];z=np.tile([1,1,-1,-1],16)
    for name,m0 in [('conditional_null',np.zeros(len(p))),('cancel_small',.1+.1*z)]:
        for n,m in ((4096,16384),(16384,65536)):
            for t in (0.,.5,1.):rows+=run_case(name,B,p,m0,n,m,t,100)
    df=pd.DataFrame(rows);df.to_csv('/mnt/data/control_variate_raw.csv',index=False);df.groupby(['case','n','m','t','method']).agg(median_U=('U','median'),coverage=('coverage','mean'),useful=('useful','mean'),median_var_upper=('variance_diag_upper','median'),mean_T=('T','mean')).reset_index().to_csv('/mnt/data/control_variate_summary.csv',index=False)
if __name__=='__main__':main()
