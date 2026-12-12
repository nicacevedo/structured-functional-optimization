"""Known-partition tolerant minimax: exact algebra and exploratory simulations."""
from fractions import Fraction as F
from itertools import product
from math import comb, sqrt, exp, log
from pathlib import Path
import csv
import numpy as np
from scipy.special import logsumexp, gammaln, xlogy
from scipy.stats import binom
OUT=Path(__file__).parent

def wf_exact(p,g,n):
    sig=[F(1,n*n)+v/n for v in p]
    order=sorted(range(len(p)), key=lambda i:p[i]/sig[i]); left=g; den=sum(sig); q=[F(0)]*len(p)
    for i in order:
        q[i]=min(p[i],left*sig[i]/den);left-=q[i];den-=sig[i]
    assert left==0
    return q,sig

def wf(p,g,n):
    # Float grouped or ungrouped water filling, using per-coordinate caps and multiplicities.
    return wf_group(p,np.ones(len(p)),g,n)

def wf_group(p,m,g,n):
    p=np.asarray(p,float);m=np.asarray(m,float);sig=1/n**2+p/n
    lo=0.;hi=max(p/sig)
    for _ in range(64):
        mid=(lo+hi)/2
        if np.dot(m,np.minimum(p,mid*sig))<g:lo=mid
        else:hi=mid
    q=np.minimum(p,hi*sig);D=np.dot(m,q*q/sig)
    return q,sig,D

def root(p,m,g):
    lo=1.;hi=2.
    while wf_group(p,m,g,hi)[2]<1:hi*=2
    for _ in range(55):
        mid=(lo+hi)/2
        if wf_group(p,m,g,mid)[2]<1:lo=mid
        else:hi=mid
    return hi

def exact():
    rng=np.random.default_rng(1201); cases=grid=varcases=0
    for d in range(2,6):
        for _ in range(16):
            raw=list(map(int,rng.integers(1,5,d)));S=sum(raw);p=[F(v,S) for v in raw];a=F(1,S);b=F(S-1,S);g=b-a
            if g<=0:continue
            n=int(rng.integers(2,20));q,sig=wf_exact(p,g,n);w=[x/y for x,y in zip(q,sig)];D=sum(x*y for x,y in zip(w,q));assert sum(q)==g
            low=[tuple(F(x,S) for x in v) for v in product(*(range(u+1) for u in raw)) if sum(v)<=1]
            high=[tuple(F(x,S) for x in v) for v in product(*(range(u+1) for u in raw)) if sum(v)>=S-1]
            for v0 in low:
                for v1 in high:
                    assert sum(z*(y-x) for z,x,y in zip(w,v0,v1))>=D;grid+=1
            c=[a*(pi-qi)/(1-g) for pi,qi in zip(p,q)];assert sum(c)==a and all(x+y<=z for x,y,z in zip(c,q,p))
            # rational conditional means, exact U-stat Hoeffding moments
            mu=[F(int(x),4) for x in rng.integers(-4,5,d)];T=sum(wi*pi*mi**2 for wi,pi,mi in zip(w,p,mu));e2=sum(wi**2 for wi in w);v1=sum(wi**2*pi*mi**2 for wi,pi,mi in zip(w,p,mu))-T*T;v2=e2-T*T-2*v1
            assert v1>=0 and v2>=0 and 4*v1/n+2*v2/(n*(n-1))<=4*D;varcases+=1;cases+=1
    print('exact waterfill cases',cases,'pair inequalities',grid,'variance cases',varcases)

def sym_count(t,u):
    j=np.arange(t+1);z=sqrt(u);r=(1+z)/2
    return (binom.pmf(j,t,r)+binom.pmf(j,t,1-r))/2

def contraction():
    # Binomial visit count mixture: conditional Hellinger exact up to float arithmetic.
    rows=[]
    for n in [2,8,32,128,512]:
        for p in [.0001,.005,.02,.1,.5,.95]:
            visits=np.arange(n+1);pv=binom.pmf(visits,n,p)
            for c in [.1,.333333333333,.8]:
                for delta in [.01,.1,.49,.8,1.]:
                    u0=c*(1-delta);u1=u0+delta
                    hs=np.array([np.sum((np.sqrt(sym_count(t,u0))-np.sqrt(sym_count(t,u1)))**2) for t in visits])
                    H=float(pv@hs);scale=(p*delta)**2/(1/n**2+p/n)
                    rows.append((n,p,c,delta,H,scale,H/scale))
    with (OUT/'contraction.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['n','p','c','delta','hellinger2','metric','ratio']);w.writerows(rows)
    print('contraction cases',len(rows),'max ratio',max(x[-1] for x in rows))

def fill_linear(p,w,total,reverse=False):
    v=np.zeros(len(p));left=total
    for i in np.argsort(-w if reverse else w):
        v[i]=min(p[i],left);left-=v[i]
        if left<1e-14:break
    return v

def simulate():
    rng=np.random.default_rng(451);a=.25;b=.5;g=b-a;rows=[]
    for d in [32,256,2048]:
        for profile,h in [('uniform',None),('heavy90',.1),('critical',.24),('tail50',.5)]:
            p=np.ones(d)/d if h is None else np.r_[1-h,np.full(d-1,h/(d-1))]
            nstar=root(p,np.ones(d),g)
            for mult in [1,4,16,64]:
                n=max(2,int(np.ceil(mult*nstar)));q,sig,D=wf(p,g,n);w=q/sig
                low=fill_linear(p,w,a,True);high=fill_linear(p,w,b);threshold=(w@low+w@high)/2
                assert abs((w@high-w@low)-D)<1e-7*max(1,D)
                c=a*(p-q)/(1-g)
                for label,v in [('low_extreme',low),('high_extreme',high),('low_mixture',c),('high_mixture',c+q)]:
                    mu=np.sqrt(np.clip(v/p,0,1));probs=np.column_stack((p*(1-mu)/2,p*(1+mu)/2)).ravel();counts=rng.multinomial(n,probs,size=250).reshape(250,d,2);S=counts[:,:,1]-counts[:,:,0];C=counts.sum(axis=2)
                    U=(S*S-C)@(w/p)/(n*(n-1));err=np.mean(U>threshold) if label.startswith('low') else np.mean(U<=threshold)
                    rows.append((d,profile,mult,n,nstar,D,label,err,float(U.mean()),float(w@v),threshold,250))
    with (OUT/'power.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['d','profile','mult','n','nstar','metric','hypothesis','error','mean','truth','threshold','reps']);w.writerows(rows)
    print('power rows',len(rows),'draws',sum(x[-1] for x in rows));
    for mult in [1,4,16,64]:print('mult',mult,'max error',max(x[7] for x in rows if x[2]==mult))

def scaling():
    rows=[];g=.25
    for e in [1/8,1/16,1/32,1/64,1/128,1/256]:
        h=g-e;m=int(np.ceil(e**-4));p=np.array([1-h,h/m]);mult=np.array([1,m]);nstar=root(p,mult,g);s=sqrt(e**2+h*h/m)
        rows.append((e,m,1/s,nstar,nstar*e**2,nstar*s))
    with (OUT/'critical_scaling.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['epsilon','tail_cells','exact_null_scale_at_gap','tolerant_scale','tolerant_times_epsilon_squared','ratio']);w.writerows(rows)
    print('critical scale ratios',[(x[0],round(x[-1],2)) for x in rows])
if __name__=='__main__':
    exact();scaling();simulate();contraction()
