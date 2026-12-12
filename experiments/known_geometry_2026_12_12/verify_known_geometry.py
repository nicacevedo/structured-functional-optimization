"""Exact water-fill, U-stat variance and sign-mixture tests; exploratory power."""
from fractions import Fraction as F
from itertools import product
from math import comb, exp, sqrt
import csv, random
from pathlib import Path
import numpy as np
ROOT=Path(__file__).parent

def waterfill(p,b):
    left=b; remaining=len(p); out=[]
    for x in sorted(enumerate(p),key=lambda t:t[1]):
        i,w=x; u=min(w,left/remaining); out.append((i,u)); left-=u; remaining-=1
    q=[x for i,x in sorted(out)]; assert left==0
    return q

def exact_checks():
    rng=random.Random(179); checks=0; comparisons=0; mixtures=0
    for d in range(2,6):
        for rep in range(12):
            raw=[rng.randint(1,5) for _ in range(d)]; S=sum(raw); p=[F(x,S) for x in raw]
            b=F(rng.randint(1,S-1),S); q=waterfill(p,b); s2=sum(x*x for x in q)
            assert sum(q)==b and all(0<=v<=w for v,w in zip(q,p))
            # Exact exhaustive bounded integer-grid alternatives. Convex first-order condition.
            for a in product(*(range(v+1) for v in raw)):
                if sum(a)<b*S: continue
                a=[F(v,S) for v in a]; assert sum(x*y for x,y in zip(q,a))>=s2
                assert sum(x*x for x in a)>=s2; comparisons+=1
            # Known-law binary outcome: exact first and second moments of pair kernel.
            m=[F(rng.randint(-4,4),4) for _ in p]
            prob=[w*(1+y*u)/2 for w,u in zip(p,m) for y in [-1,1]]
            states=list(product(range(d),[-1,1]))
            def h(a,b):
                i,y=a;j,z=b;return q[i]/p[i]*y*z if i==j else F(0)
            T=sum(qi*pi*mi*mi for qi,pi,mi in zip(q,p,m)); e2=sum(qi*qi for qi in q)
            g=[sum(pr*h(a,bb) for pr,bb in zip(prob,states)) for a in states]
            assert sum(pr*gi for pr,gi in zip(prob,g))==T
            assert sum(pa*pb*h(a,bb)**2 for pa,a in zip(prob,states) for pb,bb in zip(prob,states))==e2
            v1=sum(pr*gi*gi for pr,gi in zip(prob,g))-T*T
            v2=e2-T*T-2*v1
            assert v1<=max(q)*T and v2>=0
            # n=3 full enumeration, compare U-statistic variance with Hoeffding decomposition.
            for n in [3]:
                ex=ex2=F(0)
                for ids in product(range(2*d),repeat=n):
                    w=prob[ids[0]]*prob[ids[1]]*prob[ids[2]]
                    val=sum(h(states[ids[i]],states[ids[j]]) for i,j in [(0,1),(0,2),(1,2)])/3
                    ex+=w*val;ex2+=w*val*val
                assert ex==T and ex2-ex*ex==4*v1/n+2*v2/(n*(n-1))
            checks+=1
            # Exact chi-square mixture expression, n=1..6. Compare log upper.
            for n in range(1,7):
                chi=sum((1+sum(x*y for x,y in zip(q,sgn)))**n for sgn in product([-1,1],repeat=d))/2**d-1
                assert chi>=0 and float(chi)<=exp(n*n*float(s2)/2)-1+1e-12
                mixtures+=1
    print('exact variance/waterfill cases',checks,'grid alternative comparisons',comparisons,'exact mixture moments',mixtures)

def simulate():
    rng=np.random.default_rng(20261212); b=.5; rows=[]
    for d in [16,64,256,1024]:
        for profile in ['uniform','heavy','tail50']:
            p=np.ones(d)/d if profile=='uniform' else np.r_[1-(.1 if profile=='heavy' else .5),np.full(d-1,(.1 if profile=='heavy' else .5)/(d-1))]
            q=np.array(waterfill([F(str(x)) for x in p],F(1,2)),float); norm=np.linalg.norm(q); T0=norm**2/2
            for mult in [.5,1,2,4,8,16]:
                n=max(2,int(np.ceil(mult/norm)))
                for kind in ['null','least_favorable','heavy_signal']:
                    mu=np.zeros(d) if kind=='null' else np.sqrt(q/p) if kind=='least_favorable' else np.sqrt(np.array(waterfill([F(str(x)) for x in p[::-1]],F(1,2)))[::-1].astype(float)/p)
                    # heavy_signal replaced by a concentrated alternative where feasible
                    if kind=='heavy_signal':
                        left=b; a=np.zeros(d)
                        for i in np.argsort(-p):
                            a[i]=min(p[i],left);left-=a[i]
                        mu=np.sqrt(a/p)
                    fail=0; vals=[]
                    for rep in range(250):
                        counts=rng.multinomial(n,np.ravel(np.column_stack((p*(1-mu)/2,p*(1+mu)/2)))).reshape(d,2)
                        S=counts[:,1]-counts[:,0]; C=counts.sum(axis=1)
                        u=np.dot(q/p,S*S-C)/(n*(n-1)); vals.append(u)
                        fail+= (u>T0) if kind=='null' else (u<=T0)
                    rows.append([d,profile,mult,n,kind,fail,250,float(np.mean(vals)),float(np.dot(q,p*mu**2)),float(b*b/norm**2)])
    with (ROOT/'known_geometry_power.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['d','profile','mult','n','hypothesis','errors','reps','mean_stat','true_stat','effective_rank']);w.writerows(rows)
    print('power rows',len(rows),'draws',sum(x[6] for x in rows))
    for profile in ['uniform','heavy','tail50']:
        for m in [1,4,16]:
            x=[v for v in rows if v[1]==profile and v[2]==m]; print(profile,m,'worst error',max(v[5]/v[6] for v in x),'d1024 samples',next(v[3] for v in x if v[0]==1024))
if __name__=='__main__': exact_checks(); simulate()
