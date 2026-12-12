"""Pooled design version of conditional joint consistency certificate.
Replays the original benchmark seeds. Individual confidence >=.95 in exact arithmetic.
"""
from consistency_benchmark import *

def pooled(B,V,N,R,R2,eta=.01,delta=.03,design=.01):
    n=N.sum();s=len(N);count=N+V;M=count.sum();w=count/M;emp=N/n;keep=N>=2
    mu,u=stats(N,R,R2)
    lower=np.nan_to_num(beta.ppf(eta/s,count,M-count+1),nan=0.)
    opts=[]
    for tau in (1.,2.,4.,np.inf):
        a=np.where(keep,np.minimum(w,tau*emp if np.isfinite(tau) else w),0.)
        q=np.minimum(a,lower);ix=np.flatnonzero(q>0);pred=0.
        ar=np.divide(a,emp,out=np.zeros(s),where=emp>0);r=np.divide(q,emp,out=np.zeros(s),where=emp>0)
        tr=np.sum((ar-r)**2);beta_max=ar.max();mass=1-a.sum()
        if len(ix):
            Q,_=qr(np.sqrt(q[ix])[:,None]*B[ix],mode='economic');H=np.sqrt(q[ix])[:,None]*Q
            pred=np.sum((mu[ix]@H)**2)+(H*H).sum(1)@(u[ix]-mu[ix]**2)
            tr+=2*np.dot((ar[ix]-r[ix])*r[ix],np.sum(Q*Q,axis=1))+np.sum((Q.T@(r[ix,None]*Q))**2)
        T=(a-q)@u+pred;k=(1-delta)/delta
        Uj=min(a.sum(),invert(T,4*k*beta_max/n,4*k*tr/n**2))
        pen=np.sqrt(np.log(1/design)/(2*M))
        U=min(1,Uj+mass+pen)
        proxy=invert(.01,4*k*beta_max/n,4*k*tr/n**2)+mass
        opts.append((proxy,U,tau,mass,beta_max,tr,q.sum()))
    # Geometry-only selection: all proxy quantities depend solely on counts and B.
    return min(opts,key=lambda z:z[0])

def replay(group,start,end):
    out=[]
    for i,(name,B,p,mu,reps) in enumerate(cases(group)):
        if not start<=i<end:continue
        q=true_gap(B,p,mu);print(name,flush=True)
        for n,m in [(4096,0),(16384,0),(16384,65536)]:
            seed=2026121219+i*100000+n+m;rng=np.random.default_rng(seed);bs=512;nb=n//bs
            for rep in range(reps):
                P=rng.multinomial(4096,p);V=rng.multinomial(m,p) if m else np.zeros(len(p),int)
                NN,RR,RR2=map(np.asarray,zip(*(sample(rng,bs,p,mu,None) for _ in range(nb))));N=NN.sum(0);R=RR.sum(0);R2=RR2.sum(0)
                _,U,tau,mass,b,tr,qmass=pooled(B,V,N,R,R2)
                out.append(dict(case=name,n=n,m=m,rep=rep,seed=seed,method='pooled_joint',U=U,true_gap=q,refinement_gap=p@(mu*mu),covered=U+1e-9>=q,useful=U<=.05,false_cert=(q>.05 and U<=.05),tau=tau,mass=mass,beta=b,trace2=tr,lower_mass=qmass))
    pd.DataFrame(out).to_csv(f'/mnt/data/pooled_{group}_{start}_{end}.csv',index=False)
if __name__=='__main__':
    import sys;replay(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
