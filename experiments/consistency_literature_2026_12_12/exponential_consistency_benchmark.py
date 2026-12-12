"""Explicit exponential conditional quadratic upper bounds via split averaging.
Same draws as consistency_benchmark.py. Exact-arithmetic theorem; float64 pilot.
"""
from pooled_consistency_refinement import *

def exp_upper(T,n,beta,v,c,delta):
    # SubGaussian linear part; subgamma degenerate part; union delta/2 each.
    l=np.log(2/delta);z=max(0,T+np.sqrt(2*v*l)+c*l);a=8*beta*l/n
    return z+a/2+np.sqrt(a*z+a*a/4)

def counts(N):
    i=np.divide(1,N//2,out=np.zeros_like(N,dtype=float),where=N>=2)
    j=np.divide(1,N-N//2,out=np.zeros_like(N,dtype=float),where=N>=2)
    return i,j

def diag_cross(a,i,j):
    return np.sum(a*a*i*j),np.sqrt(np.max(a*i)*np.max(a*j))

def refexp(N,R,R2,delta=.04,eta=.01):
    n=N.sum();w=N/n;mu,u=stats(N,R,R2);i,j=counts(N);a=np.where(N>=2,w,0.);v,c=diag_cross(a,i,j)
    Uj=min(1,exp_upper(w@u+np.sum(N==1)/n,n,1.,v,c,delta))
    return min(1,invert(Uj,2*np.log(1/eta)/n,0))

def partexp(circs,N,R,R2,delta=.04,eta=.01):
    n=N.sum();w=N/n;mu,u=stats(N,R,R2);i,j=counts(N);a=np.where(N>=2,w,0.);v,c=diag_cross(a,i,j);T=w@u;A=1.
    for ix,z in circs:
        A=max(A,np.sum(abs(z))/min(abs(z))-1)
        if not (N[ix]>=2).all():continue
        den=np.sum(z*z/w[ix]);T-=((z@mu[ix])**2+(z*z)@(u[ix]-mu[ix]**2))/den
        v+=-2*np.sum(w[ix]*z*z*i[ix]*j[ix])/den+np.sum(z*z*i[ix])*np.sum(z*z*j[ix])/den**2
    Uj=min(1,exp_upper(T+np.sum(N==1)/n,n,1.,max(0,v),c,delta))
    if not circs:return min(1,invert(Uj,2*np.log(1/eta)/n,0))
    x=np.sqrt(2*np.log(2/eta)/n);b=np.sqrt(Uj)+x;cc=A*x*(np.sqrt(Uj)+x/3)
    return min(1,((b+np.sqrt(b*b+4*cc))/2)**2)

def poolexp(B,V,N,R,R2,eta=.01,delta=.03,design=.01):
    n=N.sum();s=len(N);count=N+V;M=count.sum();w=count/M;emp=N/n;keep=N>=2;mu,u=stats(N,R,R2);i,j=counts(N)
    lower=np.nan_to_num(beta.ppf(eta/s,count,M-count+1),nan=0.);opts=[]
    for tau in (1.,2.,4.,np.inf):
        a=np.where(keep,np.minimum(w,tau*emp if np.isfinite(tau) else w),0.);q=np.minimum(a,lower);ix=np.flatnonzero(q>0);pred=0.;h=a-q
        ar=np.divide(a,emp,out=np.zeros(s),where=emp>0);bm=ar.max();mass=1-a.sum();vc=np.sum(h*h*i*j);c=np.sqrt(np.max(a*i)*np.max(a*j))
        if len(ix):
            Q,_=qr(np.sqrt(q[ix])[:,None]*B[ix],mode='economic');H=np.sqrt(q[ix])[:,None]*Q
            pred=np.sum((mu[ix]@H)**2)+(H*H).sum(1)@(u[ix]-mu[ix]**2)
            vc+=2*np.sum(h[ix]*i[ix]*j[ix]*(H*H).sum(1))+np.sum((H.T@(i[ix,None]*H))*(H.T@(j[ix,None]*H)))
        T=h@u+pred;Uj=min(a.sum(),exp_upper(T,n,bm,vc,c,delta));pen=np.sqrt(np.log(1/design)/(2*M));U=min(1,Uj+mass+pen)
        proxy=exp_upper(.01,n,bm,vc,c,delta)+mass
        opts.append((proxy,U,tau))
    return min(opts,key=lambda x:x[0])[1]

def replay_exp(group,start,end):
    out=[]
    for i,(name,B,p,mu,reps) in enumerate(cases(group)):
        if not start<=i<end:continue
        q=true_gap(B,p,mu);cs=exact_circuits(B);print(name,flush=True)
        for n,m in [(4096,0),(16384,0),(16384,65536)]:
            seed=2026121219+i*100000+n+m;rng=np.random.default_rng(seed);bs=512;nb=n//bs
            for rep in range(reps):
                P=rng.multinomial(4096,p);V=rng.multinomial(m,p) if m else np.zeros(len(p),int)
                NN,RR,RR2=map(np.asarray,zip(*(sample(rng,bs,p,mu,None) for _ in range(nb))));N=NN.sum(0);R=RR.sum(0);R2=RR2.sum(0);ns=max(1,nb//8);circ=pick(cs,NN[:ns].sum(0),RR[:ns].sum(0))
                Nt=NN[ns:].sum(0);Rt=RR[ns:].sum(0);R2t=RR2[ns:].sum(0)
                rec={'refinement_exp':refexp(N,R,R2),'partial_exp':partexp(circ,Nt,Rt,R2t),'pooled_exp':poolexp(B,V,N,R,R2)}
                for method,U in rec.items():out.append(dict(case=name,n=n,m=m,rep=rep,seed=seed,method=method,U=U,true_gap=q,refinement_gap=p@(mu*mu),covered=U+1e-9>=q,useful=U<=.05,false_cert=(q>.05 and U<=.05)))
    pd.DataFrame(out).to_csv(f'/mnt/data/exp_{group}_{start}_{end}.csv',index=False)
if __name__=='__main__':
    import sys;replay_exp(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
