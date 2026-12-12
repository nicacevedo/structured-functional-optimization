"""Exploratory finite-support partial consistency and matched-budget baselines.
Run with group circuit or tree; float64 not certified arithmetic.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd,sympy as sp
from scipy.linalg import qr
from scipy.stats import beta
from scipy.optimize import brentq
from scipy.special import xlogy
from geometry_validation_benchmark import sample,true_gap,upper_mean,cantelli,make_circuit,tree_population,public_population,frame,geometry,upper
from refinement_baseline_benchmark import bounds,invert
from trained_residual_stress import build
from weighted_geometry_pilot import cellwise,oracle

def kl_upper(x,k,delta=.05):
    t=np.log(1/delta)/k;x=float(np.clip(x,0,1))
    if x==0:return -np.expm1(-t)
    if x==1:return 1.
    f=lambda p:xlogy(x,x/p)+xlogy(1-x,(1-x)/(1-p))-t
    return 1. if f(1-1e-14)<=0 else min(1,brentq(f,x,1-1e-14)+1e-12)

def stats(N,R,R2):
    mu=np.divide(R,N,out=np.zeros_like(R,dtype=float),where=N>0)
    u=np.divide(R*R-R2,N*(N-1),out=np.zeros_like(mu),where=N>1)
    return mu,u

def exact_circuits(B,maxcand=10000):
    X=np.rint(B).astype(np.int64);assert np.array_equal(X,B)
    s=len(B);out=[];buckets={};seen=set()
    for i in range(s):
        for j in range(i+1,s):
            key=(X[i]+X[j]).tobytes();old=buckets.get(key)
            if old is None:buckets[key]=(i,j);continue
            k,l=old
            if len({i,j,k,l})!=4:continue
            ix=np.array([i,j,k,l]);z=np.array([1.,1.,-1.,-1.]);sig=tuple(sorted(ix))
            if sig in seen:continue
            seen.add(sig);assert np.all(z@X[ix]==0);out.append((ix,z))
            if len(out)>=maxcand:return out
    if s-B.shape[1]==1 and s<=100 and not out:
        zz=sp.Matrix(X).T.nullspace();assert len(zz)==1
        z=np.asarray(zz[0],float).ravel();ix=np.flatnonzero(z);out.append((ix,z[ix]/np.min(abs(z[ix]))))
    return out

def pick(cands,N,R):
    mu=np.divide(R,N,out=np.zeros_like(R,dtype=float),where=N>0);p=(N+.5)/(N.sum()+.5*len(N));scored=[]
    for ix,z in cands:
        if N[ix].min()<2:continue
        val=(z@mu[ix])**2/np.sum(z*z/p[ix]);scored.append((val,ix,z))
    scored.sort(key=lambda a:a[0],reverse=True);used=set();ans=[]
    for val,ix,z in scored:
        if not any(i in used for i in ix):ans.append((ix,z));used.update(ix)
    return ans

def partial(circs,N,R,R2,delta=.04,eta=.01):
    n=N.sum();w=N/n;mu,u=stats(N,R,R2);keep=N>=2;T=w@u;tr=float(keep.sum());A=1.
    for ix,z in circs:
        A=max(A,np.sum(abs(z))/min(abs(z))-1)
        if not keep[ix].all():continue
        den=np.sum(z*z/w[ix]);T-=((z@mu[ix])**2+(z*z)@(u[ix]-mu[ix]**2))/den;tr-=1
    k=(1-delta)/delta;Uj=min(1,invert(T+np.sum(N==1)/n,4*k/n,4*k*tr/n**2))
    if not circs:return min(1,invert(Uj,2*np.log(1/eta)/n,0)),A
    x=np.sqrt(2*np.log(2/eta)/n);b=np.sqrt(Uj)+x;c=A*x*(np.sqrt(Uj)+x/3)
    return min(1,((b+np.sqrt(b*b+4*c))/2)**2),A

def joint(B,V,N,R,R2,eta=.01,delta=.025,aux=.005,design=.01):
    n=N.sum();s=len(N);w=N/n;mu,u=stats(N,R,R2);count=N+V;m=count.sum()
    q=np.minimum(w,np.nan_to_num(beta.ppf(eta/s,count,m-count+1),nan=0.));q=np.where(N>=2,q,0.);ix=np.flatnonzero(q>0);pred=0.
    if len(ix):
        # No truncation: QR may enlarge span, conservative in exact arithmetic.
        Q,_=qr(np.sqrt(q[ix])[:,None]*B[ix],mode='economic');H=np.sqrt(q[ix])[:,None]*Q
        pred=np.sum((mu[ix]@H)**2)+(H*H).sum(1)@(u[ix]-mu[ix]**2)
    T=(w-q)@u+pred;r=np.divide(q,w,out=np.zeros(s),where=w>0);rep=N>=2;tr=np.sum((1-r[rep])**2)
    if len(ix):tr+=2*np.dot((1-r[ix])*r[ix],np.sum(Q*Q,axis=1))+np.sum((Q.T@(r[ix,None]*Q))**2)
    k=(1-delta)/delta;Uj=min(1,invert(T+np.sum(N==1)/n,4*k/n,4*k*tr/n**2))
    kx=(1-aux)/aux;Uref=min(1,invert(w@u+np.sum(N==1)/n,4*kx/n,4*kx*rep.sum()/n**2));t=np.log(1/design)/n;pen=t+np.sqrt(t*t+2*t*Uref)
    return min(1,Uj+pen),q.sum(),tr

def block_saa(B,N,R,R2):
    raw=[];deb=[]
    for C,S,S2 in zip(N,R,R2):
        n=C.sum();w=C/n;mu,u=stats(C,S,S2);raw.append(true_gap(B,w,mu));ix=np.flatnonzero(C>=2)
        T=0.
        if len(ix):
            Q,_=qr(np.sqrt(w[ix])[:,None]*B[ix],mode='economic');H=np.sqrt(w[ix])[:,None]*Q;T=np.sum((mu[ix]@H)**2)+(H*H).sum(1)@(u[ix]-mu[ix]**2)
        deb.append(np.clip(T+np.sum(C==1)/n,0,1))
    return kl_upper(np.mean(raw),len(raw)),kl_upper(np.mean(deb),len(deb))

def run(name,B,p,mu,cands,n,m,reps,seed):
    rng=np.random.default_rng(seed);q=true_gap(B,p,mu);out=[];bs=512;nb=n//bs
    for rep in range(reps):
        P=rng.multinomial(4096,p);V=rng.multinomial(m,p) if m else np.zeros(len(p),int)
        NN,RR,RR2=map(np.asarray,zip(*(sample(rng,bs,p,mu,None) for _ in range(nb))));N=NN.sum(0);R=RR.sum(0);R2=RR2.sum(0)
        ns=max(1,nb//8);circ=pick(cands,NN[:ns].sum(0),RR[:ns].sum(0));Nt=NN[ns:].sum(0);Rt=RR[ns:].sum(0);R2t=RR2[ns:].sum(0)
        up,A=partial(circ,Nt,Rt,R2t);ju,mass,tr=joint(B,V,N,R,R2);saa,bsaa=block_saa(B,NN,RR,RR2)
        rec={'refinement':bounds(N,R,R2)[0],'refinement_split':bounds(Nt,Rt,R2t)[0],'energy':upper_mean(R2.sum()/n,n,.05),'oracle':oracle(B,p,R2,R,n),'partial_circuits':up,'joint_lower':ju,'SAA_KL':saa,'debiased_SAA_KL':bsaa}
        if m:
            gs=[geometry(frame(B,P,c),V,p,.015/3)[0] for c in ('full','clip2','f8')];g=min(gs,key=lambda g:np.inf if g is None else cantelli(.01,n,g[2],g[3],.025)+V@g[1]/m)
            rec['matrix_select']=upper(g,N,R,R2)[0];rec['cellwise']=cellwise(B,V,N,R,R2,p,mu)[0]
        qp=p@(mu*mu)-sum((z@mu[ix])**2/np.sum(z*z/p[ix]) for ix,z in circ)
        for method,U in rec.items():out.append(dict(case=name,n=n,m=m,rep=rep,seed=seed,d=B.shape[1],s=len(p),candidate_circuits=len(cands),selected_circuits=len(circ),partial_A=A,partial_gap=qp,true_gap=q,refinement_gap=p@(mu*mu),lower_mass=mass,joint_effective_rank=tr,method=method,U=U,covered=U+1e-9>=q,useful=U<=.05,false_cert=(q>.05 and U<=.05)))
    return out

def cases(group):
    out=[]
    if group=='circuit':
        for k in (4,8):
            for sc in ('misspecified_null','positive','null'):
                B,p,mu,_=make_circuit(k,sc);out.append((f'triple{k}_{sc}',B,p,mu,100))
        for defect in (.0,.08,.32):
            s=64;B=np.zeros((s,48));z=np.array([1.,1.,-1.,-1.]);b=np.array([[1,0,0],[1,1,1],[1,1,0],[1,0,1]],float)
            for j in range(16):B[4*j:4*j+4,3*j:3*j+3]=b
            p=np.ones(s)/s;mu=np.tile(np.sqrt(defect)*z,16)+.1;out.append((f'blocks16_defect{defect}',B,p,mu,100))
    if group=='tree':
        for label,source in [('uniform',tree_population(167,3,False,k=12)),('correlated',tree_population(167,3,True,k=12)),('diabetes',public_population('diabetes',167,3,16))]:
            B,p,mu,_=source
            for sc,mm in build(B,p,mu):
                if sc in ('noise_same','cancellation_null','cancellation_small'):out.append((label+'_'+sc,B,p,mm,40))
    return out
if __name__=='__main__':
    import sys
    group=sys.argv[1];start=int(sys.argv[2]) if len(sys.argv)>2 else 0;end=int(sys.argv[3]) if len(sys.argv)>3 else 100
    for i,(name,B,p,mu,reps) in enumerate(cases(group)):
        if not start<=i<end:continue
        c=exact_circuits(B);print('case',i,name,'s',len(p),'d',B.shape[1],'circuits',len(c),flush=True);out=[]
        for n,m in [(4096,0),(16384,0),(16384,65536)]:out.extend(run(name,B,p,mu,c,n,m,reps,2026121219+i*100000+n+m))
        pd.DataFrame(out).to_csv(f'/mnt/data/consistency_{group}_{i}.csv',index=False)
