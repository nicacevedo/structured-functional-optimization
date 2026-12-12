"""Overlapping exact circuits, ridge lower defect and pilot-directed probability allocation.
All comparison targets identical. Float64 exploratory only; no rank truncation for defect.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd
from scipy.linalg import qr,solve
from scipy.stats import beta
from consistency_benchmark import cases,exact_circuits,stats,true_gap
from occupancy_joint import lower
from exponential_consistency_benchmark import exp_upper,counts

def select(B,N,R,kmax=64):
    seen=np.flatnonzero(N>=2);s=len(N);cc=exact_circuits(B[seen]) if len(seen)>3 else [];p=np.maximum(N,1)/N.sum();mu=np.divide(R,N,out=np.zeros(s),where=N>0);zlist=[]
    for ix,z in cc:
        col=np.zeros(s);col[seen[ix]]=z;assert np.max(abs(col@B))<1e-12;zlist.append(col)
    if not zlist:return np.zeros((s,0)),np.zeros((s,0)),np.zeros((s,0))
    Z=np.stack(zlist,axis=1);W=Z/np.sqrt(p[:,None]);norm=np.linalg.norm(W,axis=0);W=W/norm;u=np.sqrt(p)*mu;score=(W.T@u)**2;used=np.zeros(s,bool);dis=[]
    for j in np.argsort(-score):
        if not np.any(used&(Z[:,j]!=0)):
            dis.append(j);used|=Z[:,j]!=0
    # Greedy independent weighted circuit directions; numerical selection not used to assert rank.
    X=W.copy();res=u.copy();chosen=[]
    for _ in range(min(kmax,len(zlist))):
        norm2=np.sum(X*X,axis=0);scores=np.divide((X.T@res)**2,norm2,out=np.full(len(zlist),-np.inf),where=norm2>1e-10)
        j=np.argmax(scores)
        if not np.isfinite(scores[j]):break
        chosen.append(j);v=X[:,j]/np.sqrt(norm2[j]);res-=v*(v@res);X-=np.outer(v,v@X)
    return Z[:,dis],Z[:,chosen[:16]],Z[:,chosen]

def ridge_defect(Z,q,rho=1e-8):
    if Z.shape[1]==0:return np.zeros((len(q),len(q)))
    Z=Z[:,~np.any((q[:,None]<=0)&(Z!=0),axis=0)]
    if Z.shape[1]==0:return np.zeros((len(q),len(q)))
    W=Z/np.sqrt(np.where(q>0,q,1.))[:,None];S=W.T@W;rr=rho*max(1,np.max(np.diag(S)))
    return Z@solve(S+rr*np.eye(S.shape[0]),Z.T,assume_a='pos')

def full_defect(B,q):
    ix=np.flatnonzero(q>0);L=np.diag(q)
    if len(ix):
        Q,_=qr(np.sqrt(q[ix])[:,None]*B[ix],mode='economic');H=np.sqrt(q[ix])[:,None]*Q;L[np.ix_(ix,ix)]-=H@H.T
    return L

def evaluate(L,a,N,R,R2,M,delta=.03,design=.01):
    K=np.diag(a)-L;mu,u=stats(N,R,R2);i,j=counts(N);emp=N/N.sum();bm=np.max(np.divide(a,emp,out=np.zeros_like(a),where=emp>0));cap=np.sqrt(np.max(a*i)*np.max(a*j));vc=np.sum(K*K*i[:,None]*j[None,:]);T=mu@K@mu+np.diag(K)@(u-mu*mu);pen=np.sqrt(np.log(1/design)/(2*M))
    return min(1,min(a.sum(),exp_upper(T,int(N.sum()),bm,vc,cap,delta))+1-a.sum()+pen)

def run(case,B,p,mu,n,m,reps=30):
    s=len(p);rng=np.random.default_rng(76801+sum(map(ord,case))+m);rows=[];qtrue=true_gap(B,p,mu);defect=p@(mu*mu)-qtrue;ns=n//8;nt=n-ns;M=n+m
    for rep in range(reps):
        P=rng.multinomial(ns,p);R0=2*rng.binomial(P,(1+mu)/2)-P;N=rng.multinomial(nt,p);R=2*rng.binomial(N,(1+mu)/2)-N;V=rng.multinomial(m,p);R2=N;C=P+N+V;w=C/M;emp=N/nt;a=np.where(N>=2,np.minimum(w,2*emp),0.);q=np.minimum(a,lower(C));dis,o16,o64=select(B,P,R0)
        allmethods=[('refinement_split',np.zeros((s,s)),0),('full_split',full_defect(B,q),-1)]
        for name,Z in [('disjoint',dis),('overlap16',o16),('overlap64',o64)]:
            allmethods.append((name,ridge_defect(Z,q),Z.shape[1]))
            if name=='overlap64':
                # Pilot-frozen allocation on selected row supports, independent N+V validation.
                mass=np.sum(abs(Z),axis=1);alloc=mass/mass.sum() if mass.sum()>0 else mass
                Cval=N+V;lv=np.zeros(s);ix=(alloc>0)&(Cval>0);lv[ix]=beta.ppf(.01*alloc[ix],Cval[ix],nt+m-Cval[ix]+1);qt=np.minimum(a,lv);allmethods.append(('overlap64_targeted',ridge_defect(Z,qt),Z.shape[1]))
                lv2=np.zeros(s);lv2[ix]=beta.ppf(.005*alloc[ix],Cval[ix],nt+m-Cval[ix]+1);qh=np.minimum(a,np.maximum(lower(C,.005),lv2));allmethods.append(('overlap64_hybrid',ridge_defect(Z,qh),Z.shape[1]))
        for method,L,k in allmethods:
            U=evaluate(L,a,N,R,R2,M);true_capture=mu@L@mu;rows.append(dict(case=case,n=n,m=m,rep=rep,method=method,U=U,true_gap=qtrue,coverage=U+1e-9>=qtrue,useful=U<=.05,selected=k,captured_defect=true_capture,true_defect=defect))
    return rows

def check():
    rng=np.random.default_rng(674);maxerr=0.;min_eig=1.;maxratio=0.
    for _ in range(500):
        B=rng.normal(size=(12,4));Q,_=np.linalg.qr(B,mode='complete');Z=Q[:,4:]@rng.normal(size=(8,10));p=rng.dirichlet(np.ones(12));q=p*rng.uniform(.01,1,12);m=rng.uniform(-1,1,12);L=ridge_defect(Z,q);true=p@(m*m)-true_gap(B,p,m);d=m@L@m;maxerr=max(maxerr,d-true);mine=np.linalg.eigvalsh(np.diag(q)-L)[0];min_eig=min(min_eig,mine);assert d<=true+1e-8 and mine>=-1e-8
    pd.DataFrame([dict(checks=500,max_defect_violation=maxerr,min_K_eigenvalue=min_eig)]).to_csv('/mnt/data/overlap_exact.csv',index=False)

def main():
    check();rows=[]
    cs=[cases('circuit')[-1]]+[x for x in cases('tree') if 'cancellation' in x[0]]
    for name,B,p,mu,_ in cs:
        print(name,flush=True)
        for n,m in [(16384,0),(16384,65536)]:rows+=run(name,B,p,mu,n,m,30)
    df=pd.DataFrame(rows);df.to_csv('/mnt/data/overlap_consistency_raw.csv',index=False);df.groupby(['case','n','m','method']).agg(median_U=('U','median'),coverage=('coverage','mean'),useful=('useful','mean'),median_capture=('captured_defect','median'),true_defect=('true_defect','first'),median_selected=('selected','median')).reset_index().to_csv('/mnt/data/overlap_consistency_summary.csv',index=False)
if __name__=='__main__':main()
