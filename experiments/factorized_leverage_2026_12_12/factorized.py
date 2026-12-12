"""Integer factorized upper reference operator. No dense K required."""
from verified_pooled import *

def safe_factor(B,a,q,Q,force_bad=False):
    a=np.asarray(a,dtype=object);q=np.asarray(q,dtype=object);s=len(a)
    fallback=(a,np.zeros((s,0),object),Q,F(1),'refinement')
    ix=np.flatnonzero(q>0)
    if not len(ix):return fallback
    try:
        X=B[ix];piv=modular_columns(X);piv=(exact_columns(X) if X.size<=50000 else None) if piv is None else piv
        if piv is None:return fallback
        X=X[:,piv]
        if len(piv)==0:return a-q,np.zeros((s,0),object),Q,F(1),'zero_span'
        if len(piv)==len(ix):return a,np.zeros((s,0),object),Q,F(1),'saturated'
        _,R=qr(np.sqrt(np.array(q[ix],float)/Q)[:,None]*X,mode='economic');P=np.linalg.solve(R,np.eye(len(piv)))
        if force_bad:P[:,0]=0
        if not np.isfinite(P).all():return fallback
        Z=np.rint(P*((1<<28)/max(1.,np.max(abs(P))))).astype(np.int64).astype(object)
        C=X.astype(object)@Z;G=C.T@(q[ix,None]*C);ra=[sum(abs(v) for v in row) for row in G]
        low=min(2*G[i,i]-ra[i] for i in range(len(piv)));high=max(ra)
        if low<=0 or high>2*low:return fallback
        W=np.zeros((s,len(piv)),object);W[ix]=q[ix,None]*C
        return low*(a-q),W,int(low)*Q,F(int(high),int(low)),'verified'
    except Exception:return fallback

def factor_stats(d,W,den,N,R,R2,RS,a,Q,infl):
    N=list(map(int,N));R=list(map(int,R));R2=list(map(int,R2));s=len(N)
    D=lcm_array(N);z=np.array([r*(D//n) for r,n in zip(R,N)],object)
    wz=W.T@z;hd=np.sum(W*W,axis=1);kd=d+hd
    T=F(int(np.sum(d*z*z)+wz@wz),den*D*D*RS*RS)
    for i,n in enumerate(N):T+=F(int(kd[i]),den)*(F(R[i]*R[i]-R2[i],n*(n-1)*RS*RS)-F(R[i]*R[i],n*n*RS*RS))
    b=[n//2 for n in N];c=[n-n//2 for n in N];db=lcm_array(b);dc=lcm_array(c)
    l=np.array([db//x for x in b],object);r=np.array([dc//x for x in c],object)
    X=W.T@(l[:,None]*W);Y=W.T@(r[:,None]*W)
    v=F(int(np.sum((d*d+2*d*hd)*l*r)+np.sum(X*Y)),den*den*db*dc)
    beta=infl*max(F(int(w),Q*n) for w,n in zip(a,N));cap2=infl*infl*max(F(int(w),Q*i) for w,i in zip(a,b))*max(F(int(w),Q*j) for w,j in zip(a,c))
    return T,v,beta,cap2
