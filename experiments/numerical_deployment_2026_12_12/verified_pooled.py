"""Exact-arithmetic reference for support-free pooled certificates.
Float proposals are never trusted: integer Gershgorin, exact span via rref,
rational Chernoff and rational statistics. Input residuals are integers on a fixed
scale; caller must provide a uniform rounding allowance if targeting other values.
Requires numpy/scipy/sympy. Fixed Hoeffding transfer; independent iid audit.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import math
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import qr
from sympy.polys.matrices import DomainMatrix
from sympy import Matrix

SLOG=1<<48

def atanh_log_bounds(n,d):
    # log(n/d), 1 <= n/d <= 2. Sum positive series with exact floor/ceil.
    a,b=n-d,n+d; lo=hi=0
    for j in range(16):
        k=2*j+1; num=2*pow(a,k)*SLOG; den=k*pow(b,k)
        lo+=num//den; hi+=(num+den-1)//den
    k=33; num=2*pow(a,k)*b*b*SLOG; den=k*pow(b,k)*(b*b-a*a)
    hi+=(num+den-1)//den
    return lo,hi

LOG2=atanh_log_bounds(2,1)
@lru_cache(maxsize=100000)
def log_bounds(n,d):
    assert n>0 and d>0
    k=n.bit_length()-d.bit_length()
    if k>=0: a,b=n,d<<k
    else: a,b=n<<(-k),d
    if a<b: a*=2;k-=1
    assert b<=a<=2*b
    lo,hi=atanh_log_bounds(a,b)
    return (lo+k*(LOG2[0] if k>=0 else LOG2[1]), hi+k*(LOG2[1] if k>=0 else LOG2[0]))

def log_up(x): return F(log_bounds(x.numerator,x.denominator)[1],SLOG)

def sqrt_up(x,scale=1<<48):
    assert x>=0
    z=(x.numerator*scale*scale+x.denominator-1)//x.denominator
    a=math.isqrt(z);return F(a+(a*a<z),scale)

def cher_ok(M,k,j,Q,eta):
    if j==0:return True
    N=M-1;x=k-1
    if j>=Q or j*N>Q*x:return False
    lo=x*log_bounds(x*Q,N*j)[0]
    if N>x:lo+=(N-x)*log_bounds((N-x)*Q,N*(Q-j))[0]
    target=log_bounds(M*eta.denominator,k*eta.numerator)[1]
    return lo>=target

@lru_cache(maxsize=100000)
def lower_int(M,k,Q=1<<24,eta=F(1,100)):
    if k<2:return 0
    N=M-1;x=k-1; y=x/N; target=math.log(M/(float(eta)*k))/N
    def kl(p):
        return y*math.log(y/p)+(1-y)*math.log((1-y)/(1-p)) if y<1 else -math.log(p)
    if y<1/Q or kl(1/Q)<target:return 0
    try:p=brentq(lambda p:kl(p)-target,1/Q,y if y<1 else 1.,xtol=1e-15)
    except (ArithmeticError, ValueError, RuntimeError):return 0
    j=min(Q-1,int(p*Q))
    # Exact verification; fallback to zero if proposal untrustworthy.
    for _ in range(3):
        if cher_ok(M,k,j,Q,eta):return j
        j=max(0,j-1)
    return 0

def exact_columns(B):
    if B.dtype.kind not in 'iu':raise ValueError('integer features required')
    if B.shape[0]==0:return np.empty(0,int)
    _,_,piv=DomainMatrix.from_Matrix(Matrix(B.tolist())).rref_den()
    return np.array(piv,int)

def safe_block(B,a,q,Q,force_bad=False):
    """Returns exact rational upper operator K = numerator/den, inflation, status.
    Any exception/failed check gives full refinement. q<=a integer weights.
    """
    a=np.array(a,dtype=object);q=np.array(q,dtype=object);s=len(a)
    fallback=(np.diag(a),Q,F(1),'refinement')
    ix=np.flatnonzero(q>0)
    if not len(ix):return fallback
    try:
        X=B[ix];piv=modular_columns(X);piv=(exact_columns(X) if X.size<=50000 else None) if piv is None else piv;
        if piv is None:return fallback
        X=X[:,piv]
        if len(piv)==0:return (np.diag(a-q),Q,F(1),'zero_span')
        if len(piv)==len(ix):return (np.diag(a),Q,F(1),'saturated')
        # QR and inverse are proposal generation only. R need not be accurate.
        _,R=qr(np.sqrt(np.array(q[ix],float)/Q)[:,None]*X,mode='economic')
        P=np.linalg.solve(R,np.eye(len(piv)))
        if force_bad:P[:,0]=0
        if not np.isfinite(P).all():return fallback
        scale=(1<<28)/max(1.,np.max(abs(P)))
        Z=np.rint(P*scale).astype(np.int64).astype(object)
        C=X.astype(object)@Z
        G=C.T@(q[ix,None]*C)
        rowabs=[sum(abs(v) for v in row) for row in G]
        low=min(2*G[i,i]-rowabs[i] for i in range(len(piv)))
        high=max(rowabs)
        if low<=0 or high>2*low:return fallback
        W=np.zeros((s,len(piv)),dtype=object); W[ix]=q[ix,None]*C
        K=W@W.T+low*np.diag(a-q)
        return K,int(low)*Q,F(int(high),int(low)),'verified'
    except Exception:
        # Verification is optional. Any failure in proposal/span checking
        # must enlarge the reference, never accept an unverified projector.
        return fallback

def lcm_array(x):return math.lcm(*(int(v) for v in x))

def block_stats(K,den,N,R,R2,RS,a,Q,infl):
    N=list(map(int,N));R=list(map(int,R));R2=list(map(int,R2));s=len(N)
    D=lcm_array(N); z=np.array([r*(D//n) for r,n in zip(R,N)],object)
    T=F(int(z@K@z),den*D*D*RS*RS)
    for i,n in enumerate(N):
        T+=F(int(K[i,i]),den)*(F(R[i]*R[i]-R2[i],n*(n-1)*RS*RS)-F(R[i]*R[i],n*n*RS*RS))
    b=[n//2 for n in N];c=[n-n//2 for n in N];db=lcm_array(b);dc=lcm_array(c)
    # Exact Frobenius squared; all integers.
    v=F(sum(int(K[i,j])**2*(db//b[i])*(dc//c[j]) for i in range(s) for j in range(s)),den*den*db*dc)
    beta=infl*max(F(int(w),Q*n) for w,n in zip(a,N))
    cap2=infl*infl*max(F(int(w),Q*i) for w,i in zip(a,b))*max(F(int(w),Q*j) for w,j in zip(a,c))
    return T,v,beta,cap2

def certified(B,N,V,R,R2,RS=1<<16,block=64,Q=1<<24,tau=2,singleton=True,rounding=F(1,1<<17)+F(1,1<<52),force_bad=False,total=F(1,20),leaf_tuples=False):
    """Returns rational U, diagnostics. B evaluated only on observed rows.
    N,V iid design counts; R,R2 sums of rounded residual integer and squares.
    Fixed blocks by index (must depend on geometry only); complete upper relaxation.
    Allocate total/5 each to occupancy and design, 3*total/5 conditional.
    Declared exact residual scale <=2^16, total counts <=10^7; fail closed outside.
    """
    N=np.asarray(N);V=np.asarray(V);R=np.asarray(R);R2=np.asarray(R2)
    if not (isinstance(total,F) and 0<total<1 and isinstance(RS,int) and 0<RS<=1<<16 and isinstance(Q,int) and 0<Q<=1<<30 and isinstance(block,int) and 1<=block<=256 and isinstance(tau,int) and tau>=1 and isinstance(rounding,F) and rounding>=0):raise ValueError('invalid contract')
    B=np.asarray(B)
    if B.ndim!=2 or B.dtype.kind not in 'iu':raise ValueError('integer rows required')
    if leaf_tuples and len(np.unique(B,axis=0))!=len(B):raise ValueError('duplicate tuples: aggregate cell statistics first')
    if any(x.dtype.kind not in 'iu' or x.ndim!=1 for x in (N,V,R,R2)) or any(len(x)!=len(N) for x in (V,R,R2)) or len(B)!=len(N):raise ValueError('integer aligned stats required')
    n=sum(map(int,N));M=n+sum(map(int,V))
    if any(int(k)<0 or int(v)<0 or abs(int(r))>int(k)*RS or not 0<=int(r2)<=int(k)*RS*RS or int(r)**2>int(k)*int(r2) for k,v,r,r2 in zip(N,V,R,R2)):raise ValueError('invalid stats')
    if n<2 or M>10**7:return F(1),{'fallback':1}
    N=N.astype(np.int64);V=V.astype(np.int64);C=N+V
    eta=total/5;delta=3*total/5
    a=np.array([min(int(c)*Q//M,tau*int(k)*Q//n) if k>=2 else 0 for c,k in zip(C,N)],np.int64)
    q=np.array([min(int(w),lower_int(M,int(c),Q,eta)) for w,c in zip(a,C)],np.int64)
    keep=np.flatnonzero(a>0);T=v=be=cap2=F(0);states={};inflmax=F(1)
    # deterministic blocks sorted by existing row order, no labels used.
    for start in range(0,len(keep),block):
        ix=keep[start:start+block];X=leaf_kernel(B[ix]) if leaf_tuples else B[ix];K,den,infl,state=safe_block(X,a[ix],q[ix],Q,force_bad)
        x,y,z,u=block_stats(K,den,N[ix],R[ix],R2[ix],RS,a[ix],Q,infl)
        T+=x;v+=y;be=max(be,z);cap2=max(cap2,u);states[state]=states.get(state,0)+1;inflmax=max(inflmax,infl)
    sing=np.flatnonzero(N==1) if singleton else []
    sa=[F(int(C[i]),M) for i in sing];E=sum((w*F(int(R2[i]),RS*RS) for w,i in zip(sa,sing)),F(0))
    lost=1-F(int(a.sum()),Q)-sum(sa,F(0));assert lost>=0
    ell=log_up(F(3 if len(sing) else 2)/delta)
    z=max(F(0),T+sqrt_up(2*v*ell)+sqrt_up(cap2)*ell);h=8*be*ell
    Uj=z+h/2+sqrt_up(h*z+h*h/4)
    Us=E+sqrt_up(sum((w*w for w in sa),F(0))*ell/2) if len(sing) else F(0)
    U=min(F(1),Uj+Us+lost+sqrt_up(log_up(1/eta)/(2*M)))
    U=min(F(1),(sqrt_up(U)+rounding)**2)
    return U,dict(T=float(T),qmass=float(F(int(q.sum()),Q)),lost=float(lost),inflation=float(inflmax),states=states,single=len(sing))

def modular_columns(B,prime=65521):
    """Known prime; exact integer reconstruction check or None."""
    if B.dtype.kind not in 'iu' or B.size==0:return None
    if prime!=65521 or np.any(B< -10000) or np.any(B>10000):return None
    B=B.astype(np.int64,copy=False)
    A=np.array(B%prime,dtype=np.int64);s,d=A.shape;piv=[];r=0
    for j in range(d):
        ix=np.flatnonzero(A[r:,j])
        if len(ix)==0:continue
        t=r+ix[0];A[[r,t]]=A[[t,r]];A[r,j:]=(A[r,j:]*pow(int(A[r,j]),-1,prime))%prime
        fac=A[:,j].copy();fac[r]=0
        A[:,j:]=(A[:,j:]-fac[:,None]*A[r,j:])%prime
        piv.append(j);r+=1
        if r==s:break
    piv=np.array(piv,int);non=np.setdiff1d(np.arange(d),piv)
    if not len(non) or r==s:return piv
    coef=A[:r,non].copy();coef[coef>prime//2]-=prime
    bound=int(np.max(np.abs(B)))*int(np.max(np.abs(coef),initial=0))*r
    if bound>=2**62:return None
    if np.array_equal(B[:,piv]@coef,B[:,non]):return piv
    return None


def leaf_kernel(J):
    """Exact block row Gram: range(B B^T)=range(B), no global leaf columns."""
    J=np.asarray(J)
    if J.ndim!=2 or J.dtype.kind not in 'iu':raise ValueError('integer leaf tuples required')
    G=np.zeros((len(J),len(J)),dtype=np.int64)
    for j in range(J.shape[1]):G+=J[:,j,None]==J[None,:,j]
    return G

def bounded_kl(x,n,alpha,upper=True,Q=1<<24):
    """Exact-checked one-sided bounded [0,1] mean inversion.
    Float root proposal only. Return trivial endpoint if cannot verify.
    """
    x=F(x);alpha=F(alpha)
    if n<=0 or not 0<alpha<1 or not 0<=x<=1:raise ValueError('invalid scalar mean')
    endpoint=F(1 if upper else 0)
    if x==endpoint:return endpoint
    xf=float(x);eps=1e-15;target=math.log(1/float(alpha))/n
    def kl(y):
        return (xf*math.log(xf/y) if xf else 0.)+((1-xf)*math.log((1-xf)/(1-y)) if xf<1 else 0.)-target
    try:
        p=brentq(kl,xf,1-eps) if upper else brentq(kl,eps,xf)
    except (ValueError,ArithmeticError,RuntimeError):return endpoint
    j=math.ceil(p*Q) if upper else math.floor(p*Q)
    for _ in range(4):
        if not 0<j<Q:return endpoint
        y=F(j,Q)
        if (upper and y>=x) or (not upper and y<=x):
            low=F(0)
            for a,b in ((x,y),(1-x,1-y)):
                if a:
                    z=a/b;low+=a*F(log_bounds(z.numerator,z.denominator)[0],SLOG)
            if n*low>=log_up(1/alpha):return y
        j+=1 if upper else -1
    return endpoint
