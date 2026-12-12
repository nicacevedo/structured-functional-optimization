"""Fixed training frame, integer checked covariance, unconditional moments."""
from verified_pooled import F, bounded_kl, sqrt_up, log_up
import numpy as np
from itertools import combinations, product
from math import prod, isqrt

def pd_integer(A):
    H=np.array(A,dtype=object).copy(); prev=1; d=len(H)
    for k in range(d):
        p=int(H[k,k])
        if p<=0:return False
        for i in range(k+1,d):
            for j in range(k+1,d):
                q,r=divmod(int(H[i,j])*p-int(H[i,k])*int(H[k,j]),prev)
                if r:return False
                H[i,j]=q
        prev=p
    return True

def spectral(H,den,upper,Q=1<<24):
    H=np.asarray(H,dtype=object);d=len(H);E=np.eye(d,dtype=object)
    g=max(sum(abs(int(v)) for v in row) for row in H) if upper else max(0,min(2*int(H[i,i])-sum(abs(int(v)) for v in H[i]) for i in range(d)))
    base=min(F(1),F(g,den)) if upper else F(g,den)
    try:
        ev=np.linalg.eigvalsh(np.asarray(H,float)/float(den));x=ev[-1] if upper else ev[0];j=int(np.ceil(x*Q)+2) if upper else int(np.floor(x*Q)-2)
        if 0<j<Q and pd_integer(j*den*E-Q*H if upper else Q*H-j*den*E):return min(base,F(j,Q)) if upper else max(base,F(j,Q))
    except (ArithmeticError,ValueError,np.linalg.LinAlgError):pass
    return base

def global_cap(S,groups):
    S=np.asarray(S,dtype=object);states=[np.array([S[0]],object)]
    assert sorted(j for g in groups for j in g)==list(range(1,len(S)))
    for g in groups:
        a=-np.sum(S[g],axis=0);z=[a.copy()]
        for j in g:a=a+2*S[j];z.append(a.copy())
        states.append(np.array(z,object))
    if prod(map(len,states))<=4096:return int(max(sum(int(x)**2 for x in sum(v)) for v in product(*states)))
    return int(sum(max(sum(int(x)**2 for x in z) for z in a) for a in states)+2*sum(max(int(x) for x in (a@b.T).flat) for a,b in combinations(states,2)))

def transform(B,groups):
    s,U=np.linalg.eigh(B.T@B/len(B));P=U/np.sqrt(np.maximum(s,.001));S=np.rint(P*(65536/max(1,np.max(abs(P))))).astype(np.int64)
    if not pd_integer(S.astype(object).T@S.astype(object)):S=np.eye(B.shape[1],dtype=np.int64)
    return S,global_cap(S,groups)

def frames(mod,X):
    from deployment_benchmark import leaf
    J=leaf(mod,X);keys=[];cols=[]
    if not np.isfinite(X).all():raise ValueError('finite features only')
    for j,t in enumerate(mod.booster_.dump_model()['tree_info']):
        r=t['tree_structure']
        if 'split_index' not in r:continue
        if r['decision_type']!='<=' or r.get('missing_type')=='Zero' or 'leaf_index' not in r['left_child'] or 'leaf_index' not in r['right_child']:raise ValueError('unsupported stump')
        key=(int(r['split_feature']),float(r['threshold']))
        if not np.array_equal(2*J[:,j]-1,np.where(X[:,key[0]]<=key[1],-1,1)):raise ValueError('routing mismatch')
        if key not in keys:keys.append(key);cols.append(j)
    B=np.c_[np.ones(len(X),np.int64),2*J[:,cols]-1]
    groups=[[j+1 for j in sorted([i for i,k in enumerate(keys) if k[0]==f],key=lambda i:keys[i][1])] for f in sorted(set(k[0] for k in keys))]
    return B,groups

def direct(B,N,V,R,R2,L,RS=65536,total=F(1,20),rounding=F(1,1<<17)+F(1,1<<52)):
    B=np.asarray(B);arr=[np.asarray(a) for a in (N,V,R,R2)]
    if B.ndim!=2 or B.dtype.kind not in 'iu' or not B.shape[1] or any(a.ndim!=1 or a.dtype.kind not in 'iu' or len(a)!=len(B) for a in arr):raise ValueError('integer aligned inputs required')
    if not (isinstance(L,int) and L>0 and isinstance(RS,int) and 0<RS<=65536 and isinstance(total,F) and 0<total<1 and isinstance(rounding,F) and rounding>=0):raise ValueError('invalid parameters')
    B=B.astype(object);N,V,R,R2=[a.astype(object) for a in arr];n=int(sum(N));M=n+int(sum(V));d=B.shape[1]
    if any(k<0 or v<0 or abs(r)>k*RS or not 0<=r2<=k*RS*RS or r*r>k*r2 for k,v,r,r2 in zip(N,V,R,R2)):raise ValueError('invalid stats')
    if n<2 or M>10**7 or any(sum(int(x)**2 for x in row)>L for row in B):return F(1),F(1),None
    H=B.T@((N+V)[:,None]*B);eta=total/4;ell=bounded_kl(spectral(H,M*L,False),M,eta,False)
    if ell<=0:return F(1),F(1),None
    A=B.T@(R2[:,None]*B);den=n*RS*RS*L;u=bounded_kl(spectral(A,den,True),n,eta,True);tr=bounded_kl(F(sum(int(A[i,i]) for i in range(d)),den),n,eta,True)
    z=B.T@R;zz=sum(int(x)**2 for x in z);norm=F(zz,n*n*RS*RS*L);T=F(zz-sum(int(A[i,i]) for i in range(d)),n*(n-1)*RS*RS*L)
    k=(1-eta)/eta;a=4*k*u/n;b=2*k*min(d*u*u,u*tr)/(n*(n-1));t=max(T,F(0));q=t+a/2+sqrt_up(a*t+a*a/4+b)
    U=min(F(1),(sqrt_up(q/ell)+rounding)**2);l=log_up(1/eta)/n;root=sqrt_up(norm)+sqrt_up(2*u*l)+2*l/3;sl=F(isqrt(ell.numerator*(1<<96)//ell.denominator),1<<48)
    Um=min(F(1),(root/sl+rounding)**2) if sl>0 else F(1)
    return U,Um,dict(k=float(1/ell),beta=float(u),trace=float(tr),ell=float(ell))

def alternatives(B,N,V,R,R2,L,RS=65536,total=F(1,20),rounding=F(1,1<<17)+F(1,1<<52)):
    """Two classical fixed-direction alternatives, nominal total each.
    EB uses iid observations. Empirical projection uses scalar MGF only.
    Same input contract as direct(); benchmark supplies validated aggregates.
    """
    from sympy import Matrix
    B=np.asarray(B);arr=[np.asarray(a) for a in (N,V,R,R2)]
    if B.ndim!=2 or B.dtype.kind not in 'iu' or not B.shape[1] or any(a.ndim!=1 or a.dtype.kind not in 'iu' or len(a)!=len(B) for a in arr):raise ValueError('integer aligned inputs required')
    if not (isinstance(L,int) and L>0 and isinstance(RS,int) and 0<RS<=65536 and isinstance(total,F) and 0<total<1 and isinstance(rounding,F) and rounding>=0):raise ValueError('invalid parameters')
    B=B.astype(object);N,V,R,R2=[a.astype(object) for a in arr];n=int(sum(N));M=n+int(sum(V))
    if any(k<0 or v<0 or abs(r)>k*RS or not 0<=r2<=k*RS*RS or r*r>k*r2 for k,v,r,r2 in zip(N,V,R,R2)):raise ValueError('invalid stats')
    if n<2 or M>10**7 or any(sum(int(x)**2 for x in row)>L for row in B):return F(1),F(1)
    H=B.T@((N+V)[:,None]*B);s=spectral(H,M*L,False);A=B.T@(R2[:,None]*B);z=B.T@R;zz=sum(int(x)**2 for x in z);norm=F(zz,n*n*RS*RS*L)
    # EB: fixed population mean direction, empirical variance dominated by spectral norm.
    el=bounded_kl(s,M,total/2,False);eb=F(1)
    if el>0:
        sv=F(n,n-1)*spectral(n*A-np.outer(z,z),n*n*RS*RS*L,True);t=log_up(4/total);sl=F(isqrt(el.numerator*(1<<96)//el.denominator),1<<48)
        if sl>0:eb=min(F(1),((sqrt_up(norm)+sqrt_up(2*sv*t/n)+14*t/(3*(n-1)))/sl+rounding)**2)
    # Localized empirical projection: fixed population optimizer direction.
    eta=total/4;el=bounded_kl(s,M,eta,False);plug=F(1)
    if el>0:
        Hn=B.T@(N[:,None]*B)
        if pd_integer(Hn):
            try:
                zzm=Matrix([int(v) for v in z]);val=(zzm.T*Matrix(Hn.tolist()).inv()*zzm)[0];T=F(int(val.p),int(val.q)*n*RS*RS)
                beta=bounded_kl(spectral(A,n*RS*RS*L,True),n,eta,True);k=1/el;t=log_up(1/eta)/n;norm2=1+sqrt_up(2*(k-1)*t)+(k-1)*t/3
                plug=min(F(1),(sqrt_up(T*norm2)+sqrt_up(2*beta/el*t)+(sqrt_up(k)+1)*t/3+rounding)**2)
            except (ValueError,ArithmeticError):pass
    return eb,plug
