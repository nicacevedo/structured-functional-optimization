"""Hard moment constraints, including exact localization; same total budget baselines."""
from coarse_pilot import np,dp,supports,N
K,M=7,4
S={k:np.array(supports(0,k)) for k in (K,K+M)}
def restricted_errors(x,A,ix):
    Ax=A[ix];xx=x[ix];r=A.T@x-np.einsum('skq,sk->sq',Ax,xx)
    G=np.einsum('skq,skr->sqr',Ax,Ax)
    inv=np.linalg.pinv(G,rcond=1e-12,hermitian=True)
    u=np.einsum('sqr,sr->sq',inv,r)
    feasible=np.linalg.norm(np.einsum('sqr,sr->sq',G,u)-r,axis=1)<=1e-9
    E=.5*(x@x-np.sum(xx**2,axis=1)+np.sum(r*u,axis=1))
    return np.where(feasible,E,np.inf)
def main():
    rng=np.random.default_rng(123); print('supports', {k:len(s) for k,s in S.items()})
    for q in [1,2]:
        for regime,noise in [('exact',0.),('near',.03),('diffuse',None)]:
            rows=[]
            for _ in range(50):
                raw=rng.normal(size=(N,q))
                if noise is not None:
                    raw*=noise
                    for j in range(q):raw[3+j,j]+=1
                A=np.linalg.qr(raw)[0];y=rng.normal(size=N);d=.05*rng.normal(size=q);x=y+A@(d-A.T@y)
                C=dp(np.sum(A*A,axis=1),M);v=x*x;v[C]+=1+v.sum();chosen=dp(v,K+M);assert set(C)<=set(chosen)
                E=restricted_errors(x,A,chosen[None,:])[0];plain=restricted_errors(x,A,dp(x*x,K+M)[None,:])[0];optK=min(restricted_errors(x,A,S[K]));optT=min(restricted_errors(x,A,S[K+M]));beta=np.linalg.eigvalsh(A[C].T@A[C])[0]
                base=dp(x*x,K);LB=.5*(x@x-np.sum(x[base]**2));assert E<=LB/beta+1e-8 and E>=optT-1e-8
                rows.append([E/optK,E/optT,plain/optT,beta])
            z=np.array(rows); f=np.isfinite(z[:,2]);print(q,regime,'coarse feasible',np.isfinite(z[:,1]).sum(),'plain feasible',sum(f),'median coarse vs k',round(np.median(z[:,0]),4),'median coarse vs total',round(np.median(z[:,1]),4),'median plain vs total feasible',round(np.median(z[f,2]),4) if any(f) else None,'median beta2',round(np.median(z[:,3]),4),'coarse beats plain',sum(z[:,1]<z[:,2]-1e-9),'worst same budget',round(z[:,1].max(),4))
if __name__=='__main__':main()
