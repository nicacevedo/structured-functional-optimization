"""Same-budget adaptive repair, hard-constraint pilot; independent exact enumeration."""
from hard_pilot import np,dp,restricted_errors,S,N,K,M

def main():
    rng=np.random.default_rng(123)
    for q in [1,2]:
        for regime,noise in [('exact',0.),('near',.03),('diffuse',None)]:
            rows=[]
            for _ in range(50):
                raw=rng.normal(size=(N,q))
                if noise is not None:
                    raw*=noise
                    for j in range(q):raw[3+j,j]+=1
                A=np.linalg.qr(raw)[0];y=rng.normal(size=N);d=.05*rng.normal(size=q);x=y+A@(d-A.T@y)
                budget=K+M;P=dp(x*x,budget);LB=.5*(x@x-np.sum(x[P]**2));plain=restricted_errors(x,A,P[None,:])[0];opt=min(restricted_errors(x,A,S[budget])); best=plain;calls=1
                for m in range(1,M+1):
                    if best<=1.01*LB+1e-10:break
                    C=dp(np.sum(A*A,axis=1),m);w=x*x;w[C]+=1+w.sum();T=dp(w,budget);assert set(C)<=set(T)
                    best=min(best,restricted_errors(x,A,T[None,:])[0]);calls+=1
                assert best>=opt-1e-8 and LB<=opt+1e-8
                rows.append([best/opt,plain/opt,best/LB,calls])
            z=np.array(rows);print(q,regime,'optimal',sum(z[:,0]<=1+1e-8),'certificate1%',sum(z[:,2]<=1.01+1e-10),'worst',round(z[:,0].max(),4),'median calls',np.median(z[:,3]),'improved',sum(z[:,0]<z[:,1]-1e-9),'feasible',sum(np.isfinite(z[:,0])))
if __name__=='__main__':main()
