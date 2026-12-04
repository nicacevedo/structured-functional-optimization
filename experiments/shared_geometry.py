"""Shared piecewise-constant representation pilot; fixed 16-cell uniform X.
All 5-leaf interval partitions enumerated. Training only for partition selection.
True population quantities used solely for evaluation and oracle benchmarks.
No runtime claim, no claim of performance against adaptive multivariate trees.
"""
import itertools
import numpy as np

N,L=16,5
CUTS=list(itertools.combinations(range(1,N),L-1))
LABELS=np.array([np.searchsorted(c,np.arange(N),side='right') for c in CUTS])
B=np.eye(L)[LABELS]  # (partitions, cells, leaves)
counts=B.sum(1)
W=B/np.sqrt(counts[:,None,:])  # orthonormal in Euclidean coordinates

def capture(R):
    V=np.einsum('snl,nq->slq',W,R)/np.sqrt(N)
    return np.einsum('slq,slr->sqr',V,V)

def invsqrt(G):
    e,U=np.linalg.eigh(G)
    return (U/np.sqrt(np.maximum(e,1e-10)))@U.T

def collect(rng,n,m,R):
    x=rng.integers(N,size=n); y=m[x]+rng.normal(size=n); z=R[x]+rng.normal(size=(n,R.shape[1])); c=np.bincount(x,minlength=N)
    assert c.min()>0
    return np.bincount(x,weights=y,minlength=N)/c,np.column_stack([np.bincount(x,weights=z[:,j],minlength=N)/c for j in range(z.shape[1])]), x,z

def main():
    rng=np.random.default_rng(441); m=np.repeat([-1.2,.8,-.5,1.1], [3,4,4,5]); m-=m.mean();m/=np.sqrt(np.mean(m*m))
    r1=np.r_[-np.ones(8),np.ones(8)]; r2=np.r_[np.ones(4),-np.ones(8),np.ones(4)]; assert r1@r2==0
    print('partitions',len(CUTS),'cells',N,'leaves',L,'seed 441; 100 replicates per setting')
    signal_loss=1-capture(m[:,None])[:,0,0]
    for weak in [1.,.1]:
        R=np.column_stack([r1,weak*r2]); G=R.T@R/N; Q=invsqrt(G); pop=capture(R@Q); beta=np.linalg.eigvalsh(pop)[:,0]
        # E-opt oracle for task family (not selecting for predictive risk); prefer lower signal loss among tied beta.
        oracle=int(np.argmin(np.where(beta>=beta.max()-1e-12,signal_loss,np.inf)))
        print('weak',weak,'oracle beta',beta[oracle],'signal loss',signal_loss[oracle])
        for n in [512,4096]:
            data={x:[] for x in ['signal','raw_joint','whitened_joint','estimated_Eopt','oracle_Eopt']}
            for _ in range(100):
                mh,Rh,x,z=collect(rng,n,m,R); Gh=Rh.T@Rh/N; Qh=invsqrt(Gh); cap=capture(Rh); capwhite=capture(Rh@Qh); sig=capture(mh[:,None])[:,0,0]/np.mean(mh**2)
                idxs={'signal':int(np.argmax(sig)),'raw_joint':int(np.argmax(sig+np.trace(cap,axis1=1,axis2=2)/np.trace(Gh))), 'whitened_joint':int(np.argmax(sig+np.trace(capwhite,axis1=1,axis2=2)/2)), 'estimated_Eopt':int(np.argmax(np.linalg.eigvalsh(capwhite)[:,0])), 'oracle_Eopt':oracle}
                # Independently estimate response matrix on equally sized calibration sample;
                # known cell probabilities: orthonormal leaf basis, uniform X.
                xc=rng.integers(N,size=n); zc=R[xc]+rng.normal(size=(n,2))
                for a,i in idxs.items():
                    # audit raw smallest singular value, and compare empirical vs true raw response
                    phi=B[i,xc,:]/np.sqrt(counts[i]/N)
                    Bh=zc.T@phi/n; Btrue=R.T@B[i]/np.sqrt(counts[i]*N)
                    s=np.linalg.svd(Btrue,compute_uv=False)[-1]; sh=np.linalg.svd(Bh,compute_uv=False)[-1]
                    data[a].append([beta[i],signal_loss[i],sh,s,abs(sh-s),float(beta[i]>=.8-1e-12)])
            print('n',n)
            for a,v in data.items():
                z=np.asarray(v); print(a,'median(beta,signal_tail,est_sigma,true_sigma,abs_sigma_error)',np.round(np.median(z[:,:5],axis=0),5).tolist(),'beta>=.8',int(z[:,5].sum()))
if __name__=='__main__': main()
