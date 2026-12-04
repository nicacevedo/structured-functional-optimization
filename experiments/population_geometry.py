"""Exploratory finite-cell population experiment. Run with Python + NumPy.
Known centered model: X uniform 8 cells; Y=m(X)+Gaussian noise; psi=Y.
Target E[Y f(X)] = E[Y^2]. All models use same 8-cell dictionary.
Population error evaluated analytically, not with simulated test data.
"""
import numpy as np

def cells(x,z,k):
    n=np.bincount(x,minlength=k)
    if np.any(n==0): raise ValueError('empty cell')
    return np.bincount(x,weights=z,minlength=k)/n,n/len(x)

def trial(rng,n,sigma,m):
    k=len(m); x=rng.integers(k,size=n); y=m[x]+sigma*rng.normal(size=n)
    # Each approach estimates target d=E[Y²] from its fitting/calibration sample.
    # In ambient empirical space y satisfies the residual constraint identically.
    base,w=cells(x,y,k); d=(y*y).mean(); denom=np.sum(w*base**2)
    direct=base*d/denom
    # Split-sample postprocessing: learn base & dictionary first; calibrate scalar
    # response on disjoint observations (no oracle feature information).
    half=n//2; train,_=cells(x[:half],y[:half],k); xc=x[half:]; yc=y[half:]
    response=np.mean(yc*train[xc]); calib=train*np.mean(yc**2)/response
    return {'ambient_then_fit':base,'direct_constrained':direct,'split_calibration':calib}

def main():
    rng=np.random.default_rng(20261204); m=np.arange(8,dtype=float);m-=m.mean();m/=np.sqrt(np.mean(m*m)); S=np.mean(m*m)
    print('numpy',np.__version__,'seed 20261204; 8 cells; 300 replicates/configuration')
    for noise in [.25,1.,4.]:
        d=S+noise; star=d/S*m
        for n in [256,1024,4096,16384]:
            rows={a:[] for a in ['ambient_then_fit','direct_constrained','split_calibration']}
            for _ in range(300):
                preds=trial(rng,n,np.sqrt(noise),m)
                for a,p in preds.items():
                    rows[a].append([abs(np.mean(m*p)-d)/d,np.mean((p-star)**2),np.mean((p-m)**2)])
            print('noise',noise,'n',n,'medians (relative moment error, squared distance to constrained optimum, excess Bayes MSE)',{a:np.round(np.median(v,axis=0),6).tolist() for a,v in rows.items()})
    # Multivariate algebra sanity check: a noisy moment vector psi=R(X)+noise,
    # with common base m; J=G+N. Evaluate projected ambient vs true X-space fit.
    for _ in range(200):
        R=rng.normal(size=(20,3));G=R.T@R/20;E=rng.normal(size=(3,3));N=E.T@E;J=G+N;c=rng.normal(size=3)
        for rho in [.01,1.,100.]:
            lp=np.linalg.solve(G+np.eye(3)/rho,c);la=np.linalg.solve(J+np.eye(3)/rho,c)
            assert np.allclose((G+np.eye(3)/rho)@(lp-la),N@la)
            # In feature space population objective gap equals quadratic form.
            p=R@lp; a=R@la
            F=lambda v:.5*np.mean(v*v)+rho/2*np.linalg.norm(R.T@v/20-c)**2
            assert np.allclose(F(a)-F(p),.5*np.mean((a-p)**2)+rho/2*np.linalg.norm(R.T@(a-p)/20)**2)
    print('600 multivariate identity checks passed')
if __name__=='__main__': main()
