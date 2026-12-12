"""Exact finite conditional binary outcome enumeration; not a proof of validity."""
import numpy as np,pandas as pd
from scipy.stats import binom
from scipy.special import logsumexp
from itertools import product
from exponential_consistency_benchmark import exp_upper

def run(seed=2026121220,trials=500):
    rng=np.random.default_rng(seed);out=[]
    for k in range(trials):
        s=int(rng.integers(2,6));N=rng.integers(2,6,s);n=N.sum();w=N/n
        mu=rng.uniform(-.95,.95,s) if k%3 else np.zeros(s)
        d=int(rng.integers(1,s+1));Q=np.linalg.qr(rng.normal(size=(s,d)))[0];H=np.sqrt(w)[:,None]*Q;K=H@H.T
        # contraction scaled independently in cell coordinates
        a=rng.uniform(.2,1,s);K=np.sqrt(a[:,None]*a[None,:])*K
        R=K/np.sqrt(w[:,None]*w[None,:]);b=np.linalg.norm(R,2);J=mu@K@mu
        i=1/(N//2);j=1/(N-N//2);C=np.sqrt(i[:,None]*j[None,:])*K
        v=np.sum(C*C);c=np.linalg.norm(C,2)
        states=np.array(list(product(*[range(x+1) for x in N])));pr=np.prod(binom.pmf(states,N,(1+mu)/2),axis=1);pr/=pr.sum();m=2*states/N-1;u=((2*states-N)**2-N)/(N*(N-1));T=np.einsum('bi,ij,bj->b',m,K,m)+(u-m*m)@np.diag(K)
        L=2*(m-mu)@K@mu;deg=T-J-L
        max_mgf=-np.inf;max_linear=-np.inf;max_det=-np.inf
        for t in np.r_[np.array([.05,.2,.5,.8,.95]),-np.array([.05,.2,.5,.8,.95])]/c:
            lm=logsumexp(t*deg,b=pr);M=t*t*v/(2*(1-abs(t)*c));max_mgf=max(max_mgf,lm-M)
            ev=np.linalg.svd(C,compute_uv=False)**2;det=-.5*np.log1p(-t*t*ev).sum();max_det=max(max_det,lm-det)
            ll=logsumexp(t*L,b=pr);max_linear=max(max_linear,ll-2*t*t*b*J/n)
        # Compute exact upper bound with the sharp spectral proxy.
        l=np.log(2/.05);z=np.maximum(0,T+np.sqrt(2*v*l)+c*l);A=8*b*l/n;U=z+A/2+np.sqrt(A*z+A*A/4)
        mean=pr@T;var=pr@((T-J)**2);bound=4*b*J/n+4*np.sum(R*R)/n**2
        out.append(dict(trial=k,cells=s,n=n,states=len(states),expectation_error=abs(mean-J),variance_ratio=var/bound,mgf_excess=max_mgf,det_mgf_excess=max_det,linear_mgf_excess=max_linear,exact_failure=pr[U+1e-12<J].sum()))
    df=pd.DataFrame(out);assert df.expectation_error.max()<1e-12;assert df.variance_ratio.max()<=1+1e-10;assert df.mgf_excess.max()<1e-10;assert df.det_mgf_excess.max()<1e-10;assert df.linear_mgf_excess.max()<1e-10;assert df.exact_failure.max()<=.05+1e-10
    df.to_csv('/mnt/data/conditional_exponential_verification.csv',index=False);print(df.max(numeric_only=True));print('total exact outcome states',df.states.sum())
if __name__=='__main__':run()
