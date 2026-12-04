"""Known uniform paired cells; exact second moment estimator from collisions."""
import numpy as np

def main():
    rng=np.random.default_rng(42017);reps=300
    print('numpy',np.__version__,'seed=42017 reps=',reps)
    for M in [4096,262144,4194304]:
      for n in [256,1024,4096]:
        rows=[]
        for _ in range(reps):
          j=rng.integers(M,size=n); _,ix,c=np.unique(j,return_inverse=True,return_counts=True)
          null=rng.choice([-1.,1.],size=n); alt=rng.choice([-1.,1.],size=len(c))[ix]
          def est(z):
            s=np.bincount(ix,weights=z);return M*(s@s-n)/(n*(n-1))
          rows.append([len(c)==n,est(null),est(alt)])
        v=np.array(rows);sd=np.sqrt(2*M/(n*(n-1)))
        print('M',M,'n',n,'no collisions',round(v[:,0].mean(),3),'theory',round(np.exp(np.log1p(-np.arange(n)/M).sum()),3),'rmse0/1',np.round(np.sqrt(np.mean((v[:,1:]-[0,1])**2,axis=0)),3),'theory sd',round(sd,3),'test errors',np.round([np.mean(v[:,1]>.5),np.mean(v[:,2]<=.5)],3))
if __name__=='__main__':main()
