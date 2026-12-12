"""High-noise and engineered residual cancellation on trained tree dictionaries.
Not natural trained residuals except the conditional mean in noise_same; designed
falsification experiments. Run one group at a time: tree_uniform,tree_corr,diabetes.
"""
from geometry_validation_benchmark import *
from refinement_baseline_benchmark import bounds

def models(name):
    if name=='diabetes':return public_population('diabetes',109,3,16)
    return tree_population(109,3,name=='tree_corr',k=12)

def build(B,p,mu):
    rng=np.random.default_rng(97431);X=np.sqrt(p)[:,None]*B;U,s,_=np.linalg.svd(X,full_matrices=False);U=U[:,s>1e-10*s[0]];best=None;energy=-1
    for _ in range(256):
        z=rng.choice([-1.,1.],len(p));e=z-U@(U.T@(np.sqrt(p)*z))/np.sqrt(p)
        if abs(e).max()<1e-8:continue
        e=e/abs(e).max();v=p@(e*e)
        if v>energy:energy=v;best=e
    if best is None:raise ValueError('no complement')
    return [('noise_same',mu),('cancellation_null',.8*best),('cancellation_small',.8*best+.1),('large_gap',np.full(len(p),.8))]

def main(name):
    B,p,mu,_=models(name);out=[]
    for i,(sc,mu) in enumerate(build(B,p,mu)):
        for n,m in [(4096,65536),(16384,262144)]:
            seed=202612150+100000*i+n+m+sum(map(ord,name));reps=50
            rows=run(name+'_'+sc,B,p,mu,None,n,m,reps,seed);cols='geometry d s n m seed rep true_gap method U loss beta sandwich_fail fallback'.split();x=pd.DataFrame(rows,columns=cols);x['refinement_gap']=p@(mu*mu);out.append(x)
            rng=np.random.default_rng(seed);q=true_gap(B,p,mu);rr=[]
            for j in range(reps):
                P=rng.multinomial(4096,p);V=rng.multinomial(m,p);N,R,R2=sample(rng,n,p,mu,None)
                for method,u in zip(('refine_cantelli','refine_bernstein','residual_energy'),(*bounds(N,R,R2),upper_mean(R2.sum()/n,n,.05))):rr.append((name+'_'+sc,B.shape[1],len(p),n,m,seed,j,q,method,u,np.nan,np.nan,0.,False,p@(mu*mu)))
            out.append(pd.DataFrame(rr,columns=cols+['refinement_gap']))
        print('done',name,sc,flush=True)
    pd.concat(out,ignore_index=True).to_csv(os.path.join(os.path.dirname(__file__),f'trained_residual_{name}.csv'),index=False)
if __name__=='__main__':
    import sys;main(sys.argv[1])
