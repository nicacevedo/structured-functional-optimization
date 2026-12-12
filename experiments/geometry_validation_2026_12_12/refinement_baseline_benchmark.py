"""Direct refinement upper bounds on the identical audit draws in the main sweep.
No unlabeled data used by either bound. The extra data are generated only to
reproduce the main benchmark's random streams. Two separate 95% procedures.
"""
from geometry_validation_benchmark import *

def invert(t,a,b):
    t=np.maximum(t,0);return t+a/2+np.sqrt(a*t+a*a/4+b)
def bounds(N,R,R2):
    n=N.sum();keep=N>=2;den=np.maximum(N-1,1)
    T=np.where(keep,(R*R-R2)/den,0).sum()/n
    single=np.sum(N==1)/n;W=np.where(keep,N/den,0).sum();k=.96/.04
    ux=invert(T+single,4*k/n,2*k*W/n**2)
    ell=np.log(1/.04);shift=2*ell*(N.max()+2)/(3*n)
    ub=invert(T+single+shift,8*ell/n,4*ell*W/n**2)
    return min(1,invert(ux,2*np.log(100)/n,0)),min(1,invert(ub,2*np.log(100)/n,0))
def cases(group):
    out=[]
    if group=='partition':
        for d in (16,64):
            for shape in ('uniform','skew'):
                p=np.ones(d)/d if shape=='uniform' else np.arange(1,d+1)**-1.3;p/=p.sum()
                for signal in (0.,.1,.4):out.append((f'partition{d}_{shape}_{signal}',np.eye(d),p,np.sqrt(signal)*np.where(np.arange(d)%2,1.,-1.),None,100))
    elif group=='circuit':
        for k in (4,8,12):
            for sc in ('null','misspecified_null','positive'):out.append((f'triple{k}_{sc}',*make_circuit(k,sc),200))
    else:
        for seed in (71,103):
            if group=='tree':
                for corr in (False,True):
                    for depth in (2,3):out.append((f'tree_{seed}_{corr}_{depth}',*tree_population(seed,depth,corr,k=12),20))
            else:
                for ds in ('diabetes','cancer','wine'):
                    for depth in (2,4):out.append((f'{ds}_{seed}_{depth}',*public_population(ds,seed,depth,16),20))
    return out
def main():
    out=[]
    for group in ('partition','circuit','tree','public'):
        for i,(name,B,p,mu,raw,reps) in enumerate(cases(group)):
            q=true_gap(B,p,mu);ref=p@(mu*mu)
            for n,m in [(4096,4096),(4096,16384),(4096,65536),(16384,262144)]:
                seed=202612120+i*100000+n+m;rng=np.random.default_rng(seed)
                for j in range(reps):
                    P=rng.multinomial(4096,p);V=rng.multinomial(m,p);N,R,R2=sample(rng,n,p,mu,raw)
                    for method,u in zip(('refine_cantelli','refine_bernstein','residual_energy'),(*bounds(N,R,R2),upper_mean(R2.sum()/n,n,.05))):
                        out.append((group,name,B.shape[1],len(p),n,m,seed,j,q,ref,method,u))
        print('done',group,flush=True)
    pd.DataFrame(out,columns='group geometry d s n m seed rep true_gap refinement_gap method U'.split()).to_csv(os.path.join(os.path.dirname(__file__),'refinement_baseline_raw.csv'),index=False)
if __name__=='__main__':main()
