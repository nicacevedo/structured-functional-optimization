"""Follow-up: allocation of fixed unlabeled budget between frame fitting and validation.
Run: OPENBLAS_NUM_THREADS=1 python geometry_allocation_benchmark.py
Independent validation, matched total budgets, exploratory (not preregistered).
"""
from geometry_validation_benchmark import *

def run2(name,B,p,mu,raw,n,m,reps,seed):
    rng=np.random.default_rng(seed);q=true_gap(B,p,mu);out=[]
    for rep in range(reps):
        P=rng.multinomial(4096,p);V1=rng.multinomial(m//2,p);V2=rng.multinomial(m-m//2,p);N,R,R2=sample(rng,n,p,mu,raw)
        for alloc,PP,V in [('base',P,V1+V2),('half',P+V1,V2)]:
            # frame allocation and method chosen ex ante; each selector uses 3-frame union bound.
            gs=[geometry(frame(B,PP,c),V,p,ETA/len(CAPS)) for c in CAPS]
            for i,typ in enumerate(('matrix','scalar')):
                gg=[g[i] for g in gs];idx=min(range(len(gg)),key=lambda j:np.inf if gg[j] is None else cantelli(.01,n,gg[j][2],gg[j][3],DELTA)+V@gg[j][1]/V.sum());g=gg[idx]
                u,l,b,fail,fall=upper(g,N,R,R2)
                out.append((name,n,m,seed,rep,q,alloc+'_'+typ,u,l,b,fail,fall,CAPS[idx]))
    return out

def main():
    cases=[]
    for k,sc in [(4,'positive'),(8,'misspecified_null'),(8,'positive'),(12,'null')]:cases.append((f'triple{k}_{sc}',*make_circuit(k,sc),1000))
    for name,seed,depth,corr in [('tree_corr_d2',109,2,True),('tree_corr_d3',109,3,True),('tree_uniform_d3',109,3,False)]:cases.append((name,*tree_population(seed,depth,corr,k=12),100))
    for name in ('diabetes','cancer','wine'):cases.append((name,*public_population(name,109,3,16),100))
    cols='geometry n m seed rep true_gap method U loss beta sandwich_fail fallback selected'.split();path=os.path.join(os.path.dirname(__file__),'geometry_allocation_raw.csv');first=True
    for i,(name,B,p,mu,raw,reps) in enumerate(cases):
        for m in (16384,65536):
            a=run2(name,B,p,mu,raw,4096,m,reps,202612130+i*100000+m);pd.DataFrame(a,columns=cols).to_csv(path,index=False,mode='w' if first else 'a',header=first);first=False
        print('done',name,flush=True)
if __name__=='__main__':main()
