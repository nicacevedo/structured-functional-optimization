"""Deep 64-tree synthetic stress, block-only numerically verified path.
No dense global leaf feature matrix needed by the kernel implementation.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from deployment_benchmark import *
from verified_pooled import leaf_kernel
from pathlib import Path
OUT=Path(__file__).parent

def compress_tuple(Jl,Jv,r):
    J,idx=np.unique(np.vstack([Jl,Jv]),axis=0,return_inverse=True);n=len(r);N=np.bincount(idx[:n],minlength=len(J));V=np.bincount(idx[n:],minlength=len(J));R=np.bincount(idx[:n],weights=r,minlength=len(J));R2=np.bincount(idx[:n],weights=r*r,minlength=len(J));ri=np.rint(r*RS).astype(np.int64);IR=np.zeros(len(J),np.int64);IR2=IR.copy();np.add.at(IR,idx[:n],ri);np.add.at(IR2,idx[:n],ri*ri);return J,N,V,R,R2,IR,IR2

def main(start=0,end=4):
    X=np.array(np.meshgrid(*[np.linspace(0,1,12)]*3,indexing='ij')).reshape(3,-1).T;m=np.clip(.5+.26*np.sin(2*np.pi*X[:,0])+.16*(2*X[:,1]-1)*(2*X[:,2]-1),.02,.98);rec=[]
    for ix,(corr,high) in enumerate([(False,False),(False,True),(True,False),(True,True)]):
        if not start<=ix<end:continue
        p=np.exp(-40*(X[:,0]-X[:,1])**2) if corr else np.ones(len(X));p=p/p.sum();rng=np.random.default_rng(17+int(corr)*1000+high*100);tr=rng.choice(len(X),6000,p=p);y=rng.binomial(1,m[tr]) if high else m[tr];mod=fit(X[tr],y,17,5,64);f=np.clip(mod.predict(X),0,1);J=leaf(mod,X);g,ref,s,d=oracle(J,p,m-f);name=f'deep_corr{int(corr)}_high{int(high)}';risk=p@((m-f)**2+(m*(1-m) if high else 0));print(name,s,d,g,ref,flush=True)
        for n,unl in [(4096,16384),(16384,65536)]:
            rng=np.random.default_rng(43272+n+int(corr)*1000+high*100);l=rng.choice(len(X),n,p=p);v=rng.choice(len(X),unl,p=p);y=rng.binomial(1,m[l]) if high else m[l];r=y-f[l]
            t=time.perf_counter();J0,N,V,R,R2,IR,IR2=compress_tuple(J[l],J[v],r);prep=time.perf_counter()-t;cols=sum(len(np.unique(J0[:,j])) for j in range(J0.shape[1]));mem_dense=len(J0)*cols*8;mem_tuple=J0.nbytes;meta=dict(case=name,n=n,m=unl,true_gap=g,ref_gap=ref,risk=risk,pop_cells=s,pop_rank=d,obs=len(J0),repeated=int((N>=2).sum()),raw_cols=cols,dense_bytes=mem_dense,tuple_bytes=mem_tuple,prep_seconds=prep)
            for block in [32,64,128]:
                t=time.perf_counter();U,diag=certified(J0,N,V,IR,IR2,block=block,leaf_tuples=True);rec.append(dict(**meta,method=f'kernel{block}',U=float(U),seconds=time.perf_counter()-t,states=str(diag['states']),inflation=diag['inflation'],max_kernel_bytes=8*block**2))
            for name2,fun in [('energy',lambda:kl_upper(np.mean(r*r),n)),('refinement',lambda:refinement(N,R,R2))]:
                t=time.perf_counter();U=fun();rec.append(dict(**meta,method=name2,U=U,seconds=time.perf_counter()-t))
            pd.DataFrame(rec).to_csv(OUT/f'deep_leaf_stress_{start}_{end}.csv',index=False)
if __name__=='__main__':main(*(map(int,sys.argv[1:])))
