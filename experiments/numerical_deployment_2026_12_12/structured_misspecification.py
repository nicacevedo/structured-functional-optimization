"""Natural interaction signal, not oracle-engineered residuals. Fixed model seeds.
Compare stumps vs depth-2 trees; labels binary, target regression squared loss."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd
from deployment_benchmark import *
from pathlib import Path
OUT=Path(__file__).parent

def main():
    X=np.array(np.meshgrid(*[[-1.,1.]]*4,indexing='ij')).reshape(4,-1).T;rec=[];pop=[]
    # Genuine nonlinear regression, additive main effects ensure all stumps appear.
    m=.5+.045*X.sum(1)+.30*X[:,0]*X[:,1];assert (m>=0).all() and (m<=1).all()
    for corr in [0,.25]:
        p=(1+corr*X[:,0]*X[:,1])/len(X)
        for seed in [17,41,83]:
            rng=np.random.default_rng(8802+seed+int(corr*100));tr=rng.choice(len(X),size=12000,p=p);Y=rng.binomial(1,m[tr])
            for depth in [1,2]:
                mod=fit(X[tr],Y,seed,depth,32);f=np.clip(mod.predict(X),0,1);J=leaf(mod,X);g,ref,s,d=oracle(J,p,m-f);risk=p@((m-f)**2+m*(1-m));name=f'interaction_corr{corr}_d{depth}_s{seed}';pop.append(dict(case=name,true_gap=g,refinement_gap=ref,risk=risk,cells=s,rank=d));print(name,g,ref,risk,s,d,flush=True)
                U,idx=np.unique(J,axis=0,return_inverse=True);w=np.bincount(idx,weights=p);B=rows(U);# conditional distributions of r within cells: sample original covariates
                for n,unl in [(4096,0),(16384,65536)]:
                    rng=np.random.default_rng(20261212+seed+depth*10000+int(corr*1000)+n)
                    for rep in range(100):
                        # Aggregate sampling by original X values; all r bounded. Independent iid audit.
                        N0=rng.multinomial(n,p);V0=rng.multinomial(unl,p);R1=rng.binomial(N0,m);R0=R1-N0*f;R20=R1*(1-f)**2+(N0-R1)*f*f
                        N=np.bincount(idx,weights=N0,minlength=s).astype(int);V=np.bincount(idx,weights=V0,minlength=s).astype(int);R=np.bincount(idx,weights=R0,minlength=s);R2=np.bincount(idx,weights=R20,minlength=s)
                        # raw observed rows only
                        seen=N+V>0;No,Vo,Ro,R2o,Bo=N[seen],V[seen],R[seen],R2[seen],B[seen]
                        vals={'energy':kl_upper(R2.sum()/n,n),'refinement':refinement(No,Ro,R2o),'pooled_raw':pooled(Bo,No,Vo,Ro,R2o,'raw')[0],'pooled_exact':pooled(Bo,No,Vo,Ro,R2o)[0],'pooled_single':pooled(Bo,No,Vo,Ro,R2o,singleton=True)[0]}
                        if rep<10:
                            plus=np.rint((1-f)*RS).astype(np.int64);minus=np.rint(-f*RS).astype(np.int64);r1=R1*plus+(N0-R1)*minus;r2=R1*plus*plus+(N0-R1)*minus*minus
                            ir=np.zeros(s,np.int64);ir2=ir.copy();np.add.at(ir,idx,r1);np.add.at(ir2,idx,r2);val,_=certified(Bo,No,Vo,ir[seen],ir2[seen]);vals['verified64']=float(val)
                        rec.extend(dict(case=name,n=n,m=unl,rep=rep,true_gap=g,refinement_gap=ref,risk=risk,method=key,U=v) for key,v in vals.items())
                pd.DataFrame(rec).to_csv(OUT/'interaction_raw.csv',index=False);pd.DataFrame(pop).to_csv(OUT/'interaction_populations.csv',index=False)
if __name__=='__main__':main()
