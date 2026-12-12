"""Joint 95% action comparison on independently trained stumps.
Candidate is best of six bounded 4-leaf interaction trees using training only.
Numerical upper and lower are exact rational given rounded input; underlying
population synthetic iid, not deployment. Frozen data-generator and seed.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import itertools
from deployment_benchmark import *
from verified_pooled import sqrt_up,log_up
from pathlib import Path
OUT=Path(__file__).parent

def train_candidate(X,tr,r):
    best=None
    for i,j in itertools.combinations(range(X.shape[1]),2):
        c=((X[:,i]>0).astype(int)*2+(X[:,j]>0));N=np.bincount(c[tr],minlength=4);R=np.bincount(c[tr],weights=r,minlength=4);v=np.clip(np.divide(R,N,out=np.zeros(4),where=N>0),-.5,.5);vi=np.rint(v*RS).astype(np.int64);g=np.mean(2*r*vi[c[tr]]/RS-(vi[c[tr]]/RS)**2)
        if best is None or g>best[0]:best=(g,i,j,vi[c])
    return best[1:]

def main(extra=False):
    rec=[];pop=[];X=np.array(np.meshgrid(*[[-1.,1.]]*4,indexing='ij')).reshape(4,-1).T;m=.5+.045*X.sum(1)+.30*X[:,0]*X[:,1]
    for corr in [0,.25]:
        p=(1+corr*X[:,0]*X[:,1])/len(X)
        for seed in [17,41,83]:
            rng=np.random.default_rng(8802+seed+int(corr*100));tr=rng.choice(len(X),size=12000,p=p);y=rng.binomial(1,m[tr]);mod=fit(X[tr],y,seed,1,32);f=np.clip(mod.predict(X),0,1);J=leaf(mod,X);g,ref,s,d=oracle(J,p,m-f);risk=p@((m-f)**2+m*(1-m));i,j,vi=train_candidate(X,tr,y-f[tr]);v=vi/RS;gain=p@(2*(m-f)*v-v*v);name=f'interaction_corr{corr}_s{seed}';pop.append(dict(case=name,gap=g,ref_gap=ref,risk=risk,candidate_gain=gain,pair=f'{i}:{j}'));print(name,g,ref,gain,i,j,flush=True)
            U,idx=np.unique(J,axis=0,return_inverse=True);B=rows(U);plus=np.rint((1-f)*RS).astype(np.int64);minus=np.rint(-f*RS).astype(np.int64);rmax=F(int(np.max(abs(vi))),RS);err=F(1,1<<17)+F(1,1<<52)
            for n,unl in ([(4096,16384),(8192,0),(8192,32768),(16384,0)] if extra else [(4096,0),(16384,65536)]):
                rng=np.random.default_rng(928172+seed+int(corr*1000)+n+(unl if extra else 0)+int(extra)*100000)
                # fixed joint budget: 2.5% U existing, 2.5% L candidate.
                lowpen=4*rmax*sqrt_up(log_up(F(40))/(2*n))+2*rmax*err
                for rep in range(200):
                    N0=rng.multinomial(n,p);V0=rng.multinomial(unl,p);Y1=rng.binomial(N0,m);r1=Y1*plus+(N0-Y1)*minus;r2=Y1*plus*plus+(N0-Y1)*minus*minus
                    N=np.zeros(s,np.int64);V=N.copy();R=N.copy();R2=N.copy();np.add.at(N,idx,N0);np.add.at(V,idx,V0);np.add.at(R,idx,r1);np.add.at(R2,idx,r2);seen=N+V>0
                    t=time.perf_counter();up,diagn=certified(B[seen],N[seen],V[seen],R[seen],R2[seen],total=F(1,40));elapsed=time.perf_counter()-t
                    emp=F(sum(2*int(a)*int(b)-int(c)*int(b)**2 for a,b,c in zip(r1,vi,N0)),n*RS*RS);low=emp-lowpen
                    rec.append(dict(case=name,n=n,m=unl,rep=rep,U_existing=float(up),L_candidate=float(low),candidate_empirical=float(emp),true_gap=g,true_gain=gain,true_risk=risk,joint_coverage=float(up)+1e-10>=g and float(low)<=gain+1e-10,action_separated=low>up,strict_decision=up<=F(1,40) and low>=F(1,20),seconds=elapsed))
            pd.DataFrame(rec).to_csv(OUT/('action_allocation_raw.csv' if extra else 'action_raw.csv'),index=False);pd.DataFrame(pop).to_csv(OUT/('action_allocation_populations.csv' if extra else 'action_populations.csv'),index=False)
if __name__=='__main__':main(len(sys.argv)>1)
