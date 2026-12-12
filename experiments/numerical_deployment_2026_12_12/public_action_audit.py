"""Actual one-pass held-out public dataset action audit. 50/50 train/holdout.
No true-gap or coverage assertion; iid representative-row assumption required.
Training-only candidate new tree, joint 95% portfolio (2x.0125 upper, .025 lower).
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from deployment_benchmark import *
from deep_leaf_stress import compress_tuple
from sklearn.tree import DecisionTreeRegressor
from verified_pooled import bounded_kl,sqrt_up
from pathlib import Path
OUT=Path(__file__).parent

def main():
    out=[];err=F(1,1<<17)+F(1,1<<52)
    for name,X,y in public_data():
        for seed in [17,41,83]:
            rng=np.random.default_rng(seed+3187);ix=rng.permutation(len(y));tr,te=np.split(ix,[len(y)//2]);n=len(te)
            for depth,trees in [(2,8),(3,32)]:
                mod=fit(X[tr],y[tr],seed,depth,trees);f=np.clip(mod.predict(X),0,1);J=leaf(mod,X);r=y-f
                best=None
                for cd in [1,2,3]:
                    model=DecisionTreeRegressor(max_depth=cd,min_samples_leaf=20,random_state=seed).fit(X[tr],r[tr]);vt=np.rint(np.clip(model.predict(X[tr]),-.5,.5)*RS).astype(np.int64)/RS;score=np.mean(2*r[tr]*vt-vt*vt)
                    if best is None or score>best[0]:best=(score,cd,model)
                _,cd,cand=best;vi=np.rint(np.clip(cand.predict(X[te]),-.5,.5)*RS).astype(np.int64);Rmax=F(1,2);rv=np.rint(r[te]*RS).astype(np.int64);N0=len(rv);riskmean=F(sum(int(a)**2 for a in rv),n*RS*RS)
                energy0=bounded_kl(riskmean,n,F(1,80),True);energy=min(F(1),(sqrt_up(energy0)+err)**2)
                J0,N,V,R,R2,IR,IR2=compress_tuple(J[te],J[:0],r[te]);t=time.perf_counter();upper,diag=certified(J0,N,V,IR,IR2,total=F(1,80),leaf_tuples=True);secs=time.perf_counter()-t
                U=min(energy,upper);emp=F(sum(2*int(a)*int(b)-int(b)**2 for a,b in zip(rv,vi)),n*RS*RS);gmin=-2*Rmax-Rmax*Rmax;gwidth=4*Rmax;lower=gmin+gwidth*bounded_kl((emp-gmin)/gwidth,n,F(1,40),False)-2*Rmax*err
                out.append(dict(case=f'{name}_d{depth}_s{seed}',dataset=name,n=n,train_n=len(tr),depth=depth,candidate_depth=cd,risk=float(riskmean),energy_U=float(energy),pooled_U=float(upper),portfolio_U=float(U),candidate_empirical=float(emp),candidate_L=float(lower),separated=lower>U,stop05=U<=F(1,20),stop025=U<=F(1,40),strict=U<=F(1,40) and lower>=F(1,20),seconds=secs,cells=len(J0)))
        print(name,flush=True);pd.DataFrame(out).to_csv(OUT/'public_action_onepass.csv',index=False)
if __name__=='__main__':main()
