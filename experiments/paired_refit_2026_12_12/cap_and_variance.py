"""Matched SRS/public action sensitivity: training-certified caps and scalar variance.
Full covariate data are used for prediction/routing checks, not cap selection.
"""
from benchmark import *
from exact_action import action
import statsmodels.api as sm

def capped_actions(X,tr,y,seed,nt):
    mod=fit(X[tr],y,seed,1,nt);B,groups=frames(mod,X);S,L=transform(B[tr],groups);Z=B@S;f=np.clip(mod.predict(X),0,1)
    theta=np.rint(np.linalg.lstsq(B[tr],y-f[tr],rcond=None)[0]*RS).astype(np.int64);vi=B@theta;v=vi/RS
    tree=LGBMRegressor(n_estimators=1,max_depth=2,num_leaves=4,learning_rate=1.,min_child_samples=20,n_jobs=1,verbosity=-1,random_state=seed+1).fit(X[tr],y-f[tr]-v[tr]);h=np.rint(np.clip(tree.predict(X),-.5,.5)*RS).astype(np.int64);gi=vi+h;g=gi/RS
    # Exact extrema over enlarged product of ordered threshold states.
    assert sorted(j for a in groups for j in a)==list(range(1,len(theta)))
    vl=vu=int(theta[0]);
    for a in groups:
        z=-sum(int(theta[j]) for j in a);states=[z]
        for j in a:z+=2*int(theta[j]);states.append(z)
        vl+=min(states);vu+=max(states)
    vm=max(abs(vl),abs(vu));oldvm=sum(abs(int(x)) for x in theta)
    # Candidate leaf values from training, with all leaves represented and routing verified.
    ids=tree.predict(X,pred_leaf=True).reshape(-1).astype(int);k=int(tree.booster_.dump_model()['tree_info'][0]['num_leaves']);vals={}
    assert sorted(set(ids[tr]))==list(range(k))
    for j in tr:
        j=int(j);a=int(ids[j]);b=int(h[j]);assert a not in vals or vals[a]==b;vals[a]=b
    assert all(int(z)==vals[int(i)] for i,z in zip(ids,h))
    hm=max(abs(x) for x in vals.values());assert hm<=RS//2 and max(abs(vi))<=vm
    return B,Z,L,f,v,g,(oldvm,oldvm+RS//2,RS//2),(vm,vm+hm,hm)

def run_finite():
    z=sm.datasets.randhie.load_pandas();X=np.asarray(z.exog);y=np.asarray(z.endog>0,float);rows=[];pop=[]
    for seed in [101,203,307]:
     rng=np.random.default_rng(seed+512);ix=rng.permutation(len(y));tr,au=ix[:6000],ix[6000:];P=len(au)
     for nt in [4,32]:
      B,Z,L,f,v,g,old,tight=capped_actions(X,tr,y[tr],seed,nt);rr=np.rint((y-f)*RS).astype(np.int64);vi=np.rint(v*RS).astype(np.int64);gi=np.rint(g*RS).astype(np.int64);B0=B[au];r0=y[au]-f[au];gap=np.mean((B0@np.linalg.lstsq(B0,r0,rcond=None)[0])**2);gain=np.mean(2*r0*g[au]-g[au]**2);D=gap-gain
      pop.append(dict(seed=seed,trees=nt,contrast=D,old_vcap=old[0]/RS,tight_vcap=tight[0]/RS,old_hcap=old[2]/RS,tight_hcap=tight[2]/RS))
      for n in [2048,8192,P-1,P]:
       for rep in range(10 if n<P-1 else 1):
        j=au[rng.choice(P,n,replace=False)];N=np.ones(n,np.int64);Y=np.zeros_like(N)
        for method,caps,smeth in [('old_kl',old,'kl'),('tight_kl',tight,'kl'),('old_var',old,'variance'),('tight_var',tight,'variance')]:
            a=action(Z[j],N,Y,rr[j],rr[j],vi[j],gi[j],L,caps=caps,P=P,srs_method=smeth);r={k:float(v) for k,v in a.items()};rows.append(dict(seed=seed,trees=nt,n=n,rep=rep,contrast=D,method=method,**r,covered=r['joint_lower']<=D+1e-10 and r['joint_upper']>=D-1e-10 and r['paired']>=D-1e-10 and r['separate']>=D-1e-10))
      pd.DataFrame(rows).to_csv(OUT/'finite_sensitivity.csv',index=False);pd.DataFrame(pop).to_csv(OUT/'cap_populations.csv',index=False);print(seed,nt,D,tight,flush=True)

def run_public():
    rows=[]
    for name,X,y in public_data():
     for seed in [101,203,307]:
      rng=np.random.default_rng(seed);idx=rng.permutation(len(y));tr,au=idx[:len(y)//2],idx[len(y)//2:]
      for nt in [4,32]:
       B,Z,L,f,v,g,old,tight=capped_actions(X,tr,y[tr],seed,nt);rr=np.rint((y-f)*RS).astype(np.int64);vi=np.rint(v*RS).astype(np.int64);gi=np.rint(g*RS).astype(np.int64);N=np.ones(len(au),np.int64);Y=np.zeros_like(N)
       for tag,caps in [('old',old),('tight',tight)]:
        a=action(Z[au],N,Y,rr[au],rr[au],vi[au],gi[au],L,caps=caps);rows.append(dict(case=name,seed=seed,trees=nt,n=len(au),d=B.shape[1],method=tag,vcap=caps[0]/RS,hcap=caps[2]/RS,**{k:float(v) for k,v in a.items()}))
      pd.DataFrame(rows).to_csv(OUT/'public_sensitivity.csv',index=False)
     print(name,flush=True)
if __name__=='__main__':
    import sys;globals()[sys.argv[1]]()
