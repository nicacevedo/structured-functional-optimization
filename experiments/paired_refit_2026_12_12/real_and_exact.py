"""Exact arithmetic reference replays and actual public/finite-pool action audits."""
from benchmark import *
from exact_action import action
import statsmodels.api as sm

def synthetic_exact():
    rows=[];X=np.array(np.meshgrid(*[[-1.,0.,1.]]*4,indexing='ij')).reshape(4,-1).T
    for corr in [0,2]:
     for inter in [0,.12,.24]:
      for nt in [4,32]:
       for seed in [31,73]:
        p=np.exp(-corr*(X[:,0]-X[:,1])**2);p/=p.sum();mu=.5+.06*X.sum(1)+inter*X[:,0]*X[:,1];rng=np.random.default_rng(seed+1000*corr+int(inter*10000));tr=rng.choice(len(X),12000,p=p);y=rng.binomial(1,mu[tr]);B,Z,L,f,v,g,_=actions(X,tr,y,seed,nt);Z=Z.astype(np.int64);G=B.T@(p[:,None]*B);c=B.T@(p*(mu-f));gap=c@np.linalg.pinv(G)@c;gain=p@(2*(mu-f)*g-g*g);D=gap-gain;case=f'c{corr}_i{inter}_t{nt}_s{seed}'
        rng=np.random.default_rng(32123+seed+corr*10000+int(inter*10000)+nt);r0=-np.rint(f*RS).astype(np.int64);r1=RS+r0;v0=np.rint(v*RS).astype(np.int64);g0=np.rint(g*RS).astype(np.int64)
        for n in [4096,8192]:
         N=rng.multinomial(n,p);Y=rng.binomial(N,mu);r=action(Z,N,Y,r0,r1,v0,g0,L);fp,*_=evaluate(Z,L,f,v,g,N,Y)
         rows.append(dict(case=case,n=n,contrast=D,**{k:float(v) for k,v in r.items()},float_paired=fp['paired'],float_separate=fp['separate'],covered=float(r['joint_lower'])<=D+1e-10 and float(r['joint_upper'])>=D-1e-10 and float(r['paired'])>=D-1e-10 and float(r['separate'])>=D-1e-10))
        pd.DataFrame(rows).to_csv(OUT/'exact_replay.csv',index=False)
    print('exact replay',len(rows),flush=True)

def run_public():
    rows=[]
    for name,X,y in public_data():
     for seed in [101,203,307]:
      rng=np.random.default_rng(seed);idx=rng.permutation(len(y));tr,au=idx[:len(y)//2],idx[len(y)//2:]
      for nt in [4,32]:
       B,Z,L,f,v,g,vcap=actions(X,tr,y[tr],seed,nt);Z=Z.astype(np.int64);rr=np.rint((y-f)*RS).astype(np.int64);vi=np.rint(v*RS).astype(np.int64);gi=np.rint(g*RS).astype(np.int64);hcap=RS//2;vmax=int(np.ceil(vcap*RS));gmax=vmax+hcap;N=np.ones(len(au),np.int64);Y=np.zeros_like(N);a=action(Z[au],N,Y,rr[au],rr[au],vi[au],gi[au],L,caps=(vmax,gmax,hcap));rows.append(dict(case=name,seed=seed,trees=nt,n=len(au),d=B.shape[1],**{k:float(v) for k,v in a.items()},empirical_paired=float(np.mean((y[au]-f[au]-g[au])**2-(y[au]-f[au]-v[au])**2))))
      pd.DataFrame(rows).to_csv(OUT/'public.csv',index=False)
     print(name,flush=True)

def finite():
    z=sm.datasets.randhie.load_pandas();X=np.asarray(z.exog);y=np.asarray(z.endog>0,float);rows=[];pop=[]
    for seed in [101,203,307]:
     rng=np.random.default_rng(seed+512);ix=rng.permutation(len(y));tr,au=ix[:6000],ix[6000:];P=len(au)
     for nt in [4,32]:
      B,Z,L,f,v,g,vcap=actions(X,tr,y[tr],seed,nt);Z=Z.astype(np.int64);rr=np.rint((y-f)*RS).astype(np.int64);vi=np.rint(v*RS).astype(np.int64);gi=np.rint(g*RS).astype(np.int64);hcap=RS//2;vmax=int(np.ceil(vcap*RS));gmax=vmax+hcap;B0=B[au];r0=y[au]-f[au];gap=np.mean((B0@np.linalg.lstsq(B0,r0,rcond=None)[0])**2);gain=np.mean(2*r0*g[au]-g[au]**2);D=gap-gain;vg=np.mean(2*r0*v[au]-v[au]**2);pop.append(dict(seed=seed,trees=nt,gap=gap,gain=gain,contrast=D,remainder=gap-vg))
      for n in [2048,8192,P-1,P]:
       for rep in range(10 if n<P-1 else 1):
        j=au[rng.choice(P,n,replace=False)];N=np.ones(n,np.int64);Y=np.zeros_like(N);a=action(Z[j],N,Y,rr[j],rr[j],vi[j],gi[j],L,caps=(vmax,gmax,hcap),P=P);rows.append(dict(seed=seed,trees=nt,n=n,rep=rep,contrast=D,**{k:float(v) for k,v in a.items()},covered=float(a['joint_lower'])<=D+1e-10 and float(a['joint_upper'])>=D-1e-10 and float(a['paired'])>=D-1e-10 and float(a['separate'])>=D-1e-10))
      pd.DataFrame(rows).to_csv(OUT/'finite.csv',index=False);pd.DataFrame(pop).to_csv(OUT/'finite_populations.csv',index=False);print(seed,nt,D,flush=True)
if __name__=='__main__':
    import sys;globals()[sys.argv[1]]()
