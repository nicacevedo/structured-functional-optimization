"""Exploratory split curvature/moment weights and residual-aware selection.
Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python split_weight_geometry_pilot.py.
Uses weighted_geometry_pilot.py; synthetic populations; float64 only.
"""
import csv,sys
import numpy as np
from weighted_geometry_pilot import (pilot_frame,spectral,upper_mean,cantelli,ustat,oracle,cellwise,true_gap,make_circuit,tree_population)
ETA,DELTA,LOSS=.015,.025,.01
CAPS=('clip2','clip4','f8','f16','full')
MODES=('same','sqrt','sqrt2')
def frame(B,P,V,cap,eta):
    f=pilot_frame(B,P,int(cap[1:]) if cap in ('f8','f16') else 1)
    if f is None:return None
    Z,ell,inside=f
    if cap=='full':
        if not inside.all():return None
        a=np.ones(len(ell)); L=ell.max()
    else:
        L=P.sum()/int(cap[1:]) if cap in ('f8','f16') else int(cap[-1])*Z.shape[1]
        a=inside*np.minimum(1,L/np.maximum(ell,1e-300))
    D=Z.T@((V*a/V.sum())[:,None]*Z);ev,U,rad=spectral(D,L,V.sum(),eta)
    if ev[0]<=rad+1e-10:return None
    return a,(Z@U)/np.sqrt(ev-rad),(ev+rad)/(ev-rad)
def rule(f,mode):
    if f is None:return None
    a,H,C=f
    b=a if mode=='same' else np.sqrt(a) if mode=='sqrt' else np.minimum(1,2*np.sqrt(a))
    k2=4. if mode=='sqrt2' and np.any((a>0)&(a<1)) else 1.
    lost=np.divide((1-b)**2,1-a,out=np.zeros_like(a),where=a<1)
    return b[:,None]*H,lost,k2*C.max(),k2*k2*(C@C)
def bound(g,N,R,R2):
    if g is None:return 1.
    H,lost,beta,tr=g;n=N.sum();T=ustat(H,R2,R,n)
    L=0. if not np.any(lost) else upper_mean(R2@lost/n,n,LOSS)
    return min(1,cantelli(T,n,beta,tr,DELTA)+L)
def sample(rng,n,p,mu,raw):
    if raw is None:
        N=rng.multinomial(n,p);R=2*rng.binomial(N,(1+mu)/2)-N;return N,R,N
    pg,inv,mean,noise=raw;ng=rng.multinomial(n,pg);plus=rng.binomial(ng,.5);minus=ng-plus;s=len(p)
    return (np.bincount(inv,weights=ng,minlength=s).astype(int),np.bincount(inv,weights=plus*(mean+noise)+minus*(mean-noise),minlength=s),np.bincount(inv,weights=plus*(mean+noise)**2+minus*(mean-noise)**2,minlength=s))
def proxy(g,V,n,audit=None):
    if g is None:return np.inf
    H,lost,beta,tr=g
    if audit is None:T=.01; L=V@lost/V.sum()
    else:
        N,R,R2=audit;T=max(0,ustat(H,R2,R,N.sum()));L=R2@lost/N.sum()
    return cantelli(T,n,beta,tr,DELTA)+L
def run(name,B,p,mu,raw,reps=30,n=16384,m=262144,m0=4096,nsel=2048):
    rng=np.random.default_rng(20261214+sum(map(ord,name)));q=true_gap(B,p,mu)
    names=['oracle','cellwise','full','design_same','design_all','residual_all']+[c+'_'+v for c in ['clip4','f16'] for v in MODES]
    vals={k:[] for k in names};choices={k:{} for k in ['design_same','design_all','residual_all']}
    for _ in range(reps):
        P=rng.multinomial(m0,p);V=rng.multinomial(m,p)
        sel=sample(rng,nsel,p,mu,raw);test=sample(rng,n-nsel,p,mu,raw);whole=tuple(a+b for a,b in zip(sel,test));N,R,R2=whole
        vals['oracle'].append(oracle(B,p,R2,R,n));vals['cellwise'].append(cellwise(B,V,N,R,R2,p,mu)[0])
        for cap in ['clip4','f16','full']:
            f=frame(B,P,V,cap,ETA)
            for mode in (MODES if cap!='full' else ('same',)):
                vals[cap+'_'+mode if cap!='full' else cap].append(bound(rule(f,mode),*whole))
        g={}
        for cap in CAPS:
            f=frame(B,P,V,cap,ETA/len(CAPS))
            for mode in MODES:g[(cap,mode)]=rule(f,mode)
        for key,allowed,obs,final in [('design_same',[k for k in g if k[1]=='same'],None,whole),('design_all',list(g),None,whole),('residual_all',list(g),sel,test)]:
            j=min(allowed,key=lambda k:proxy(g[k],V,final[0].sum(),obs));label=':'.join(j);choices[key][label]=choices[key].get(label,0)+1
            vals[key].append(bound(g[j],*final))
    return [dict(geometry=name,n=n,m=m,m0=m0,n_selection=nsel if k=='residual_all' else 0,reps=reps,true_gap=q,method=k,median_U=np.median(v),coverage=np.mean(np.asarray(v)+1e-9>=q),useful=np.mean(np.asarray(v)<=.25),vacuous=np.mean(np.asarray(v)>=1-1e-9),selection=';'.join(f'{j}={v}' for j,v in sorted(choices.get(k,{}).items()))) for k,v in vals.items()]
def check():
    rng=np.random.default_rng(148);worst=0.
    for _ in range(1000):
        B=rng.normal(size=(15,5));w=rng.dirichlet(np.ones(15));mu=rng.uniform(-1,1,15);a=rng.uniform(0,1,15);b=np.minimum(1,2*np.sqrt(a));D=B.T@((w*a)[:,None]*B);c=B.T@(w*b*mu);loss=w@(((1-b)**2/(1-a))*mu**2)
        q=true_gap(B,w,mu);rhs=c@np.linalg.solve(D,c)+loss;worst=max(worst,q-rhs)
        assert q<=rhs+1e-10
    print('1000 deterministic split-weight checks; maximum violation',worst,file=sys.stderr)
def main():
    check();setups=[]
    for k in [4,8]:
        for sc in ['misspecified_null','positive']:setups.append((f'triple{k}_{sc}',*make_circuit(k,sc)))
    for corr in [False,True]:
        for depth in [2,3]:setups.append((f'tree_d{depth}_'+('corr' if corr else 'uniform')+'_actual',*tree_population(23,depth,corr)))
    wr=None
    for name,B,p,mu,raw in setups:
        rows=run(name,B,p,mu,raw)
        if wr is None:wr=csv.DictWriter(sys.stdout,fieldnames=rows[0].keys());wr.writeheader()
        wr.writerows(rows);sys.stdout.flush();print('done',name,file=sys.stderr)
if __name__=='__main__':main()
