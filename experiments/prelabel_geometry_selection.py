"""Small exploratory design-only selection test, using the preceding pilot.
Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python prelabel_geometry_selection.py.
The selection proxy is a heuristic; validity uses only the geometry/mass events
and an independent label audit, not accuracy of the proxy.
"""
import csv,sys
import numpy as np
from weighted_geometry_pilot import (pilot_frame,spectral,upper_mean,cantelli,
    clipped,cellwise,oracle,true_gap,make_circuit,tree_population,ETA,MASS,ENERGY,DELTA)

CAPS=('f8','f16','full')

def geometry_proxy(B,P,V,n,cap,a0=.01):
    # Uses no labels and no true population probabilities.
    frame=pilot_frame(B,P,1 if cap=='full' else int(cap[1:]))
    if frame is None:return np.inf
    Z,ell,inside=frame
    if cap=='full':
        if not inside.all():return np.inf
        a=np.ones(len(ell));L=ell.max() # finite known allowable support for baseline
    else:
        L=P.sum()/int(cap[1:]);a=inside*np.minimum(1,L/np.maximum(ell,1e-300))
    m=V.sum();S=Z.T@((V*a/m)[:,None]*Z)
    ev,_,rad=spectral(S,L,m,ETA/len(CAPS))
    if ev[0]<=rad+1e-10:return np.inf
    C=(ev+rad)/(ev-rad);mass=0. if cap=='full' else upper_mean(V@(1-a)/m,m,MASS/len(CAPS))
    # Proxy for width at a predeclared weighted gap a0, not a claim on the true gap.
    return cantelli(C.max()*a0,n,C.max(),C@C,DELTA)+mass

def run(name,B,p,mu,raw,n=16384,m=262144,reps=30,pilot=4096):
    rng=np.random.default_rng(20261213+sum(map(ord,name)));s=len(p);q=true_gap(B,p,mu);vals={k:[] for k in ['design_selected','joint_min','cellwise','full','oracle']};counts={c:0 for c in CAPS}
    for _ in range(reps):
        P=rng.multinomial(pilot,p);V=rng.multinomial(m,p)
        cap=min(CAPS,key=lambda c:geometry_proxy(B,P,V,n,c));counts[cap]+=1
        if raw is None:
            N=rng.multinomial(n,p);R=2*rng.binomial(N,(1+mu)/2)-N;R2=N
        else:
            pg,inv,mean,noise=raw;ng=rng.multinomial(n,pg);plus=rng.binomial(ng,.5);minus=ng-plus
            N=np.bincount(inv,weights=ng,minlength=s).astype(int)
            R=np.bincount(inv,weights=plus*(mean+noise)+minus*(mean-noise),minlength=s)
            R2=np.bincount(inv,weights=plus*(mean+noise)**2+minus*(mean-noise)**2,minlength=s)
        vals['design_selected'].append(clipped(B,P,V,N,R,R2,p,mu,cap,eta=ETA/3,mass_eta=MASS/3,delta=DELTA,energy_eta=ENERGY,require_all=cap=='full')[0])
        vals['joint_min'].append(min(clipped(B,P,V,N,R,R2,p,mu,c,eta=ETA/3,mass_eta=MASS/3,delta=DELTA/3,energy_eta=ENERGY/3,require_all=c=='full')[0] for c in CAPS))
        vals['cellwise'].append(cellwise(B,V,N,R,R2,p,mu)[0]);vals['full'].append(clipped(B,P,V,N,R,R2,p,mu,'full',eta=.02,delta=.03,require_all=True)[0]);vals['oracle'].append(oracle(B,p,R2,R,n))
    return [dict(geometry=name,n=n,m=m,pilot=pilot,reps=reps,true_gap=q,method=k,median_U=np.median(v),coverage=np.mean(np.asarray(v)+1e-9>=q),useful=np.mean(np.asarray(v)<=.25),selected_f8=counts['f8'],selected_f16=counts['f16'],selected_full=counts['full']) for k,v in vals.items()]

def main():
    setups=[]
    for k in [4,8]:
        for sc in ['misspecified_null','positive']:setups.append((f'triple{k}_{sc}',*make_circuit(k,sc)))
    for corr in [False,True]:
        for depth in [2,3]:setups.append((f'tree_d{depth}_'+('corr' if corr else 'uniform')+'_actual',*tree_population(23,depth,corr)))
    wr=None
    for name,B,p,mu,raw in setups:
        rows=run(name,B,p,mu,raw)
        if wr is None:wr=csv.DictWriter(sys.stdout,fieldnames=rows[0].keys());wr.writeheader()
        wr.writerows(rows);sys.stdout.flush()
        print('done',name,file=sys.stderr)
if __name__=='__main__':main()
