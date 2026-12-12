"""Exploratory population-gap audit with pilot-frozen leverage clipping.
Run: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python weighted_geometry_pilot.py
Dependencies numpy scipy sympy lightgbm; amplification_verification.py and
frozen_tree_geometry_pilot.py in same directory. All populations synthetic.
Float64 prototype, not outward-rounded numerical certification.
"""
import csv,sys
import numpy as np
from scipy.linalg import qr
from scipy.stats import beta
import sympy as sp
import lightgbm as lgb
from amplification_verification import triple_circuit
from frozen_tree_geometry_pilot import thresholds,mean_function

M=1.; ETA=.015; MASS=.005; ENERGY=.005; DELTA=.025

def basis(B):
    _,r,j=qr(B,mode='economic',pivoting=True)
    d=np.sum(abs(np.diag(r))>1e-9)
    return B[:,j[:d]]

def true_gap(B,p,mu,a=None):
    w=p if a is None else p*a
    X=np.sqrt(w)[:,None]*B;y=np.sqrt(w)*mu
    v=X@np.linalg.lstsq(X,y,rcond=1e-12)[0]
    return np.dot(v,v)

def upper_mean(z,n,eta):
    t=np.log(1/eta)/n
    return min(1.,z+t+np.sqrt(t*t+2*t*z))

def cantelli(T,n,beta_max,trace2,delta=DELTA):
    k=(1-delta)/delta; a=4*k*beta_max/n; b=2*k*trace2/(n*(n-1));z=max(T,0.)
    return z+a/2+np.sqrt(a*z+a*a/4+b)

def ustat(H,N,R,n):
    # H maps one observation to a vector (scaled residual not included).
    t=R@H; diag=N@np.sum(H*H,axis=1)
    return (t@t-diag)/(n*(n-1)) # labels +/-1

def spectral(S,L,m,eta):
    d=len(S);t=np.log(2*d/eta);a=2*L*t/m;b=2*L*t/(3*m)
    ev,V=np.linalg.eigh(S);u=(np.sqrt(a)+np.sqrt(a+4*(ev[-1]+b)))/2
    rad=np.sqrt(a)*u+b
    return ev,V,rad

def pilot_frame(B,P):
    # Span and whitening of pilot rows; features outside span receive weight zero.
    X=np.sqrt(P/P.sum())[:,None]*B
    _,s,V=np.linalg.svd(X,full_matrices=False);d=int(np.sum(s>1e-10*s[0]))
    if not d:return None
    V=V[:d].T;W=B@V
    inside=np.linalg.norm(B-W@V.T,axis=1)<=1e-8*np.maximum(1,np.linalg.norm(B,axis=1))
    Z=W/s[:d];ell=np.sum(Z*Z,axis=1)
    return Z,ell,inside

def clipped(B,P,V,N,R,p,mu,cap,eta=ETA,mass_eta=MASS,delta=DELTA,energy_eta=ENERGY,require_all=False):
    n=N.sum();m=V.sum();s=len(p);frame=pilot_frame(B,P)
    if frame is None:return (1.,1.,True,0.,0.,np.nan,np.nan)
    Z,ell,inside=frame;d=Z.shape[1]
    if require_all and not inside.all():return (1.,0.,True,d,0.,np.nan,np.nan)
    if cap=='full':
        a=np.ones(s);L=ell.max() # full allowable support supplied to baseline
    else:
        L=cap*d;a=inside*np.minimum(1.,L/np.maximum(ell,1e-300))
    S=Z.T@((V*a/m)[:,None]*Z)
    ev,U,rad=spectral(S,L,m,eta)
    lost=(1-a); mass=upper_mean(V@lost/m,m,mass_eta)
    # r^2 = 1 for these binary residuals, so this is an independent sample of same energy.
    energy=upper_mean(N@lost/n,n,energy_eta)
    loss=0. if cap=='full' else min(mass,energy)
    qalpha=true_gap(B,p,mu,a); true_loss=p@lost
    if ev[0]-rad<=1e-10:return (1.,loss,True,d,true_loss,qalpha,np.nan)
    C=(ev+rad)/(ev-rad);H=(a[:,None]*Z@U)/np.sqrt(ev-rad)
    T=ustat(H,N,R,n);qbound=cantelli(T,n,C.max(),C@C,delta)
    # Diagnostic true population sandwich; not used by method.
    D=Z.T@((p*a)[:,None]*Z);err=np.linalg.norm(S-D,2)
    return (min(1.,qbound+loss),loss,False,d,true_loss,qalpha,err<=rad+1e-10)

def cellwise(B,V,N,R,p,mu):
    n=N.sum();m=V.sum();s=len(p)
    q=np.nan_to_num(beta.ppf(.02/s,V,m-V+1),nan=0.)
    q=np.where(N>=2,np.minimum(q,N/n),0.)
    X=np.sqrt(q)[:,None]*B;U,sv,_=np.linalg.svd(X,full_matrices=False);d=(sv>1e-10*sv[0]).sum() if sv[0]>0 else 0;U=U[:,:d]
    K=np.sqrt(q)[:,None]*U
    means=np.divide(R,N,out=np.zeros_like(R,dtype=float),where=N>0)
    us=np.divide(R*R-N,N*(N-1),out=np.zeros_like(R,dtype=float),where=N>1)
    diag=(K*K).sum(1)
    T=np.sum((means@K)**2)+diag@(us-means*means)
    k=.97/.03;A=4*k/n;C=4*k*d/n**2;z=max(T,0.)
    mass=1-q.sum();return min(1.,z+A/2+np.sqrt(A*z+A*A/4+C)+mass),mass

def oracle(B,p,N,R,n):
    X=np.sqrt(p)[:,None]*B;U,s,_=np.linalg.svd(X,full_matrices=False);d=(s>1e-10*s[0]).sum();H=U[:,:d]/np.sqrt(p)[:,None]
    return min(1.,cantelli(ustat(H,N,R,n),n,1.,float(d),.05))

def make_circuit(k,scenario):
    B=triple_circuit(k).astype(float);z=np.array(sp.Matrix(B.astype(int)).T.nullspace()[0],dtype=float).ravel();z=z/-z[-1];A=np.sum(abs(z[:-1]));d=len(z)-1
    if scenario=='null':p=np.ones(d+1)/(d+1);mu=np.zeros(d+1)
    elif scenario=='misspecified_null':p=abs(z)/sum(abs(z));mu=np.sign(z)
    else:
        t=9/A**2;p=np.r_[(1-t)*abs(z[:-1])/A,t];mu=np.r_[np.sign(z[:-1]),0.]
    return basis(B),p,mu

def tree_population(seed,depth,correlated=False,k=12):
    rng=np.random.default_rng(seed)
    # discrete grid population, exact known law for scoring; training draws independent of audit.
    grid=np.stack([v.ravel() for v in np.meshgrid(*([np.linspace(.025,.975,20)]*3),indexing='ij')],axis=1)
    if correlated:
        # mixture of concentrated diagonal + uniform floor; high-leverage rare configurations.
        w=np.exp(-((grid[:,0]-grid[:,1])**2+(grid[:,1]-grid[:,2])**2)/.008)
        p=.97*w/w.sum()+.03/len(w)
    else:p=np.ones(len(grid))/len(grid)
    m=mean_function(grid);ix=rng.choice(len(grid),4096,p=p);y=m[ix]+rng.choice([-.1,.1],len(ix))
    model=lgb.train(dict(objective='regression',learning_rate=.1,max_depth=depth,num_leaves=2**depth,min_data_in_leaf=40,verbosity=-1,num_threads=1,seed=seed,deterministic=True,force_col_wise=True),lgb.Dataset(grid[ix],label=y),num_boost_round=k)
    leaf=model.predict(grid,pred_leaf=True,num_threads=1);f=model.predict(grid,num_threads=1)
    e,inv=np.unique(leaf,axis=0,return_inverse=True);w=np.bincount(inv,weights=p);M=1+np.max(abs(f))
    mu=np.bincount(inv,weights=p*(m-f)/M)/w
    B=np.concatenate([(e[:,j,None]==np.unique(e[:,j])[None,:]).astype(float) for j in range(k)],axis=1)
    return basis(B),w,mu

def run(name,B,p,mu,n,m,reps=100,pilot=4096):
    # independent binary residuals with trained incumbent's normalized conditional residual mean;
    # not actual continuous residual labels. Oracle scoring only sees p,mu.
    rng=np.random.default_rng(20261212+sum(map(ord,name))+n+m);q=true_gap(B,p,mu);s,d=B.shape
    rows=[];methods=['oracle','cellwise','full','clip1','clip2','clip4','adaptive']
    vals={k:[] for k in methods}
    for _ in range(reps):
        P=rng.multinomial(pilot,p);V=rng.multinomial(m,p);N=rng.multinomial(n,p);R=2*rng.binomial(N,(1+mu)/2)-N
        vals['oracle'].append((oracle(B,p,N,R,n),0.,False,d,0.,q,True))
        U,loss=cellwise(B,V,N,R,p,mu);vals['cellwise'].append((U,loss,False,d,np.nan,np.nan,np.nan))
        vals['full'].append(clipped(B,P,V,N,R,p,mu,'full',eta=.02,delta=.03,require_all=True))
        for cap in [1,2,4]:vals['clip'+str(cap)].append(clipped(B,P,V,N,R,p,mu,cap))
        # simultaneous four candidates, choose minimum; confidence allocations divide by 4.
        choices=[clipped(B,P,V,N,R,p,mu,c,eta=ETA/4,mass_eta=MASS/4,delta=DELTA/4,energy_eta=ENERGY/4,require_all=c=='full') for c in [1,2,4,'full']]
        vals['adaptive'].append(min(choices,key=lambda x:x[0]))
    for method,aa in vals.items():
        a=np.asarray(aa,dtype=float); ok=a[:,2]==0
        rows.append(dict(geometry=name,s=s,d=d,n=n,m=m,pilot=pilot,reps=reps,true_gap=q,method=method,median_U=np.median(a[:,0]),coverage=np.mean(a[:,0]+1e-9>=q),useful=np.mean(a[:,0]<=.25),fallback=np.mean(a[:,2]),median_loss=np.median(a[:,1]),median_actual_lost=np.nanmedian(a[:,4]) if np.any(np.isfinite(a[:,4])) else np.nan,median_weighted_gap=np.nanmedian(a[:,5]) if np.any(np.isfinite(a[:,5])) else np.nan,validated_sandwich_fail=np.sum(a[:,6]==0)))
    return rows

def main():
    setups=[]
    for k in [4,8]:
        for sc in ['null','misspecified_null','positive']:setups.append((f'triple{k}_{sc}',*make_circuit(k,sc)))
    for correlated in [False,True]:
        for depth in [2,3]:setups.append((f'tree_d{depth}_'+('corr' if correlated else 'uniform'),*tree_population(23,depth,correlated)))
    rows=[]
    for name,B,p,mu in setups:
        for n,m in [(4096,65536),(4096,262144),(16384,262144)]:
            rows.extend(run(name,B,p,mu,n,m,reps=100))
            print('done',name,n,m,file=sys.stderr)
    wr=csv.DictWriter(sys.stdout,fieldnames=rows[0].keys());wr.writeheader();wr.writerows(rows)
if __name__=='__main__':main()
