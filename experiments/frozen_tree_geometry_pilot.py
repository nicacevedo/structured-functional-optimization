"""Exploratory LightGBM geometry on synthetic uniform 3D population.
Exact rectangular integration (up to floating point); random basis search is only a lower-bound diagnostic.
Python 3, numpy, scipy, lightgbm. Run: OPENBLAS_NUM_THREADS=1 python frozen_tree_geometry_pilot.py
"""
import numpy as np
from scipy.linalg import qr, solve_triangular
import lightgbm as lgb
import csv, sys

def mean_function(X):
    return .4*np.sin(2*np.pi*X[:,0])+.3*(2*X[:,1]-1)*(2*X[:,2]-1)+.2*(2*X[:,2]-1)

def thresholds(tree, cuts):
    if 'split_index' not in tree:return
    assert tree['decision_type']=='<='
    cuts[tree['split_feature']].add(float(tree['threshold']))
    thresholds(tree['left_child'],cuts);thresholds(tree['right_child'],cuts)

def geometry(model,k,seed,depth):
    info=model.dump_model()['tree_info'][:k]
    cuts=[{0.,1.} for _ in range(3)]
    for t in info:thresholds(t['tree_structure'],cuts)
    edges=[np.array(sorted(x for x in c if 0<=x<=1)) for c in cuts]
    lo=np.stack([a.ravel() for a in np.meshgrid(*(e[:-1] for e in edges),indexing='ij')],axis=1)
    hi=np.stack([a.ravel() for a in np.meshgrid(*(e[1:] for e in edges),indexing='ij')],axis=1)
    w=np.prod(hi-lo,axis=1); X=(lo+hi)/2
    good=w>0;w=w[good];X=X[good];lo=lo[good];hi=hi[good]
    # Exact conditional mean on elementary rectangles for the specified population.
    sin_mean=(np.cos(2*np.pi*lo[:,0])-np.cos(2*np.pi*hi[:,0]))/(2*np.pi*(hi[:,0]-lo[:,0]))
    m=.4*sin_mean+.3*(2*X[:,1]-1)*(2*X[:,2]-1)+.2*(2*X[:,2]-1)
    leaf=model.predict(X,pred_leaf=True,num_iteration=k,num_threads=1)
    f=model.predict(X,num_iteration=k,num_threads=1)
    e,inv=np.unique(leaf,axis=0,return_inverse=True);s=len(e)
    p=np.bincount(inv,weights=w,minlength=s);mu=np.bincount(inv,weights=w*(m-f),minlength=s)/p
    assert abs(p.sum()-1)<1e-10
    B=np.concatenate([(e[:,j,None]==np.unique(e[:,j])[None,:]).astype(float) for j in range(k)],axis=1)
    _,R,col=qr(B,mode='economic',pivoting=True);d=int(np.sum(abs(np.diag(R))>1e-9));D=B[:,col[:d]]
    Z=np.sqrt(p)[:,None]*D;U,S,V=np.linalg.svd(Z,full_matrices=False)
    assert S[-1]>1e-12*S[0]
    fit=(U@(U.T@(np.sqrt(p)*mu)))/np.sqrt(p)
    lev=np.sum(U*U,axis=1)/p
    # Try random row-weighted QR choices, not a certified global maximum.
    rng=np.random.default_rng(10000+seed+depth*100+k);A=1.;min_sv=1.
    for it in range(48):
        wt=np.ones(s) if it==0 else np.exp(rng.uniform(-6,6,s))
        _,_,ix=qr((D*wt[:,None]).T,mode='economic',pivoting=True)
        C=D[ix[:d]]; singular=np.linalg.svd(C,compute_uv=False)
        if singular[-1]<1e-10*singular[0]:continue
        a=np.linalg.solve(C.T,D.T).T
        if np.max(abs(a@C-D))>1e-7:continue
        A=max(A,np.max(np.sum(abs(a),axis=1)))
        min_sv=min(min_sv,singular[-1])
    M=1+np.max(abs(f))
    return dict(seed=seed,depth=depth,k=k,grid=len(X),s=s,d=d,min_cell=p.min(),max_leverage=lev.max(),max_fit_over_M=np.max(abs(fit))/M,max_fit_over_mean=np.max(abs(fit))/max(np.max(abs(mu)),1e-15),gap=np.dot(p,fit**2),basis_A_lower=A,weighted_condition=S[0]/S[-1])

def main():
    rows=[]
    for seed in [11,23,47]:
        rng=np.random.default_rng(seed);X=rng.random((4096,3)); y=mean_function(X)+rng.choice([-.1,.1],len(X))
        for depth in [2,3]:
            model=lgb.train(dict(objective='regression',learning_rate=.1,max_depth=depth,num_leaves=2**depth,min_data_in_leaf=40,verbosity=-1,num_threads=1,seed=seed,deterministic=True,force_col_wise=True),lgb.Dataset(X,label=y),num_boost_round=12)
            for k in [2,3,5,12]:rows.append(geometry(model,k,seed,depth))
    wr=csv.DictWriter(sys.stdout,fieldnames=rows[0].keys());wr.writeheader();wr.writerows(rows)
if __name__=='__main__':main()
