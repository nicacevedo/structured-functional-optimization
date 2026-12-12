"""Exact integer column selection on observed rows. No global support needed.
Float64 weighted projection remains non-validated, exact pivots avoid rank truncation.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd,time,sympy as sp
from sympy.polys.matrices import DomainMatrix
from scipy.linalg import qr
from consistency_benchmark import cases
from occupancy_joint import lower

def exact_columns(B):
    X=np.rint(B).astype(np.int64);assert np.array_equal(X,B)
    mat=DomainMatrix.from_Matrix(sp.Matrix(X.tolist()))
    _,_,piv=mat.rref_den();return np.array(piv,dtype=int)

def main():
    rows=[];rng=np.random.default_rng(17813)
    for case,B,p,mu,_ in [x for x in cases('tree') if 'cancellation_null' in x[0]]:
        for n in (512,4096,16384):
            for rep in range(10):
                N=rng.multinomial(n,p);q=np.minimum(N/n,lower(N));ix=q>0;B0=B[ix];w=q[ix];z=mu[ix]*np.sqrt(w);raw=np.concatenate([B0,B0,B0[:,:min(5,B0.shape[1])]],axis=1)
                start=time.perf_counter();cols=exact_columns(raw);elapsed=time.perf_counter()-start
                H,_=qr(np.sqrt(w)[:,None]*raw[:,cols],mode='economic');Hbad,_=qr(np.sqrt(w)[:,None]*raw,mode='economic')
                g=np.sum((z@H)**2);g_bad=np.sum((z@Hbad)**2);D=np.sqrt(w)[:,None]*raw;gp=np.linalg.norm(D@np.linalg.lstsq(D,z,rcond=1e-12)[0])**2
                assert abs(g-gp)<1e-9 and g_bad+1e-9>=g
                rows.append(dict(case=case,n=n,rep=rep,observed_rows=len(w),raw_cols=raw.shape[1],exact_rank=len(cols),enlarged_rank=Hbad.shape[1],exact_gap=g,qr_enlarged_gap=g_bad,svd_gap=gp,exact_pivot_seconds=elapsed))
    pd.DataFrame(rows).to_csv('/mnt/data/observed_exact_basis.csv',index=False)
if __name__=='__main__':main()
