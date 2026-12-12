"""Integer gcd normalization and verified exact lattice-basis proposal.
No statistical labels involved. Original reference unchanged."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from numerical_stress import *

def repair(B,q):
    ix=q>0;piv=exact_columns(B[ix]);X=B[:,piv];
    # Exact gcd normalization preserves real column span.
    g=np.array([math.gcd(*map(int,X[:,j])) for j in range(X.shape[1])],dtype=np.int64);g=np.maximum(1,g);X=X//g
    if X.shape[1]==0:return X,'gcd'
    try:
        # LLL on the observed positive-weight independent columns as row vectors.
        # The integer transform is checked algebraically; positive Gram verification
        # downstream ensures full rank. No need to trust a floating condition number.
        reduced,T=sp.Matrix(X[ix].T.tolist()).lll_transform();assert T*sp.Matrix(X[ix].T.tolist())==reduced
        full=sp.Matrix(X.tolist())*T.T;v=np.array(full.tolist(),object)
        if max(abs(z) for z in v.flat)>=2**62:return X,'gcd'
        return v.astype(np.int64),'gcd_lll'
    except (ArithmeticError,ValueError,AssertionError,sp.polys.matrices.exceptions.DMError):return X,'gcd'

def main():
    rng=np.random.default_rng(98213);rec=[];Q=1<<24
    for scenario in ('ordinary','scaled','near_dependent','rare','fault_injected'):
        for rep in range(60):
            s=8;d=4;B=rng.integers(-2,3,size=(s,d),dtype=np.int64);B[:,0]=1
            if scenario=='scaled':B=B*np.array([1,10**3,10**6,10**9],dtype=np.int64)
            if scenario=='near_dependent':B[:,3]=10**9*B[:,1]+B[:,3]
            B=np.c_[B,B[:,0]+B[:,1],B[:,2]];p=rng.dirichlet(np.ones(s));a=np.maximum(1,(p*Q*.8).astype(int));q=np.maximum(1,(a*.9).astype(int))
            if scenario=='rare':q[0]=1;q[1]=2
            q=np.minimum(q,a);r=rng.uniform(-1,1,s);E=exact_K(B,a,q,Q)
            for mode in ['original','repaired']:
                t=time.perf_counter();X=B;kind='none'
                if mode=='repaired':X,kind=repair(B,q)
                K,den,infl,state=safe_block(X,a,q,Q,scenario=='fault_injected');secs=time.perf_counter()-t
                A=sp.Matrix(K.tolist())/den;cap=sp.diag(*map(int,a))*sp.Rational(infl.numerator,infl.denominator)/Q
                assert psd(A-E) and psd(cap-A) and psd(A)
                rec.append(dict(scenario=scenario,rep=rep,method=mode,repair=kind,state=state,inflation=float(infl),excess_gap=float(r@np.array(A-E,float)@r),seconds=secs))
    pd.DataFrame(rec).to_csv(OUT/'numerical_repair_stress.csv',index=False)
    print(pd.DataFrame(rec).groupby(['scenario','method']).agg({'state':lambda x:(x=='verified').sum(),'excess_gap':'median','seconds':'median'}))
if __name__=='__main__':main()
