"""Adverse amplified circuits; exact leaf-kernel and conditional moment checks."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import itertools
from numerical_stress import *
from deployment_benchmark import pooled,refinement
from verified_pooled import leaf_kernel

def circuit(k):
    rows=[(0,0,0),(1,0,0)]+[(i,0,i) for i in range(1,k+1)]
    for i in range(1,k):rows +=[(0,i,i),(i,i,i+1)]
    rows +=[(k,0,0)];J=np.array(rows,np.int64);B=np.concatenate([(J[:,j,None]==np.unique(J[:,j])[None,:]).astype(np.int64) for j in range(3)],axis=1);return J,B

def main():
    rng=np.random.default_rng(281111);rec=[];Q=1<<24
    for rep in range(100):
        J=rng.integers(0,4,size=(8,5));B=np.concatenate([(J[:,j,None]==np.unique(J[:,j])[None,:]).astype(np.int64) for j in range(5)],axis=1);G=leaf_kernel(J);assert np.array_equal(G,B@B.T)
        a=np.full(len(B),Q//len(B),np.int64);q=a//2;E=exact_K(B,a,q,Q);assert E==exact_K(G,a,q,Q)
        K,den,infl,state=safe_block(G,a,q,Q);A=sp.Matrix(K.tolist())/den;assert psd(A-E)
    print('100 exact leaf-kernel span and projection checks')
    # Exact estimator expectation for small independent binary conditional distributions.
    max_states=0
    for rep in range(100):
        N=np.array([2,3,2]);B=rng.integers(-2,3,size=(3,2));a=np.array([100,200,250]);q=a//2;K,den,infl,state=safe_block(B,a,q,600);A=sp.Matrix(K.tolist())/den;probs=[F(int(x),10) for x in rng.integers(1,10,3)];mu=sp.Matrix([sp.Rational(2*p.numerator-p.denominator,p.denominator) for p in probs]);J=F((mu.T*A*mu)[0]);et=F(0);var=F(0);states=0
        for counts in itertools.product(*[range(int(x)+1) for x in N]):
            pr=F(1);R=np.array([2*c-int(n) for c,n in zip(counts,N)]);R2=N.copy()
            for c,n,p in zip(counts,N,probs):pr*=math.comb(int(n),c)*p**c*(1-p)**(int(n)-c)
            t,v,be,cap2=block_stats(K,den,N,R,R2,1,a,600,infl);et+=pr*t;var+=pr*(t-J)**2;states+=1
        assert et==J and var<=4*be*J+4*sum(F(int(K[i,j])**2,den*den*int(N[i])*int(N[j])) for i in range(3) for j in range(3));max_states+=states
    print('100 exact conditional moment checks',max_states,'states')
    for k in [4,8]:
        J,B=circuit(k);z=np.asarray(sp.Matrix(B.tolist()).T.nullspace()[0],float).ravel();z=z/-z[-1];A=np.sum(abs(z[:-1]));s=len(z)
        for scenario in ['conditional_null','comparator_null','tolerant','large']:
            if scenario=='conditional_null':p=np.ones(s)/s;mu=np.zeros(s)
            elif scenario=='comparator_null':p=abs(z)/sum(abs(z));mu=np.sign(z)
            else:
                pi=(9 if scenario=='tolerant' else .5)/A**2;p=np.r_[(1-pi)*abs(z[:-1])/A,pi];mu=np.r_[np.sign(z[:-1]),0.]
            gap=max(0.,p@(mu*mu)-(z@mu)**2/np.sum(z*z/p));print(k,scenario,gap,flush=True)
            for n,m in [(1024,0),(16384,65536)]:
                for rep in range(100):
                    N=rng.multinomial(n,p);V=rng.multinomial(m,p);R=2*rng.binomial(N,(1+mu)/2)-N;ix=N+V>0
                    U,diag=certified(J[ix],N[ix],V[ix],R[ix],N[ix],RS=1,rounding=F(0),leaf_tuples=True);f=pooled(B[ix],N[ix],V[ix],R[ix],N[ix],singleton=True)[0];ref=refinement(N[ix],R[ix],N[ix]);
                    for method,val in [('verified',float(U)),('float_pooled',f),('refinement',ref)]:rec.append(dict(k=k,scenario=scenario,n=n,m=m,rep=rep,method=method,U=val,true_gap=gap,covered=val+1e-10>=gap,useful05=val<=.05,incorrect05=gap>.05 and val<=.05))
            pd.DataFrame(rec).to_csv(OUT/'adverse_verified_raw.csv',index=False)
if __name__=='__main__':main()
