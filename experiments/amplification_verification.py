"""Synthetic checks for interpolation amplification and three-partition circuits.
Python 3; numpy, sympy. Run: python amplification_verification.py
"""
import itertools
import numpy as np
import sympy as sp


def triple_circuit(k):
    """Rows: baseline, seed, u_i, v_i,w_i, then closing edge."""
    assert k >= 2
    triples = [(0,0,0),(1,0,0)]
    triples += [(i,0,i) for i in range(1,k+1)]
    for i in range(1,k):
        triples += [(0,i,i),(i,i,i+1)]
    triples += [(k,0,0)]
    B = np.zeros((len(triples),3*k+2),dtype=int)
    for j,(a,b,c) in enumerate(triples):
        B[j,[a,k+1+b,2*k+1+c]]=1
    return B


def formula(A,p):
    return (1-p)**2/(1-p+p*A*A)


def exact_circuits():
    print('k,rank,A,pi0,small_gap,large_gap,TV_lower_n')
    for k in [2,3,4,6,8,12,16,24]:
        B=sp.Matrix(triple_circuit(k)); Z=B.T.nullspace()
        assert len(Z)==1 and Z[0][-1]!=0
        a=-Z[0][:-1,0]/Z[0][-1]
        A=sum(abs(x) for x in a)
        assert len(a)==3*k and all(x!=0 for x in a)
        assert A==5*2**(k-1)-3
        p0=9/float(A)**2; p1=float(A)**-4
        N=np.log(10)/-np.log1p(-abs(p0-p1))
        # Exact interpolation and projection values in the 1-cycle weighted space.
        A2=A*A; p=sp.Rational(9,A2)
        w=[(1-p)*abs(x)/A for x in a]+[p]
        mu=[sp.sign(x) for x in a]+[0]
        z=list(a)+[-1]
        value=sum(wi*mi**2 for wi,mi in zip(w,mu))-sum(zi*mi for zi,mi in zip(z,mu))**2/sum(zi**2/wi for zi,wi in zip(z,w))
        assert sp.cancel(value-(1-p)**2/(1-p+p*A2))==0
        print(f'{k},{3*k},{A},{p0:.9g},{formula(float(A),p0):.9g},{formula(float(A),p1):.9g},{N:.9g}')


def finite_checks():
    rng=np.random.default_rng(20261211)
    maxerr=0.; maxratio=0.; maxviol=0.; n=0
    for _ in range(300):
        s,d=7,3
        B=rng.integers(-2,3,(s,d)).astype(float)
        if np.linalg.matrix_rank(B)<d: continue
        basis=[]
        A=1.
        for ix in itertools.combinations(range(s),d):
            C=B[list(ix)]; det=np.linalg.det(C)
            if abs(det)<1e-8:continue
            basis.append((ix,C,det))
            A=max(A,np.max(np.sum(abs(B@np.linalg.inv(C)),axis=1)))
        mu=rng.uniform(-1,1,s); w=rng.dirichlet(np.full(s,.35))
        sol=np.linalg.lstsq(np.sqrt(w)[:,None]*B,np.sqrt(w)*mu,rcond=None)[0]
        vals=[]; weights=[]
        for ix,C,det in basis:
            vals.append(np.linalg.solve(C,mu[list(ix)]));weights.append(det**2*np.prod(w[list(ix)]))
        pred=B@sol; v2=B@np.average(vals,axis=0,weights=weights)
        maxerr=max(maxerr,np.max(abs(pred-v2)));maxratio=max(maxratio,np.max(abs(pred))/A)
        # binary distributions and localized Hellinger modulus
        P=rng.dirichlet(np.full(2*s,.5)).reshape(s,2)
        Q=rng.dirichlet(np.full(2*s,.5)).reshape(s,2)
        def gap(P):
            w=P.sum(axis=1); mu=(P[:,0]-P[:,1])/w
            X=np.sqrt(w)[:,None]*B; v=X@np.linalg.lstsq(X,np.sqrt(w)*mu,rcond=None)[0]
            return np.dot(v,v)
        a,q=gap(P),gap(Q); h=np.linalg.norm(np.sqrt(P)-np.sqrt(Q)); x,y=np.sqrt(q),np.sqrt(a)
        maxviol=max(maxviol,q-(y+2*h)*x-A*h*(y+h));n+=1
    assert maxerr<1e-7 and maxratio<=1+1e-8 and maxviol<=1e-8
    print('finite_checks',n,'max basis averaging error',maxerr,'max observed amplification/bound',maxratio,'max modulus violation',maxviol)


if __name__=='__main__':
    exact_circuits();finite_checks()
