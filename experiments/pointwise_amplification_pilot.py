"""Synthetic finite-sample upper-certificate pilot. Python 3, NumPy, SymPy.
Run: OPENBLAS_NUM_THREADS=1 python pointwise_amplification_pilot.py > pointwise_amplification_pilot.csv
Requires amplification_verification.py in the same directory.
No external data; exploratory design, not a confirmatory coverage experiment.
"""
import csv, sys
import numpy as np
import sympy as sp
from amplification_verification import triple_circuit

def direct(T,A,n,delta=.05):
    x=np.sqrt(2*np.log(2/delta)/n); z=np.sqrt(np.maximum(T,0)); b=z+x
    return np.minimum(1,((b+np.sqrt(b*b+4*A*x*(z+x/3)))/2)**2)

def gain_bernstein(T,A,n,delta=.05):
    x=np.sqrt(2*np.log(1/delta)/n); b=(A+2)*x; c=np.maximum(T,0)+(A+1)**2*x*x/6
    return np.minimum(1,((b+np.sqrt(b*b+4*c))/2)**2)

def known_bound(T,d,n,delta=.05):
    k=(1-delta)/delta; a=4*k/n; b=2*k*d/(n*(n-1)); z=np.maximum(T,0)
    return np.minimum(1,z+a/2+np.sqrt(a*z+a*a/4+b))

def gap(w,mu,z):
    return np.dot(w,mu*mu)-np.dot(z,mu)**2/np.dot(z*z,1/w)

def run(z,geometry,n,scenario,reps=2000):
    z=np.asarray(z,dtype=float); s=len(z); d=s-1
    A=(np.sum(abs(z))/np.min(abs(z)))-1
    assert abs(A-np.sum(abs(z[:-1])))<1e-9
    if scenario=='conditional_null':
        w=np.full(s,1/s); mu=np.zeros(s)
    elif scenario=='misspecified_null':
        w=abs(z)/np.sum(abs(z)); mu=np.sign(z)
    else:
        p=9/A**2; w=np.r_[(1-p)*abs(z[:-1])/A,p]; mu=np.r_[np.sign(z[:-1]),0.]
    true=max(0,gap(w,mu,z));rng=np.random.default_rng(20261212+int(A)+n+{'conditional_null':1,'misspecified_null':2,'tolerant_positive':3}[scenario]*100000)
    N=rng.multinomial(n,w,size=reps)
    R=2*rng.binomial(N,(1+mu)/2)-N
    # Deterministic +/-1 in misspecified null, binary zero-mean rare edge for positive case.
    means=np.divide(R,N,out=np.zeros_like(R,dtype=float),where=N>0)
    base=(N*means**2).sum(axis=1)/n
    invN=np.divide(n,N,out=np.zeros_like(R,dtype=float),where=N>0)
    denom=(invN*z*z).sum(axis=1)
    correction=np.divide((means@z)**2,denom,out=np.zeros(reps),where=(N>0).all(axis=1))
    T=np.maximum(0,base-correction)
    den=np.sum(z*z/w); v=z/w
    Ustat=((R**2/w).sum(axis=1)-(R@v)**2/den-(N*(1/w-v*v/den)).sum(axis=1))/(n*(n-1))
    methods={'pointwise':direct(T,A,n),'gain_bernstein':gain_bernstein(T,A,n),'known_geometry':known_bound(Ustat,d,n)}
    out=[]
    for method,U in methods.items():
        out.append(dict(geometry=geometry,d=d,A=A,n=n,scenario=scenario,reps=reps,true_gap=true,mean_empirical_gap=T.mean(),method=method,median_U=np.median(U),coverage=(U+1e-12>=true).mean(),prob_U_le_025=(U<=.25).mean(),vacuous=(U>=1-1e-12).mean()))
    return out

def main():
    rows=[]
    for geometry,z in [('cycle63',np.r_[np.ones(63),-1]),('triple4',np.r_[-np.array(sp.Matrix(triple_circuit(4)).T.nullspace()[0][:-1,0],dtype=float).ravel(),-1]),('triple8',np.r_[-np.array(sp.Matrix(triple_circuit(8)).T.nullspace()[0][:-1,0],dtype=float).ravel(),-1])]:
        for n in [4096,16384,65536]:
            for scenario in ['conditional_null','misspecified_null','tolerant_positive']:
                rows.extend(run(z,geometry,n,scenario))
    wr=csv.DictWriter(sys.stdout,fieldnames=rows[0].keys());wr.writeheader();wr.writerows(rows)

if __name__=='__main__':main()
