"""Targeted regression tests of the already-public localized Hellinger inequality.
Uses exact rational circuit gap formulas and conservative square-root rounding.
Run with Python 3; no third-party dependencies. Not a proof.
"""
from fractions import Fraction as F
from math import isqrt

D=10**16

def root(x):
    return F(isqrt(x.numerator*D*D//x.denominator),D)

def h_lower(p,q):
    # The two conditional cell laws are identical; only the mixing mass differs.
    affinity_upper=root(p*q)+root((1-p)*(1-q))+F(2,D)
    return root(max(F(0),2-2*affinity_upper))

def gap(A,p,star):
    if star==0:return (1-p)**2/(1-p+A*A*p)
    return 1-F((A+1)**2)/(F(A*A)/(1-p)+1/p)

def main():
    count=useful=amplified=mut1=mut2=0
    for k in range(2,10):
        A=5*2**(k-1)-3
        for star in (0,-1):
            center=F(4,A*A) if star==0 else F(1,A+1)
            rates=[center*F(j,20) for j in (1,2,5,10,15,19,20,21,25,30,40) if center*F(j,20)<1]
            for p in rates:
                for q in rates:
                    if p==q:continue
                    a,b=gap(A,p,star),gap(A,q,star)
                    h=h_lower(p,q); sa,sb=root(a),root(b)
                    base=(sa+2*h)*sb
                    rhs=base+A*h*(sa+h)
                    assert b<=rhs,(A,p,q,star,a,b,rhs)
                    count+=1
                    if rhs<1:
                        useful+=1; amplified+=int(A>1)
                        mut1+=int(b>base+A*h*sa) # remove quadratic term
                        mut2+=int(b>base+A*h*h) # remove mixed term
    assert useful>0 and amplified>0 and mut1>0 and mut2>0
    print(f'{count} directed checks; {useful} nonvacuous (RHS < 1), all with A > 1; all passed')
    print(f'mutation failures among nonvacuous cases: remove A*h^2: {mut1}; remove A*h*sqrt(a): {mut2}')
if __name__=='__main__':main()
