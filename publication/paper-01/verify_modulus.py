"""Public-theory exact replay: interpolation envelope and localized Hellinger bound.
Python 3, SymPy 1.14.0. No data or private manuscript required.
Finite regression tests, not proof or independent peer review.
"""
from itertools import combinations
from random import Random
from math import isqrt
import sympy as S

D=10**12

def sqrt_floor(x):
    x=S.Rational(x)
    return S.Rational(isqrt(int(x.p)*D*D//int(x.q)),D)

def law(rng,s):
    p=[rng.randrange(0,10) if rng.random()<.7 else 0 for _ in range(2*s)]
    if not sum(p):p[0]=1
    return [S.Rational(x,sum(p)) for x in p]

def check_projection(B,p,A):
    s,d=B.shape; w=[p[2*i]+p[2*i+1] for i in range(s)]; m=[p[2*i]-p[2*i+1] for i in range(s)]
    J=[i for i in range(s) if w[i]]; C=B[J,:]; K=C.rref()[1]; C=C[:,list(K)]
    W=S.diag(*[w[i] for i in J]); mu=S.Matrix([m[i]/w[i] for i in J]); c=C.T*W*mu
    if not K:return S.Integer(0),True
    beta=(C.T*W*C).inv()*c; q=(c.T*beta)[0]
    # Independently construct a bounded extension by full-basis averaging.
    num=S.zeros(d,1); den=S.Integer(0)
    for I in combinations(range(len(J)),len(K)):
        H=C[list(I),:]; det=H.det()
        if not det:continue
        basis=[J[i] for i in I]; span=B[basis,:]
        for j in range(s):
            if len(basis)==d:break
            if j not in basis and B[basis+[j],:].rank()>len(basis):basis.append(j)
        coeff=B[basis,:].inv()*S.Matrix([mu[i] for i in I]+[0]*(d-len(I)))
        weight=det**2*S.prod(w[J[i]] for i in I); num+=weight*coeff;den+=weight
    v=B*(num/den); assert max(map(abs,v))<=A
    assert v[J,:]==C*beta and (B.T*S.Matrix([m[i]-w[i]*v[i] for i in range(s)]))==S.zeros(d,1)
    assert 0<=q<=1
    return q,len(K)<d

def main():
    rng=Random(20261212); cases=singular=0
    for j in range(100):
        d=rng.randrange(2,5);s=d+3
        B=S.eye(d).col_join(S.Matrix([[rng.randrange(-2,3) for _ in range(d)] for _ in range(s-d)]))
        A=max(sum(abs(x) for x in B.row(e)*B[list(I),:].inv()) for I in combinations(range(s),d) if B[list(I),:].det() for e in range(s))
        for _ in range(2):
            p=law(rng,s);q=law(rng,s)
            a,sa=check_projection(B,p,A); b,sb=check_projection(B,q,A); singular+=sa+sb
            # Lower bound h^2 = 2 - 2 sum sqrt(p_i q_i), via upper-rounded affinity.
            h2=max(S.Integer(0),2-2*sum(sqrt_floor(x*y)+S.Rational(1,D) for x,y in zip(p,q)))
            h=sqrt_floor(h2)
            for lo,hi in [(a,b),(b,a)]:
                rhs=(sqrt_floor(lo)+2*h)*sqrt_floor(hi)+A*h*(sqrt_floor(lo)+h)
                assert hi<=rhs, (B,p,q,lo,hi,rhs)
            cases+=1
    print(f'{cases} exact law-pair checks in both directions; {2*cases} projection checks ({singular} singular supports); all passed')
if __name__=='__main__':main()
