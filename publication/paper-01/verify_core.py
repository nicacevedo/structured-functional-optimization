"""Independent exact arithmetic replay of the already public three-partition construction.
No learned model, no private data. This checks algebra, not the statistical proof.
"""
import sympy as s
from fractions import Fraction as F

def design(j):
    cells=[(0,0,0),(1,0,0)]+[(i,0,i) for i in range(1,j+1)]+[(0,i,i) for i in range(1,j)]+[(i,i,i+1) for i in range(1,j)]
    cols=[(0,i) for i in range(1,j+1)]+[(1,i) for i in range(1,j)]+[(2,i) for i in range(1,j+1)]
    def row(e):return [1]+[int(e[k]==i) for k,i in cols]
    return s.Matrix([row(e) for e in cells]),s.Matrix([row((j,0,0))])

def main():
    pairs=0
    for j in range(2,17):
        B,z=design(j)
        assert B.shape==(3*j,3*j)
        a=B.T.inv()*z.T
        assert B.T*a==z.T and all(x!=0 for x in a)
        A=int(sum(abs(x) for x in a));assert A==5*2**(j-1)-3
        ordinary=[F(abs(int(x)),A) for x in a]
        for p in [F(1,A**4),F(1,A+1),F(4,A*A),F(1,2)]:
            mass=[(1-p)*x for x in ordinary]+[p]
            for rstar in [0,-1]:
                mu=[1 if x>0 else -1 for x in a]+[rstar]
                z0=[int(x) for x in a]+[-1]
                direct=sum(w*m*m for w,m in zip(mass,mu))-sum(x*m for x,m in zip(z0,mu))**2/sum(F(x*x)/w for x,w in zip(z0,mass))
                expected=(1-p)**2/(1-p+A*A*p) if rstar==0 else 1-F((A+1)**2)/(F(A*A)/(1-p)+1/p)
                assert direct==expected and 0<=direct<=1
                if p==F(1,A+1) and rstar==-1:assert direct==0
                if p==F(1,A**4) and rstar==0:assert direct>F(1,2)
                if p==F(4,A*A) and rstar==0:assert direct<=F(1,4)
                pairs+=1
    print('15 independently solved exact incidence matrices; 120 exact weighted defect comparisons; all passed')
if __name__=='__main__':main()
