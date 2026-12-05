"""Small independent NumPy reference for compositional polynomial certificates.
Exact-arithmetic identities evaluated in float64, not interval certification.
Run directly to test arbitrary (not necessarily nested) prunings and penalty bounds.
"""
from functools import lru_cache
import numpy as np


def maximize(c):
    roots=np.roots([4*c[4],3*c[3],2*c[2],c[1]])
    z=[-1.,1.]+[float(v.real) for v in roots if abs(v.imag)<1e-9 and -1<=v.real<=1]
    return max(np.polynomial.polynomial.polyval(v,c) for v in z)


def coefficients(y,f,c):
    d=f*f-2*y*f
    return np.array([np.sum(d+c*d*d),np.sum(2*y+4*c*d*y),-len(y)+c*np.sum(4*y*y-2*d),-4*c*y.sum(),c*len(y)])


class Cache:
    def __init__(self,children,cell,y,values,t,penalties):
        self.children=tuple(children);self.cell=cell;self.y=y;self.values=values
        self.c=(-np.log1p(-4*t)-4*t)/(16*t);self.lam=np.asarray(penalties);self.n=len(y)
        @lru_cache(None)
        def region(i):
            if self.children[i] is None:return (i,)
            a,b=self.children[i];return region(a)+region(b)
        self.region=region
        self.mask=[np.isin(cell,region(i)) for i in range(len(children))]
        self.memo={}

    def join(self,i,co,left=None,right=None):
        p=maximize(co)/self.n
        v=np.full(len(self.lam),p);size=np.zeros(len(self.lam),int)
        if left is not None:
            w=left[1]+right[1]-self.lam;split=w>v
            v=np.where(split,w,v);size=np.where(split,left[2]+right[2]+1,size)
        return co,v,size

    def homogeneous(self,i,value):
        co=coefficients(self.y[self.mask[i]],value,self.c)
        if self.children[i] is None:return self.join(i,co)
        a,b=self.children[i]
        return self.join(i,co,self.homogeneous(a,value),self.homogeneous(b,value))

    def evaluate(self,S,i=0):
        if i not in S:
            if i not in self.memo:self.memo[i]=self.homogeneous(i,self.values[i])
            return self.memo[i]
        a,b=self.children[i];l=self.evaluate(S,a);r=self.evaluate(S,b)
        return self.join(i,l[0]+r[0],l,r)

    def direct(self,S):
        f=np.empty(self.n)
        def assign(i):
            if i not in S:f[self.mask[i]]=self.values[i]
            else:
                a,b=self.children[i];assign(a);assign(b)
        assign(0)
        def solve(i):
            ix=self.mask[i];co=coefficients(self.y[ix],f[ix],self.c)
            if self.children[i] is None:return self.join(i,co)
            a,b=self.children[i];return self.join(i,co,solve(a),solve(b))
        return solve(0),f

    def bounds(self,state,K):
        _,v,s=state
        return max((v+self.lam*s)[s<=K],default=-np.inf),np.min(v+self.lam*K)


def prunings(children,i=0):
    if children[i] is None:return (frozenset(),)
    a,b=children[i]
    return (frozenset(),)+tuple(l|r|{i} for l in prunings(children,a) for r in prunings(children,b))


def leaves(children,S,i=0):
    if i not in S:return [i]
    a,b=children[i];return leaves(children,S,a)+leaves(children,S,b)


def main():
    rng=np.random.default_rng(7206);maxerr=0.;minslack=np.inf;checks=0
    for _ in range(80):
        children=[None];terminal=[0]
        for j in range(int(rng.integers(2,11))):
            i=int(rng.choice(terminal));terminal.remove(i);a=len(children);children[i]=(a,a+1);children += [None,None];terminal += [a,a+1]
        n=60;y=rng.uniform(-1,1,n);cell=rng.choice(terminal,n);u=rng.uniform(-1,1,len(children));t=.05;lam=[0.,.001,.01,.04,.1,1.]
        C=Cache(children,cell,y,u,t,lam);family=prunings(children);K=int(rng.integers(0,len(terminal)))
        for j in rng.integers(len(family),size=8):
            S=family[j];state=C.evaluate(S);direct,f=C.direct(S);error=np.max(abs(state[1]-direct[1]));maxerr=max(maxerr,error);assert error<1e-10
            p=np.array([maximize(coefficients(y[ix],f[ix],C.c))/n for ix in C.mask])
            exact=max(sum(p[i] for i in leaves(children,T)) for T in family if len(T)<=K)
            lo,hi=C.bounds(state,K);minslack=min(minslack,exact-lo,hi-exact);assert lo<=exact+1e-10 and exact<=hi+1e-10;checks+=1
    print(checks,'arbitrary-pruning cases; max memo/direct error',maxerr,'min bound slack',minslack)


if __name__=='__main__':main()
