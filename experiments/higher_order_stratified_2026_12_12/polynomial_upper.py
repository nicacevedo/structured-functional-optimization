"""Exact finite-count checks for direct-sum rare-rate power moment estimator."""
from fractions import Fraction as F
from math import factorial,comb,prod
import csv
from pathlib import Path
OUT=Path(__file__).parent

def comps(n,k):
 if k==1:yield (n,);return
 for j in range(n+1):
  for x in comps(n-j,k-1):yield (j,)+x

def main():
 rows=[]
 for k in [2,3,4]:
  for t in [F(1,10),F(1,3)]:
   for n in [4,6,8]:
    x=[F(i+1,k) for i in range(k)];p=[t*z/k for z in x];p+=[1-sum(p)];counts=list(comps(n,k+1));pr=[F(factorial(n),prod(factorial(a) for a in c))*prod(b**a for b,a in zip(p,c)) for c in counts];assert sum(pr)==1
    for j in [1,2,3,4]:
     truth=sum(z**j for z in x)/k
     vals=[F(k**(j-1),comb(n,j))*sum(comb(a,j) for a in c[:-1])/t**j for c in counts]
     assert sum(v*w for v,w in zip(vals,pr))==truth
     var=sum((v-truth)**2*w for v,w in zip(vals,pr));vformula=bound=F(0)
     for l in range(1,j+1):
      prob=F(comb(j,l)*comb(n-j,j-l),comb(n,j));cross=F(k**(l-1),k)*sum(z**(2*j-l) for z in x)/t**l
      vformula+=prob*(cross-truth**2);bound+=prob*F(k**(l-1),1)/t**l
     assert var==vformula and var<=bound
     rows.append(dict(k=k,t=float(t),n=n,degree=j,count_vectors=len(counts),truth=float(truth),variance=float(var),bound=float(bound)))
 with open(OUT/'polynomial_upper_checks.csv','w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 print(len(rows),'exact expectation/variance checks;',sum(r['count_vectors'] for r in rows),'enumerated count-vector evaluations')
if __name__=='__main__':main()
