"""Exact moment-matched rare-circuit mixtures. All checks use rational arithmetic."""
from fractions import Fraction as F
from math import prod,comb
from pathlib import Path
import csv
OUT=Path(__file__).parent

def mixtures(order,R):
    x=[0]+[R**j for j in range(order+1)]
    w=[F(1,prod(v-z for z in x if z!=v)) for v in x]
    groups=[[ (v,abs(z)) for i,(v,z) in enumerate(zip(x,w)) if i%2==j] for j in [0,1]]
    groups=[[(v,z/sum(a for _,a in g)) for v,z in g] for g in groups]
    for l in range(order+1):assert sum(z*v**l for v,z in groups[0])==sum(z*v**l for v,z in groups[1])
    assert groups[0][0][1]>F(7,8)
    return groups

def main():
 rows=[]
 for order in [1,2,3,4,5,6]:
  for R in [16,32]:
   alt,base=mixtures(order,R)
   for A in [637,10237,41943037]:
    for a in [F(1,100),F(1,20),F(1,4)]:
     scale=1/(a*A*A);pL=F(1,A**4)
     if pL+scale*R**order>=1:continue
     altp=[(pL+scale*x,w) for x,w in alt];basep=[(pL+scale*x,w) for x,w in base]
     gap=lambda p:(1-p)**2/(1-p+p*A*A)
     assert max(gap(p) for p,_ in basep)<=a and gap(pL)>F(9,10)
     assert all(sum(w*p**j for p,w in altp)==sum(w*p**j for p,w in basep) for j in range(order+1))
     for m in [0,1,2,3,4,5,6,7,8,12,20,40]:
      pm=lambda p,j:comb(m,j)*p**j*(1-p)**(m-j)
      tv=sum(abs(sum(w*pm(p,j) for p,w in altp)-sum(w*pm(p,j) for p,w in basep)) for j in range(m+1))/2
      bound=2**order*comb(m,order+1)*sum(w*p**(order+1) for p,w in altp+basep)
      assert tv<=bound and (m>order or tv==0)
      rows.append(dict(order=order,R=R,A=A,a=float(a),m=m,zero_mass=float(alt[0][1]),max_baseline_gap=float(max(gap(p) for p,_ in basep)),tv=float(tv),bound=float(bound),ratio=float(tv/bound) if bound else 0))
 with open(OUT/'moment_match.csv','w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 print('checks',len(rows),'max ratio',max(x['ratio'] for x in rows),'min zero mass',min(x['zero_mass'] for x in rows))
if __name__=='__main__':main()
