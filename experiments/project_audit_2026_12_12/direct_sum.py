"""Deterministic checks of direct-sum rare circuit testing lower bound.
No simulation of enormous passive sample sizes; exact block formulas and
binomial mixture TV, not a numerical proof of all dimensions.
"""
import csv, math
from fractions import Fraction as F
from pathlib import Path
from scipy.stats import binom
import numpy as np
OUT=Path(__file__).parent

def case(A,a):
    low=F(1,A**4)
    if a>=F(1,A):
        p=1/(a*A*A)
        gap=lambda x:(1-x)**2/(1-x+x*A*A)
    else:
        p=F(1,A+1)
        gap=lambda x:1-F((A+1)**2)/(A*A/(1-x)+1/x)
    high=8*p-7*low
    assert 0<low<p<high<1 and (7*low+high)/8==p
    assert 0<=gap(p)<=a and gap(low)>F(9,10) and gap(high)>=0
    return p,low,high,gap

def main():
    rows=[];max_ratio=0.;count=0
    for A in [32,37,63,127,637,10237,41943037]:
      for a in [F(0),F(1,10000),F(1,A),F(1,20),F(1,4)]:
        p,l,h,g=case(A,a)
        for t in [0,1,2,3,5,10,20,50,100]:
            if t<=100:
                # Exact rational TV for Bernoulli strings: count is sufficient.
                pm=lambda q,j: F(math.comb(t,j))*q**j*(1-q)**(t-j)
                tv=sum(abs((7*pm(l,j)+pm(h,j))/8-pm(p,j)) for j in range(t+1))/2
                bound=18*math.comb(t,2)*p*p
                assert tv<=bound and (t>1 or tv==0)
                ratio=float(tv/bound) if bound else 0.
            else:
                j=np.arange(t+1);tv=.5*abs(.875*binom.pmf(j,t,float(l))+.125*binom.pmf(j,t,float(h))-binom.pmf(j,t,float(p))).sum();bound=18*math.comb(t,2)*float(p)**2
                # Extreme p can cause cancellation below machine precision: no exact assertion.
                ratio=float(tv/bound) if bound else 0.
            max_ratio=max(max_ratio,ratio) if t<=100 else max_ratio;count+=t<=100
            rows.append(dict(A=A,a=float(a),p=float(p),gap0=float(g(p)),gaplow=float(g(l)),gaphigh=float(g(h)),t=t,tv=float(tv),bound=float(bound),exact=t<=100))
    with open(OUT/'direct_sum_checks.csv','w') as f:
      w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print('rows',len(rows),'exact rational TV checks',count,'max exact ratio',max_ratio)
if __name__=='__main__':main()
