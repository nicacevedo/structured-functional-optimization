"""Rational reference for midpoint stratified action confidence, centered or uncentered.
Input B,f,g and center prediction v on integer grid, distinct strata partition pool.
Sampling independently uniform within each frozen stratum; no adaptive labels.
"""
import sys,itertools,math
from pathlib import Path
from fractions import Fraction as F
import numpy as np,pandas as pd
OUT=Path(__file__).parent
sys.path.insert(0,str(OUT.parent/'project_audit'))
from exact_known_pool import prep,independent_truth,RS,sqrt_up,log_up

def prepare(B,f,g,v,strata,ns):
 m=prep(B,f,g);X=m['X'];P=m['P'];J=m['J'];den=m['den'];H=m['hn'];Hden=m['Hden'];d=X.shape[1]
 v=np.asarray(v)
 if v.ndim!=1 or len(v)!=P or v.dtype.kind not in 'iu':raise ValueError('center integer prediction')
 if len(ns)!=len(strata) or any(len(s)<1 or not isinstance(n,(int,np.integer)) or not 1<=n<=len(s) for s,n in zip(strata,ns)):raise ValueError('allocation')
 if any(np.asarray(s).dtype.kind not in 'iu' for s in strata) or sorted(int(i) for s in strata for i in s)!=list(range(P)):raise ValueError('strata partition')
 norm=lambda z:F(P,den)*(z@J@z)
 center=np.array([F(int(z),P*RS) for z in X.T@(v.astype(object)-np.asarray(g,dtype=object))],object)
 # Center equals projection of v-g even if v itself is not feasible; any fixed center is valid.
 a0=X@(J@center)*F(P,den)-np.array([F(int(z),Hden) for z in H],object)
 hh=np.array([F(int(z),Hden) for z in H],object)
 lam=F(0);cross=np.zeros(d,object);v0=vh=F(0);Bcap=Hcap=F(0);ranges=[]
 for s,n in zip(strata,ns):
  N=len(s);n=int(n);s=np.asarray(s);wt=F(N,P)
  if N==n:continue
  coef=wt*wt*F(min(n,N-n),n*n);lam=max(lam,coef/wt) # PSD bound from global identity; no float eigenvalues
  cross+=coef*(X[s].T@a0[s])/N
  v0+=coef*sum(a*a for a in a0[s])/N;vh+=coef*sum(a*a for a in hh[s])/N
  k=sqrt_up(max(F(P*int(z@J@z),den) for z in X[s]));aa=max(abs(z) for z in a0[s]);h=max(abs(z) for z in hh[s]);w=wt/n
  Bcap=max(Bcap,w*k);Hcap=max(Hcap,w*h);ranges.append((w,k,aa))
 return dict(m=m,center=center,lam=lam,cross=sqrt_up(norm(cross)),v0=v0,vh=vh,B=Bcap,H=Hcap,ranges=ranges,strata=strata,ns=ns)

def evaluate(d,idx,ys,delta=F(1,20)):
 m=d['m'];P=m['P'];X=m['X'];J=m['J'];den=m['den'];c=np.array(m['C0'],object);z=m['Z0']
 if not isinstance(delta,F) or not 0<delta<1 or len(idx)!=len(d['ns']) or len(ys)!=len(idx):raise ValueError('contract')
 for s,n,i,y in zip(d['strata'],d['ns'],idx,ys):
  i=np.asarray(i);y=np.asarray(y)
  if i.dtype.kind not in 'iu' or len(i)!=n or len(np.unique(i))!=n or not set(i)<=set(s) or y.ndim!=1 or len(y)!=n or not np.isin(y,[0,1]).all():raise ValueError('sample contract')
  e=2*y.astype(object)-1;w=F(len(s),P*n);c+=w*(X[i].T@e)/2;z-=w*F(int(m['hn'][i]@e),m['Hden'])
 q=F(P,den)*(c@J@c);plugin=q+z
 if sum(d['ns'])==P:return plugin,plugin
 ell=log_up(3/delta);err=c-d['center'];rad=sqrt_up(F(P,den)*(err@J@err))+sqrt_up(d['lam']*ell/2)+d['B']*ell/3
 pen=sqrt_up(2*ell*(d['v0']+2*d['cross']*rad+d['lam']*rad*rad))+2*ell*max(w*(a+k*rad) for w,k,a in d['ranges'])/3
 penz=sqrt_up(2*ell*d['vh'])+2*ell*d['H']/3
 return z-penz,plugin+pen

def main():
 rng=np.random.default_rng(515);rows=[]
 for rep in range(60):
  P=int(rng.integers(5,10));d=int(rng.integers(1,4));B=np.column_stack([np.ones(P,int),rng.choice([-1,1],(P,d-1))]);f=rng.integers(0,RS+1,P);g=rng.integers(-RS//2,RS//2,P);v=rng.integers(-RS//2,RS//2,P);y=rng.integers(0,2,P);split=int(rng.integers(1,P));strata=[np.arange(split),np.arange(split,P)];ns=[int(rng.integers(1,len(s)+1)) for s in strata];m=prepare(B,f,g,v,strata,ns);truth=independent_truth(B,f,g,y);fails=cnt=0
  for ix in itertools.product(*[itertools.combinations(s,n) for s,n in zip(strata,ns)]):
   idx=[np.array(i) for i in ix];lo,hi=evaluate(m,idx,[y[i] for i in idx]);cnt+=1;fails+=not lo<=truth<=hi
  census=prepare(B,f,g,v,strata,list(map(len,strata)));lo,hi=evaluate(census,strata,[y[i] for i in strata]);assert lo==hi==truth
  rows.append(dict(rep=rep,P=P,d=d,n=sum(ns),subsets=cnt,fail=fails,census_exact=True))
 pd.DataFrame(rows).to_csv(OUT/'exact_stratified_checks.csv',index=False);print('small population cases',len(rows),'subsets',sum(r['subsets'] for r in rows),'failures',sum(r['fail'] for r in rows))
if __name__=='__main__':main()
