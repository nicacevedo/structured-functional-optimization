import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd,statsmodels.api as sm,time,itertools,sys
from pathlib import Path
from fractions import Fraction as F
from shared import shared,fp_quad,fpc_variance_factors,finite_deterministic
from frozen_frame import frames,transform,direct,alternatives
from deployment_benchmark import fit,RS
from benchmark import compress
from verified_pooled import sqrt_up,log_up
OUT=Path(__file__).parent

def verify():
 rng=np.random.default_rng(2143);rows=[]
 for j in range(200):
  P=int(rng.integers(4,11));d=int(rng.integers(1,5));n=int(rng.integers(2,P+1));Y=rng.normal(size=(P,d));Y/=max(1,np.max(np.linalg.norm(Y,axis=1)));c=Y.mean(0);Q=c@c;A=Y.T@Y/P;u=np.linalg.eigvalsh(A)[-1];tr=np.trace(A);H=(P-1)/P*(Y@Y.T)+(np.sum(Y*Y,1)[:,None]+np.sum(Y*Y,1)[None,:])/(2*P);np.fill_diagonal(H,0);g=(P-1)/(P-2)*(H.sum(1)/(P-1)-Q);D=H-Q-g[:,None]-g[None,:];np.fill_diagonal(D,0)
  vals=np.array([H[np.ix_(ix,ix)].sum()/(n*(n-1)) for ix in itertools.combinations(range(P),n)]);f1,f2=map(float,fpc_variance_factors(P,n));variance=4*f1*np.mean(g*g)/n+2*f2*np.sum(D*D)/(P*(P-1)*n*(n-1));v=min(d*u*u,u*tr);upper=(2*(P-1)/(P-2)*np.sqrt(f1/n)*(np.sqrt(u*Q)+np.sqrt(tr)/(2*(P-1)))+np.sqrt(2*f2/(n*(n-1)))*(np.sqrt((P-1)/P*v)+2*np.sqrt(tr)/P))**2
  assert abs(vals.mean()-Q)<1e-12 and abs(vals.var()-variance)<1e-12 and vals.var()<=upper+1e-12
  rows.append(dict(P=P,n=n,d=d,states=len(vals),mean_error=abs(vals.mean()-Q),variance_error=abs(vals.var()-variance),variance=variance,bound=upper))
 pd.DataFrame(rows).to_csv(OUT/'verification.csv',index=False)

def finite():
 z=sm.datasets.randhie.load_pandas();X=np.asarray(z.exog);y=np.asarray(z.endog>0,float);rows=[]
 for seed in [17,41,83]:
  rng=np.random.default_rng(seed+20261212);ix=rng.permutation(len(y));tr,au=ix[:6000],ix[6000:];P=len(au)
  for nt in [8,32]:
   mod=fit(X[tr],y[tr],seed,1,nt);B,groups=frames(mod,X);S,L=transform(B[tr],groups);B0=B[au];r=y-np.clip(mod.predict(X),0,1);r0=r[au];ri=np.rint(r0*RS).astype(np.int64);gap=np.mean((B0@np.linalg.lstsq(B0,r0,rcond=None)[0])**2);g=np.clip(fit(X[tr],r[tr],seed+1,2,1).predict(X),-.5,.5)[au];vi=np.rint(g*RS).astype(np.int64);g=vi/RS;gain=np.mean(2*r0*g-g*g)
   # New audit seeds, same trained model populations.
   rr=np.random.default_rng(310120+seed+nt)
   for n,m in [(2048,0),(4096,4096),(8192,0),(12000,0),(P-1,0),(P,0)]:
    for rep in range(10 if n<P else 1):
     a=rr.choice(P,n+m,replace=False);j,k=a[:n],a[n:];B1=np.vstack([B0[j],B0[k]]);N=np.r_[np.ones(n,np.int64),np.zeros(m,np.int64)];V=1-N;R=np.r_[ri[j],np.zeros(m,np.int64)];R2=R*R;B1,N,V,R,R2=compress(B1,N,V,R,R2);B1=B1@S
     start=time.perf_counter();_,old,_=direct(B1,N,V,R,R2,L,total=F(1,40));t0=time.perf_counter()-start
     for tag,pp,q in [('iid_shared',None,False),('finite_shared',P,False),('finite_portfolio',P,True)]:
      start=time.perf_counter();u=shared(B1,N,V,R,R2,L,P=pp,quad=q);secs=time.perf_counter()-start
      for method,ub in [(tag,u['portfolio'])]+([(tag+'_mean',u['mean']),(tag+'_projection',u['projection']),(tag+'_quadratic',u['quadratic'])] if q else []):rows.append(dict(seed=seed,trees=nt,n=n,m=m,rep=rep,method=method,U=float(ub),gap=gap,gain=gain,covered=float(ub)+1e-12>=gap,useful025=float(ub)<=.025,seconds=secs))
     ub=finite_deterministic(B1,N,R,RS,P);rows.append(dict(seed=seed,trees=nt,n=n,m=m,rep=rep,method='deterministic',U=float(ub),gap=gap,gain=gain,covered=float(ub)+1e-12>=gap,useful025=float(ub)<=.025,seconds=np.nan))
     rows.append(dict(seed=seed,trees=nt,n=n,m=m,rep=rep,method='old_mean',U=float(old),gap=gap,gain=gain,covered=float(old)+1e-12>=gap,useful025=float(old)<=.025,seconds=t0))
   pd.DataFrame(rows).to_csv(OUT/'finite.csv',index=False);print(seed,nt,flush=True)

def dimension():
 rng=np.random.default_rng(8231);rows=[]
 for P in [512,2048]:
  for d in [4,16,64,256]:
   for q in [0,.05]:
    # Construct fixed finite signed-coordinate populations; oracle geometry is for isolation, not deployable.
    X=rng.choice([-1.,1.],size=(P,d));r=np.where(rng.random(P)<(1+np.sqrt(q)*X[:,0])/2,1.,-1.);Y=X*r[:,None]/np.sqrt(d);c=Y.mean(0);Q=c@c;A=Y.T@Y/P;u=np.linalg.eigvalsh(A)[-1];tr=np.trace(A);ell=np.linalg.eigvalsh(X.T@X/P/d)[0]
    if ell<=0:continue
    for n in [P//4,P//2,3*P//4,P-1,P]:
     F1,F2=map(float,fpc_variance_factors(P,n));eta=.05;kk=np.sqrt((1-eta)/eta);a=2*(P-1)/(P-2)*np.sqrt(F1*u/n)*kk;b=((P-1)/(P-2)*np.sqrt(F1*tr/n)/(P-1)+np.sqrt(2*F2/(n*(n-1)))*(np.sqrt((P-1)/P*min(d*u*u,u*tr))+2*np.sqrt(tr)/P))*kk
     for rep in range(100):
      Z=Y[rng.choice(P,n,replace=False)];norm=np.sum(Z.mean(0)**2);T=(n*norm-np.mean(np.sum(Z*Z,1)))/(n-1);Tfp=(P-1)/P*T+np.mean(np.sum(Z*Z,1))/P
      U=((a+np.sqrt(a*a+4*max(0,Tfp+b)))/2)**2; t=np.log(1/eta)/n;tv=t*min(1,(P-n)/n);t=0 if n==P else t;M=(np.sqrt(norm)+np.sqrt(2*u*tv)+2*t/3)**2
      # oracle target Q (not projection gap), report normalized Q/ell envelope separately
      rows.append(dict(P=P,d=d,signal=q,n=n,rep=rep,Q=Q,T=T,Tfp=Tfp,mean_U=M,quad_U=U,mean_cover=M+1e-12>=Q,quad_cover=U+1e-12>=Q))
 pd.DataFrame(rows).to_csv(OUT/'dimension.csv',index=False)
if __name__=='__main__':globals()[sys.argv[1]]()
