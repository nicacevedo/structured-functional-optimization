"""Full-known-pool action audit with fixed stratified SRS, floating prototype.
All label allocations and centers determined before audit labels. Midpoint auxiliary.
"""
import os,sys,heapq
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import numpy as np,pandas as pd
OUT=Path(__file__).parent
DEP=OUT.parent/'project_audit'/'deps'
sys.path[:0]=[str(DEP),str(DEP/'dependencies')]
from benchmark import actions
from statsmodels.datasets import randhie

def prep(B,f,v,g):
 P=len(B);U,s,_=np.linalg.svd(B,full_matrices=False);W=U[:,s>1e-11*s[0]]*np.sqrt(P)
 vg=W@(W.T@g/P);h=g-vg;center=W.T@(v-vg)/P
 c0=W.T@(.5-f-vg)/P;z0=np.mean(h*h-2*h*(.5-f-vg))
 return dict(W=W,h=h,c0=c0,z0=z0,center=center,kn=np.linalg.norm(W,axis=1),P=P)

def allocate(sizes,n,score,base_fraction=.5):
 sizes=np.asarray(sizes,int);P=sizes.sum();q=np.minimum(sizes,np.maximum(1,np.floor(base_fraction*n*sizes/P).astype(int)))
 assert q.sum()<=n<=P
 cost=(sizes/P)**2*np.asarray(score);heap=[(-cost[j]/(q[j]*(q[j]+1)),j) for j in range(len(q)) if q[j]<sizes[j]];heapq.heapify(heap)
 for _ in range(n-q.sum()):
  _,j=heapq.heappop(heap);q[j]+=1
  if q[j]<sizes[j]:heapq.heappush(heap,(-cost[j]/(q[j]*(q[j]+1)),j))
 return q

def designs(m,n):
 W,h,P,kn,c=m['W'],m['h'],m['P'],m['kn'],m['center'];a0=W@c-h
 # Partition by a training-only influence score; no audit labels.
 score=a0*a0+(max(.0001,W.shape[1]/(4*n))/W.shape[1])*kn*kn
 order=np.argsort(score,kind='stable');strata=[x for x in np.split(order,np.rint(P*np.array([.5,.75,.9,.97])).astype(int)) if len(x)]
 sizes=[len(x) for x in strata];qref=W.shape[1]/(4*n)
 candidates={'uniform':([np.arange(P)],np.array([n])),'proportional':(strata,allocate(sizes,n,np.ones(len(sizes))))}
 for mix in [.1,1,10]:
  sc=[np.mean(a0[x]**2+mix*qref*kn[x]**2/W.shape[1]) for x in strata]
  candidates[f'target{mix:g}']=(strata,allocate(sizes,n,sc))
 # Choose among all fixed designs by a pre-label conservative width proxy.
 vals={k:geometry(m,*v) for k,v in candidates.items()}
 def proxy(d):
  l=np.log(60);r=np.sqrt(qref)+np.sqrt(d['lam']*l/2)+d['B']*l/3
  return penalty(d,r,l,True)
 best=min(vals,key=lambda k:proxy(vals[k]));return vals,best

def geometry(m,strata,ns):
 W,h,P,kn,center=m['W'],m['h'],m['P'],m['kn'],m['center'];a0=W@center-h;d=W.shape[1]
 C=np.zeros((d,d));cross=np.zeros(d);v0=0.;vh=0.;ch=np.zeros(d);ranges=[];B=H=0.
 for ix,n in zip(strata,ns):
  N=len(ix);weight=N/P
  if n==N:continue
  a=weight**2*min(n,N-n)/n**2
  ww=W[ix];C+=a*(ww.T@ww)/N;cross+=a*(ww.T@a0[ix])/N;v0+=a*np.mean(a0[ix]**2);vh+=a*np.mean(h[ix]**2);ch-=a*(ww.T@h[ix])/N
  k=kn[ix].max();hh=abs(h[ix]).max();aa=abs(a0[ix]).max();r=weight/n;B=max(B,r*k);H=max(H,r*hh);ranges.append((r,k,aa,hh))
 return dict(strata=strata,ns=ns,lam=max(0,np.linalg.eigvalsh(C)[-1]),cross=np.linalg.norm(cross),v0=v0,vh=vh,ch=np.linalg.norm(ch),B=B,H=H,ranges=ranges)

def penalty(d,r,l,centered):
 vv=d['v0'] if centered else d['vh'];cc=d['cross'] if centered else d['ch']
 cap=max((w*(k*r+(a if centered else h)) for w,k,a,h in d['ranges']),default=0.)
 return np.sqrt(2*l*max(0,vv+2*cc*r+d['lam']*r*r))+2*l*cap/3

def evaluate(m,d,y,idx,centered=True,delta=.05):
 W,h,P=m['W'],m['h'],m['P'];c=m['c0'].copy();z=m['z0']
 for rows,j in zip(d['strata'],idx):
  wt=len(rows)/P;e=y[j]-.5;c+=wt*(W[j].T@e)/len(j);z-=2*wt*np.mean(h[j]*e)
 plugin=c@c+z;l=np.log(3/delta);r=np.linalg.norm(c-(m['center'] if centered else 0))+np.sqrt(d['lam']*l/2)+d['B']*l/3
 pen=penalty(d,r,l,centered);penz=np.sqrt(2*l*d['vh'])+2*l*d['H']/3
 # A lower bound on Q from a fixed direction is not supplied; feasible anchor lower only.
 return plugin+pen,z-penz,plugin,pen

def experiment():
 z=randhie.load_pandas();X=np.asarray(z.exog);y=np.asarray(z.endog>0,float);rng=np.random.default_rng(24891);pops=[];rows=[]
 cases=[]
 for seed in [101,203,307]:
  rr=np.random.default_rng(seed+512);ix=rr.permutation(len(y));tr,au=ix[:6000],ix[6000:]
  for nt in [4,32]:
   B,_,_,f,v,g,_=actions(X,tr,y[tr],seed,nt)
   for action,gg in [('trained',g),('reverse',2*v-g)]:cases.append((f'rand_{seed}_{nt}_{action}','RAND',nt,B[au],f[au],v[au],gg[au],y[au]))
 # fresh controlled populations, unequal action concentration; include dense action and rare strata.
 for d in [8,32]:
  for rare in [.03,.2,1.]:
   for sign in [1,-1]:
    P=12000;B=rng.choice([-1,1],(P,d-1));B=np.column_stack((np.ones(P),B));f=np.full(P,.5);v=B@rng.normal(0,.008,d);h=.28*(B[:,1]*B[:,2])*(rng.random(P)<rare);mu=np.clip(f+v+h,0,1);yy=rng.binomial(1,mu);g=v+sign*h
    cases.append((f'syn_{d}_{rare}_{sign}','synthetic',d,B,f,v,g,yy))
 for name,family,nt,B,f,v,g,yy in cases:
  m=prep(B,f,v,g);W=m['W'];r=yy-f;D=np.linalg.norm(W.T@r/len(r))**2-np.mean(2*r*g-g*g);pops.append(dict(case=name,family=family,size=nt,d=W.shape[1],D=D,h2=np.mean(m['h']**2)))
  for n in [1024,2048,4096,8192]:
   ds,best=designs(m,n)
   for method in ['uniform','proportional','target1','selected']:
    chosen=best if method=='selected' else method;des=ds[chosen]
    for rep in range(25):
     idx=[rng.choice(x,int(q),replace=False) for x,q in zip(des['strata'],des['ns'])]
     for centered in [False,True]:
      U,L,plugin,pen=evaluate(m,des,yy,idx,centered);rows.append(dict(case=name,family=family,size=nt,n=n,method=method,selected=chosen,rep=rep,centered=centered,D=D,U=U,L=L,plugin=plugin,pen=pen,covered=L<=D+1e-10 and U>=D-1e-10,correct=(U<0 and D<0) or (L>0 and D>0),wrong=(U<0 and D>=0) or (L>0 and D<=0)))
  print(name,'done',flush=True)
  pd.DataFrame(rows).to_csv(OUT/'stratified_raw.csv',index=False)
 pd.DataFrame(pops).to_csv(OUT/'populations.csv',index=False)
 df=pd.DataFrame(rows);df['favorable']=df.D<0;df['excess']=df.U-df.D
 df.groupby(['family','favorable','n','method','centered']).agg(reps=('U','size'),median_excess=('excess','median'),coverage=('covered','mean'),resolved=('correct','mean'),wrong=('wrong','sum')).reset_index().to_csv(OUT/'stratified_summary.csv',index=False)
 print('records',len(df),'coverage',df.covered.mean(),'wrong',df.wrong.sum(),flush=True)
if __name__=='__main__':experiment()
