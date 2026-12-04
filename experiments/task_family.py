"""Exploratory population study: exact interval partitions, shared vs per-task fits."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,itertools
N,L=16,5
cuts=np.array(list(itertools.combinations(range(1,N),L-1)))
lab=(np.arange(N)[None,:,None]>=cuts[:,None,:]).sum(2)
B=np.eye(L)[lab]; W=B/np.sqrt(B.sum(1)[:,None,:])
# coordinates use Euclidean norm on vectors divided by sqrt(N)
def quantities(m,R):
    h=np.einsum('sni,n->si',W,m)/np.sqrt(N)
    A=np.einsum('sni,nq->siq',W,R)/np.sqrt(N)
    G=np.einsum('siq,sir->sqr',A,A)
    return h,A,G

def fits(m,R,D):
    h,A,G=quantities(m,R); n=len(G)
    # all S x tasks; check rank, avoid singular fits
    eig=np.linalg.eigvalsh(G); valid=eig[:,0]>1e-10
    inv=np.linalg.pinv(G,rcond=1e-10,hermitian=True)
    c=D[None,:,:]-np.einsum('siq,si->sq',A,h)[:,None,:]
    mult=np.einsum('sqr,str->stq',inv,c)
    w=h[:,None,:]+np.einsum('siq,stq->sti',A,mult)
    e=.5*(np.mean(m*m)-np.sum(h*h,axis=1))[:,None]+.5*np.einsum('stq,stq->st',c,mult)
    e[~valid]=np.inf
    return e,w,valid

def main():
    rng=np.random.default_rng(91277)
    m=np.repeat([-1.2,.8,-.5,1.1],[3,4,4,5]);m-=m.mean();m/=np.sqrt(np.mean(m*m))
    r1=np.r_[-np.ones(8),np.ones(8)];r2=np.r_[np.ones(4),-np.ones(8),np.ones(4)]
    for weak in [1.,.1]:
      R=np.column_stack([r1,weak*r2]); scale=np.array([1.,weak]);
      # Targets defined by design, not estimates. New angles for downstream tasks.
      a=np.arange(8)*2*np.pi/8; Dtr=.6*np.column_stack([np.cos(a),np.sin(a)])*scale
      a=(np.arange(16)+.5)*2*np.pi/16; D=.6*np.column_stack([np.cos(a),np.sin(a)])*scale
      true_e,true_w,_=fits(m,R,D); G=R.T@R/N
      star=m[:,None]+R@np.linalg.solve(G,(D-R.T@m/N).T)
      floor=.5*np.mean((star-m[:,None])**2,axis=0)
      oracle_gap=true_e-floor[None,:]
      oracle_ind=np.argmin(true_e,axis=0); oracle_shared=np.argmin(true_e.mean(1))
      for n in [512,4096]:
        data={k:[] for k in ['signal','raw_joint','white_joint','task_mean','direct','pooled_direct']}
        for _ in range(50):
          x=rng.integers(N,size=n); y=m[x]+rng.normal(size=n); z=R[x]+rng.normal(size=(n,2)); count=np.bincount(x,minlength=N);assert count.min()>0
          mh=np.bincount(x,weights=y,minlength=N)/count
          Rh=np.column_stack([np.bincount(x,weights=z[:,j],minlength=N)/count for j in range(2)])
          h,A,gh=quantities(mh,Rh); sig=np.sum(h*h,axis=1)/np.mean(mh*mh); Gram=Rh.T@Rh/N
          raw=np.trace(gh,axis1=1,axis2=2)/np.trace(Gram);white=np.einsum('sij,ji->s',gh,np.linalg.inv(Gram))/2
          train_e,_,_=fits(mh,Rh,Dtr); e,w,valid=fits(mh,Rh,D)
          direct=np.argmin(e,axis=0); ix={'signal':np.repeat(np.argmax(sig),16),'raw_joint':np.repeat(np.argmax(sig+raw),16),'white_joint':np.repeat(np.argmax(sig+white),16),'task_mean':np.repeat(np.argmin(train_e.mean(1)),16),'direct':direct}
          for k,I in ix.items():
            # Actual fitted predictions from training sample only; oracle refit is separate diagnostic.
            pred=np.einsum('tni,ti->nt',W[I],w[I,np.arange(16)])*np.sqrt(N)
            err=.5*np.mean((pred-star)**2,axis=0); violation=np.linalg.norm((R.T@pred/N-D.T)/scale[:,None],axis=0)
            gap=oracle_gap[I,np.arange(16)]
            # geometry storage: unique cuts, leaf coefficients for shared representation formula vs 16 task heads
            unique=np.unique(cuts[I]).size
            data[k].append([err.mean(),violation.mean(),gap.mean(),unique, np.unique(I).size])
          # Common refinement of individually fitted partitions: more leaves, same unique threshold set.
          union=np.unique(cuts[direct]); labels=np.searchsorted(union,np.arange(N),side='right'); P=np.eye(len(union)+1)[labels]; V=P/np.sqrt(P.sum(0)); h0=V.T@mh/np.sqrt(N); A0=V.T@Rh/np.sqrt(N); K=A0.T@A0
          ww=h0[:,None]+A0@np.linalg.solve(K,D.T-A0.T@h0[:,None]); pred=V@ww*np.sqrt(N)
          err=.5*np.mean((pred-star)**2,axis=0);viol=np.linalg.norm((R.T@pred/N-D.T)/scale[:,None],axis=0)
          ht=V.T@m/np.sqrt(N);At=V.T@R/np.sqrt(N);ct=D.T-At.T@ht[:,None]; et=.5*(np.mean(m*m)-ht@ht)+.5*np.sum(ct*np.linalg.solve(At.T@At,ct),axis=0)
          data['pooled_direct'].append([err.mean(),viol.mean(),(et-floor).mean(),len(union),1])
        print('weak',weak,'n',n,'oracle shared/individual mean feasible gap',round(oracle_gap[oracle_shared].mean(),5),round(oracle_gap[oracle_ind,np.arange(16)].mean(),5))
        for k,v in data.items():print(k,np.round(np.median(v,axis=0),5))
if __name__=='__main__':main()
