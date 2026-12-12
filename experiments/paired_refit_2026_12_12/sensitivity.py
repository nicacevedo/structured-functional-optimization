"""Independent replay: strong small-block ordinary and conditionally debiased SAA.
All methods use same sample. Domain enumerated only for synthetic range bounds.
"""
from benchmark import *

def saa_grid(Z,f,g,BN,BY):
    lo=-f;hi=1-f;d0=g*g-2*lo*g;d1=g*g-2*hi*g
    low=min(d0.min(),d1.min());high=max(np.max((lo-g)**2),np.max((hi-g)**2))
    out={};grid=[]
    for b in [8,16,32,64,128,256,512]:
        k=b//8;j=len(BN)//k;N=BN[:j*k].reshape(j,k,-1).sum(1);Y=BY[:j*k].reshape(j,k,-1).sum(1)
        R,R2=stats(N,Y,lo,hi);H=np.einsum('es,be,et->bst',Z,N,Z,optimize=True);I=np.linalg.pinv(H,hermitian=True,rcond=1e-12);c=R@Z
        emp=np.maximum(0,np.einsum('bi,bij,bj->b',c,I,c)/b);base=emp+(N@d0+Y@(d1-d0))/b
        lev=np.maximum(0,N*np.einsum('ei,bij,ej->be',Z,I,Z,optimize=True));num=R2-np.divide(R*R,N,out=np.zeros_like(R),where=N>0);s2=np.divide(np.maximum(0,num),N-1,out=np.zeros_like(R),where=N>1);deb=base-np.sum(lev*s2,axis=1)/b
        # conditional residuals given exact X differ only by Y in [0,1]; total diagonal correction <= 1/4.
        for name,z,a in [('ordinary',base,low),('debiased',deb,low-.25)]:
            W=high-a;out[f'{name}_{b}']=eb(z.sum(),z@z,j,W,.05) if j>1 else high
            grid.append(eb(z.sum(),z@z,j,W,.05/14) if j>1 else high)
    out['honest_saa_grid']=min(grid);return out

def main():
    X=np.array(np.meshgrid(*[[-1.,0.,1.]]*4,indexing='ij')).reshape(4,-1).T;rows=[]
    # one of two training seeds, all scenario families, new audits
    for corr in [0,2]:
     for inter in [0,.12,.24]:
      for nt in [4,32]:
       seed=31;p=np.exp(-corr*(X[:,0]-X[:,1])**2);p/=p.sum();mu=.5+.06*X.sum(1)+inter*X[:,0]*X[:,1]
       rng=np.random.default_rng(seed+1000*corr+int(inter*10000));tr=rng.choice(len(X),12000,p=p);y=rng.binomial(1,mu[tr]);B,Z,L,f,v,g,_=actions(X,tr,y,seed,nt);G=B.T@(p[:,None]*B);c=B.T@(p*(mu-f));gap=c@np.linalg.pinv(G)@c;gain=p@(2*(mu-f)*g-g*g);D=gap-gain;case=f'c{corr}_i{inter}_t{nt}_s{seed}'
       rng=np.random.default_rng(29123+corr*10000+int(inter*10000)+nt)
       for n in [1024,4096,8192]:
        for rep in range(15):
         BN=rng.multinomial(8,p,size=n//8);BY=rng.binomial(BN,mu);res,*_=evaluate(Z,L,f,v,g,BN.sum(0),BY.sum(0));res={k:v for k,v in res.items() if k in ['separate','paired','portfolio']};res.update(saa_grid(Z,f,g,BN,BY))
         for tag,u in res.items():rows.append(dict(case=case,n=n,rep=rep,method=tag,bound=u,contrast=D,covered=u>=D-1e-10,separated=u<0))
       pd.DataFrame(rows).to_csv(OUT/'sensitivity.csv',index=False);print(case,flush=True)
if __name__=='__main__':main()
