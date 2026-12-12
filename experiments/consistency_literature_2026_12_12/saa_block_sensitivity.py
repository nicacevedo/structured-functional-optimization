"""Independent SAA block-size sensitivity, six predeclared block sizes.
Grid minimum uses Bonferroni .05/6 for each of plain and debiased family.
"""
from consistency_benchmark import *

def means(B,N,R,R2):
    raw=[];deb=[]
    for C,S,S2 in zip(N,R,R2):
        n=C.sum();w=C/n;mu,u=stats(C,S,S2);raw.append(true_gap(B,w,mu));ix=np.flatnonzero(C>=2);T=0.
        if len(ix):
            Q,_=qr(np.sqrt(w[ix])[:,None]*B[ix],mode='economic');H=np.sqrt(w[ix])[:,None]*Q;T=np.sum((mu[ix]@H)**2)+(H*H).sum(1)@(u[ix]-mu[ix]**2)
        deb.append(np.clip(T+np.sum(C==1)/n,0,1))
    return np.mean(raw),np.mean(deb)
def run():
    import sys
    out=[];chosen=[('circuit',0),('circuit',8),('tree',1),('tree',4),('tree',7)]
    start=int(sys.argv[1]) if len(sys.argv)>1 else 0;end=int(sys.argv[2]) if len(sys.argv)>2 else 5
    chosen=chosen[start:end]
    for group,idx in chosen:
        name,B,p,mu,reps=cases(group)[idx];n=16384;q=true_gap(B,p,mu);rng=np.random.default_rng(2026121233+idx+(100 if group=='tree' else 0));print(name,flush=True)
        for rep in range(min(reps,20)):
            NN,RR,RR2=map(np.asarray,zip(*(sample(rng,64,p,mu,None) for _ in range(n//64))));vv=[];dd=[]
            for b in (64,128,256,512,1024,2048):
                k=n//b;N=NN.reshape(k,b//64,-1).sum(1);R=RR.reshape(k,b//64,-1).sum(1);R2=RR2.reshape(k,b//64,-1).sum(1);t,u=means(B,N,R,R2);v=kl_upper(t,k);d=kl_upper(u,k);vv.append(kl_upper(t,k,.05/6));dd.append(kl_upper(u,k,.05/6));out.extend([(name,rep,b,'SAA',v,q),(name,rep,b,'debiased',d,q)])
            out.extend([(name,rep,0,'SAA_joint_grid',min(vv),q),(name,rep,0,'debiased_joint_grid',min(dd),q)])
    x=pd.DataFrame(out,columns='case rep block method U true_gap'.split());x.to_csv(f'/mnt/data/saa_block_sensitivity_raw_{start}_{end}.csv',index=False);g=x.groupby(['case','block','method']).agg(median_U=('U','median'),reps=('U','size'),coverage=('U',lambda z:np.nan)).reset_index();g=g.drop(columns='coverage');cov=x.assign(cover=x.U+1e-9>=x.true_gap).groupby(['case','block','method']).cover.mean().reset_index();g=g.merge(cov);g.to_csv(f'/mnt/data/saa_block_sensitivity_summary_{start}_{end}.csv',index=False);print(g.pivot(index=['case','method'],columns='block',values='median_U').round(4).to_string())
if __name__=='__main__':run()
