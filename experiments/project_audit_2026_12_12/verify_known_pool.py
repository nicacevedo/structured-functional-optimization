"""Independent exact direct-target check and complete enumeration of small SRS designs."""
from exact_known_pool import *
from itertools import combinations

def main():
    rng=np.random.default_rng(141556);rows=[]
    for rep in range(100):
        P=int(rng.integers(4,11));d=int(rng.integers(1,min(4,P)));B=np.c_[np.ones(P,np.int64),rng.choice([-1,1],(P,d-1))];B=np.c_[B,B[:,0]]
        f=rng.integers(0,RS+1,P,dtype=np.int64);g=rng.integers(-RS,RS+1,P,dtype=np.int64);y=rng.integers(0,2,P,dtype=np.int64);m=prep(B,f,g);D=independent_truth(B,f,g,y)
        assert evaluate(m,np.arange(P),y)['plugin']==D
        n=int(rng.integers(2,P+1));fail=0;count=0
        for ids in combinations(range(P),n):
            ix=np.array(ids);a=evaluate(m,ix,y[ix],joint_interval=True);fail+=not(a['lower']<=D<=a['joint']);count+=1
        assert F(fail,count)<=F(1,20)
        rows.append(dict(rep=rep,P=P,n=n,rank=m['X'].shape[1],subsets=count,fail=fail))
    pd.DataFrame(rows).to_csv(OUT/'exact_pool_verification.csv',index=False);print('verification',len(rows),sum(r['subsets'] for r in rows),sum(r['fail'] for r in rows))
if __name__=='__main__':main()
