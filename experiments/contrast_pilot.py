from split_dual_pilot import *

def contrast_parts(K,t,l):
    P,L=l[1],l[2]; R=P-L; sL=L[:,0]; sR=R[:,0]; scale=np.sqrt(1/sL+1/sR)
    b=(L[:,1]/sL-R[:,1]/sR)/scale
    A=(L[:,2:]/sL[:,None]-R[:,2:]/sR[:,None])/scale[:,None]
    M=np.linalg.solve(K,np.eye(len(t))); u=b+A@t
    return u*u/2,A,M

def exact_c(parts,ix):
    ub,A,M=parts; A=A[ix]; return ub[ix]/(1+np.sum((A@M)*A,axis=1))

def run_c(seed,q,strength,screen):
    rng=np.random.default_rng(seed); n,p,bins=4096,48,32
    X=rng.integers(0,bins,(n,p),dtype=np.int16); D=np.exp(rng.normal(0,.2,n)); g=np.sin(X[:,0]*2*np.pi/bins)+.3*rng.normal(size=n); U=rng.normal(size=(n,q))*strength/np.sqrt(n); U[:,0]=strength*(g+.1*rng.normal(size=n))/np.sqrt(n); Z=np.column_stack((D,g,U))
    st=time.perf_counter(); leaves=[leaf(np.arange(n),X,Z,bins)]; search=0.; ev=total=0; seq=[]; worst=0.
    for _ in range(15):
        K,t=state(leaves,0); start=time.perf_counter(); parts=[contrast_parts(K,t,l) for l in leaves]; best=-np.inf; chosen=None; cnt=0
        if screen:
            j=max(range(len(parts)),key=lambda j: np.max(parts[j][0],initial=-np.inf)); k=int(np.argmax(parts[j][0])); best=exact_c(parts[j],np.array([k]))[0]; chosen=(j,k); cnt=1
        for j,part in enumerate(parts):
            ub=part[0]; ix=np.flatnonzero(ub>=best-1e-10*max(1,abs(best))) if screen else np.arange(len(ub)); cnt+=len(ix)
            if len(ix):
                vals=exact_c(part,ix); k=int(np.argmax(vals)); v=vals[k]; candidate=(j,int(ix[k]))
                if v>best or (v==best and candidate<chosen):best=v;chosen=candidate
        search+=time.perf_counter()-start; i,k=chosen; j,th=leaves[i][3][k]; idx=leaves[i][0]; mask=X[idx,j]<=th; before=value(leaves,0); leaves.pop(i); leaves.extend([leaf(idx[mask],X,Z,bins),leaf(idx[~mask],X,Z,bins)]); after=value(leaves,0); worst=max(worst,abs(best-(before-after))/max(1,abs(best))); seq.append((i,j,th)); ev+=cnt; total+=sum(len(x[0]) for x in parts)
    return dict(seconds=time.perf_counter()-st,search=search,ev=ev,total=total,seq=seq,worst=worst)

if __name__=='__main__':
    for q in [1,4,12,32]:
        for strength in [.3,30]:
            pairs=[]
            for seed in [1,2,3]:
                if seed%2:a=run_c(seed,q,strength,False);b=run_c(seed,q,strength,True)
                else:b=run_c(seed,q,strength,True);a=run_c(seed,q,strength,False)
                assert a['seq']==b['seq']; assert max(a['worst'],b['worst'])<1e-8; pairs.append((a,b))
            print(q,strength,'fraction',np.mean([b['ev']/b['total'] for a,b in pairs]),'search',np.median([a['search']/b['search'] for a,b in pairs]),'total',np.median([a['seconds']/b['seconds'] for a,b in pairs]),flush=True)
