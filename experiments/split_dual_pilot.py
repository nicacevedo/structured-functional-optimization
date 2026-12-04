import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np, time, json, platform

def leaf(idx,X,Z,bins):
    T=Z[idx].sum(0); out=[]; ids=[]
    for j in range(X.shape[1]):
        h=np.zeros((bins,Z.shape[1])); np.add.at(h,X[idx,j],Z[idx]); cnt=np.bincount(X[idx,j],minlength=bins).cumsum()[:-1]; good=(cnt>=8)&(len(idx)-cnt>=8)
        out.append(h.cumsum(0)[:-1][good]); ids.extend((j,int(k)) for k in np.flatnonzero(good))
    return idx,T,np.vstack(out),ids

def state(leaves,lam):
    Z=np.array([l[1] for l in leaves]); s=Z[:,0]+lam; G=Z[:,1]; A=Z[:,2:]; K=np.eye(A.shape[1])+A.T@(A/s[:,None]); t=-np.linalg.solve(K,A.T@(G/s)); return K,t

def prepare(K,t,l,lam):
    P,L=l[1],l[2]; R=P-L; sp=P[0]+lam; sl=L[:,0]+lam; sr=R[:,0]+lam
    ap,al,ar=P[2:],L[:,2:],R[:,2:]; gp=P[1]+ap@t; gl=L[:,1]+al@t; gr=R[:,1]+ar@t
    ub=.5*(gl**2/sl+gr**2/sr-gp**2/sp)
    d=al*(gl/sl)[:,None]+ar*(gr/sr)[:,None]-ap*(gp/sp)
    K0=K-np.outer(ap,ap)/sp; M=np.linalg.solve(K0,np.eye(len(t)))
    return ub,d,al/np.sqrt(sl[:,None]),ar/np.sqrt(sr[:,None]),M

def exact(parts,ix):
    ub,d,L,R,M=parts; d=d[ix]; L=L[ix]; R=R[ix]; dm=d@M; lm=L@M; rm=R@M
    a=1+np.sum(lm*L,axis=1); b=np.sum(lm*R,axis=1); c=1+np.sum(rm*R,axis=1); x=np.sum(dm*L,axis=1); y=np.sum(dm*R,axis=1)
    correction=np.sum(dm*d,axis=1)-(c*x*x-2*b*x*y+a*y*y)/(a*c-b*b)
    return ub[ix]-.5*correction

def select(parts,screen):
    best=-np.inf; chosen=None; count=0; total=sum(len(p[0]) for p in parts)
    if screen:
        j=max(range(len(parts)),key=lambda j: np.max(parts[j][0],initial=-np.inf)); k=int(np.argmax(parts[j][0])); best=exact(parts[j],np.array([k]))[0]; chosen=(j,k); count=1
    for j,p in enumerate(parts):
        ub=p[0]; tol=1e-10*max(1,abs(best)) if np.isfinite(best) else 0
        ix=np.flatnonzero(ub>=best-tol) if screen else np.arange(len(ub)); count+=len(ix)
        if not len(ix):continue
        values=exact(p,ix); k=int(np.argmax(values)); v=values[k]; candidate=(j,int(ix[k]))
        if v>best or (v==best and candidate<chosen): best=v;chosen=candidate
    return chosen,best,count,total

def value(leaves,lam):
    Z=np.array([l[1] for l in leaves]); G=Z[:,1]; A=Z[:,2:]; return -.5*G@np.linalg.solve(np.diag(Z[:,0]+lam)+A@A.T,G)

def run(seed,n,p,bins,q,strength,lam,screen):
    rng=np.random.default_rng(seed); X=rng.integers(0,bins,(n,p),dtype=np.int16); D=np.exp(rng.normal(0,.2,n)); g=np.sin(X[:,0]*2*np.pi/bins)+.3*rng.normal(size=n); U=rng.normal(size=(n,q))*strength/np.sqrt(n); U[:,0]=strength*(g+.1*rng.normal(size=n))/np.sqrt(n); Z=np.column_stack((D,g,U))
    st=time.perf_counter(); leaves=[leaf(np.arange(n),X,Z,bins)]; search=0.; ev=total=0; seq=[]; worst=0.
    for _ in range(11):
        K,t=state(leaves,lam); start=time.perf_counter(); parts=[prepare(K,t,l,lam) for l in leaves]; (i,k),v,cnt,tot=select(parts,screen); search+=time.perf_counter()-start
        j,th=leaves[i][3][k]; idx=leaves[i][0]; mask=X[idx,j]<=th; before=value(leaves,lam); leaves.pop(i); leaves.extend([leaf(idx[mask],X,Z,bins),leaf(idx[~mask],X,Z,bins)]); after=value(leaves,lam); worst=max(worst,abs(v-(before-after))/max(1,abs(v))); seq.append((i,j,th)); ev+=cnt;total+=tot
    return dict(seconds=time.perf_counter()-st,search=search,ev=ev,total=total,seq=seq,worst=worst)

if __name__=='__main__':
    rows=[]
    for q in [1,4,12]:
        for strength in [.3,5,30]:
            for lam in [0,1]:
                pairs=[]
                for seed in [1,2,3]:
                    a=run(seed,2048,24,24,q,strength,lam,False); b=run(seed,2048,24,24,q,strength,lam,True); assert a['seq']==b['seq'],(q,strength,lam,seed); assert max(a['worst'],b['worst'])<1e-8; pairs.append((a,b))
                r=dict(q=q,strength=strength,lam=lam,fraction=float(np.mean([b['ev']/b['total'] for a,b in pairs])),search_speed=float(np.median([a['search']/b['search'] for a,b in pairs])),total_speed=float(np.median([a['seconds']/b['seconds'] for a,b in pairs])),worst=max(max(a['worst'],b['worst']) for a,b in pairs)); rows.append(r); print(r,flush=True)
    print(json.dumps(dict(numpy=np.__version__,platform=platform.platform(),rows=rows)))
