"""Predeclared joint-confidence portfolio, compared with individually valid bounds.
Total error <= .05: residual energy .01; refinement .016+.004;
geometry .006+.011+.003, allocated across 6 frame/method pairs before label selection.
"""
from trained_residual_stress import *
from refinement_baseline_benchmark import invert

def portfolio(B,P,V,N,R,R2,p):
    n=N.sum();m=V.sum();energy=upper_mean(R2.sum()/n,n,.01)
    keep=N>=2;den=np.maximum(N-1,1);T=np.where(keep,(R*R-R2)/den,0).sum()/n;single=np.sum(N==1)/n;W=np.where(keep,N/den,0).sum();k=.984/.016
    refine=min(1,invert(invert(T+single,4*k/n,2*k*W/n**2),2*np.log(1/.004)/n,0))
    gs=[g for c in CAPS for g in geometry(frame(B,P,c),V,p,.006/6)]
    g=min(gs,key=lambda g:np.inf if g is None else cantelli(.01,n,g[2],g[3],.011)+V@g[1]/m)
    if g is None:gu=1.
    else:
        H,l,b,t,_=g;loss=0. if not l.any() else upper_mean(R2@l/n,n,.003);gu=min(1,cantelli(ustat(H,R2,R,n),n,b,t,.011)+loss)
    z=np.array([energy,refine,gu]);return z.min(),z.argmin(),*z

def main(name):
    B,p,mu,raw=models(name);out=[]
    cases=[('actual',mu,raw)]+[(sc,mm,None) for sc,mm in build(B,p,mu)]
    for i,(sc,mu,raw) in enumerate(cases):
        for n,m in [(4096,65536),(16384,262144)]:
            seed=202612150+100000*(i-1)+n+m+sum(map(ord,name)) if i else 202612160+n+m+sum(map(ord,name));rng=np.random.default_rng(seed);q=true_gap(B,p,mu)
            for j in range(50):
                P=rng.multinomial(4096,p);V=rng.multinomial(m,p);N,R,R2=sample(rng,n,p,mu,raw);u,which,eu,ru,gu=portfolio(B,P,V,N,R,R2,p);out.append((name,sc,n,m,seed,j,q,u,which,eu,ru,gu))
        print('done',name,sc,flush=True)
    pd.DataFrame(out,columns='geometry scenario n m seed rep true_gap U selected energy_U refinement_U geometry_U'.split()).to_csv(os.path.join(os.path.dirname(__file__),f'portfolio_{name}.csv'),index=False)
if __name__=='__main__':
    import sys;main(sys.argv[1])
