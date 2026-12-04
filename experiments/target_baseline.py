"""Revisit previous hierarchy pilot with projection of the full quadratic optimum."""
from coarse_pilot import np,S,dp,all_errors,refit,error,N,K

def main():
    rng=np.random.default_rng(19); total_opt=0; cert=0; total=0
    for strength in [.1,1,10,100]:
        for aligned in [False,True]:
            rows=[]
            for _ in range(30):
                b=rng.normal(size=N);a=(b+.2*rng.normal(size=N) if aligned else rng.normal(size=N))*strength/np.sqrt(N)
                x=-b+a*(a@b)/(1+a@a);A=a[:,None]
                full=-.5*b@x; optE=np.min(all_errors(x,A,1.,S[K]));optG=full-optE
                ix=dp(x*x,K);w=refit(x,A,1.,ix);E=error(x,A,1.,w);G=full-E
                LB=.5*(x@x-np.sum(x[ix]**2)); assert LB<=optE+1e-8 and E>=optE-1e-8
                rows.append([G/optG,E/optE,(E-LB)/E, (full-LB-optG)/optG])
            z=np.array(rows); nopt=np.sum(z[:,0]>=1-1e-8);nc=np.sum(z[:,2]<=.05);total_opt+=nopt;cert+=nc;total+=len(z)
            print(strength,aligned,'median gain/error/certgap/uppergap',np.round(np.median(z,axis=0),6),'worst gain',round(z[:,0].min(),6),'optimal',nopt,'cert <=5%',nc)
    print('total optimum',total_opt,'/',total,'cert gap <=5%',cert,'/',total)
if __name__=='__main__':main()
