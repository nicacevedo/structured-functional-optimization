"""Verify exact expected task-family gain and moment summary for nested spaces."""
import numpy as np

def main():
    rng=np.random.default_rng(20261204); worst=0.; maxmean=0.; count=0
    for _ in range(400):
        n,p,q,T=25,7,3,31
        W=np.linalg.qr(rng.normal(size=(n,p+1)))[0]; C=W[:,:p];v=W[:,p]
        A=rng.normal(size=(n,q));m=rng.normal(size=n);d=rng.normal(size=(q,T));B=A.T@C;G=B@B.T;h=C.T@m;c=d-(B@h)[:,None]
        a=A.T@v;b=v@m; lam=np.linalg.solve(G,c)
        exact=.5*(b+a@lam)**2/(1+a@np.linalg.solve(G,a))
        before=.5*(m@m-h@h+np.sum(c*lam,axis=0)); C2=W;B2=A.T@C2;h2=C2.T@m;c2=d-(B2@h2)[:,None]
        after=.5*(m@m-h2@h2+np.sum(c2*np.linalg.solve(B2@B2.T,c2),axis=0))
        L=np.vstack([np.ones(T),lam]);M=L@L.T/T;z=np.r_[b,a];av=.5*z@M@z/(1+a@np.linalg.solve(G,a));worst=max(worst,np.max(np.abs(before-after-exact)));maxmean=max(maxmean,abs(av-exact.mean()));count+=T
    print('cases 400, individual tasks',count,'max absolute direct gain error',worst,'max mean error',maxmean)
    assert worst<1e-9 and maxmean<1e-9
if __name__=='__main__':main()
