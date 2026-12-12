"""Reference paired action interval. Integer prediction/correction grid, rational bounds.
Caller verifies frozen full frame, global caps, response quantization and iid/SRS design.
Only the two-sided interval is jointly 95%; the one-sided comparator is separate.
"""
from fractions import Fraction as F
import numpy as np
from verified_pooled import sqrt_up,log_up,bounded_kl
from shared import shared, finite_deterministic
RS=65536
ERR=F(1,2*RS)+F(1,1<<52)

def aggregate(Z,N,Y,Rlo,Rhi):
    B,idx=np.unique(Z,axis=0,return_inverse=True);out=[]
    for a in (N, Y*Rhi+(N-Y)*Rlo,Y*Rhi*Rhi+(N-Y)*Rlo*Rlo):
        z=np.zeros(len(B),np.int64);np.add.at(z,idx,a);out.append(z)
    ix=out[0]>0;return B[ix],*[z[ix] for z in out]

def round_ratio(x,b):
    # nearest integer, exact ties toward +infinity, absolute error <= 1/2
    return np.array([(2*int(y)*RS+b)//(2*b) for y in x],np.int64)

def gap_upper(Z,N,Y,lo,hi,v,L,b,delta,P=None):
    if b<=0:raise ValueError('positive global residual cap required')
    a=lo-v;h=hi-v
    if max(max(abs(a),default=0),max(abs(h),default=0))>b:raise ValueError('cap violation')
    Q0=round_ratio(a,b);Q1=round_ratio(h,b)
    B,C,R,R2=aggregate(Z,N,Y,Q0,Q1);M=F(b,RS)
    o=shared(B,C,np.zeros_like(C),R,R2,L,total=delta,P=P,quad=False,rounding=ERR/M+F(1,2*RS))
    # shared() caps at 1; b must dominate true residual as well as the rounded residual.
    return M*M*o['portfolio']

def scalar_interval(N,Y,z0,z1,lower,upper,delta,P=None,srs_method="kl"):
    """One-sided failure allocation delta per tail; iid EB or uniform SRS KL.
    Inputs are integer squared-loss numerators over RS**2. No signed overflow.
    """
    n=int(sum(N));den=RS*RS
    if not(n>=2 and lower<=upper and all(lower<=int(z)<=upper for z in list(z0)+list(z1))):raise ValueError('scalar cap/count contract')
    S=sum(int(k)*int(a)+int(y)*(int(b)-int(a)) for k,y,a,b in zip(N,Y,z0,z1));S2=sum((int(k)-int(y))*int(a)**2+int(y)*int(b)**2 for k,y,a,b in zip(N,Y,z0,z1));x=F(S,n*den);W=F(upper-lower,den)
    if W==0:return x,x
    if P is None:
        var=F(n*S2-S*S,n*(n-1)*den**2);l=log_up(2/delta);pen=sqrt_up(2*var*l/n)+7*W*l/(3*(n-1));return max(F(lower,den),x-pen),min(F(upper,den),x+pen)
    if not(n<=P):raise ValueError('invalid sampling fraction')
    if srs_method=='kl':
        norm=(x-F(lower,den))/W;ll=F(lower,den)+W*bounded_kl(norm,n,delta,False);uu=F(lower,den)+W*bounded_kl(norm,n,delta,True)
    elif srs_method=='variance':
        # Fixed center zero; validate second moment, then use one-sided Bernstein.
        # SRS mgf <= iid mgf for scalar sums; complement when n>P/2.
        B=max(abs(lower),abs(upper));B2=F(B*B,den*den)
        q=bounded_kl(F(S2,n*B*B),n,delta/2,True)
        v=min(W*W/4,B2*q,F(S2,P*den*den)+F(P-n,P)*B2)
        ell=log_up(2/delta);tv=F(min(n,P-n),n*n)*ell
        pen=sqrt_up(2*v*tv)+W*ell/(3*n) if n<P else F(0)
        ll,uu=x-pen,x+pen
    else:raise ValueError('unsupported SRS method')
    return max(ll,F(n,P)*x+F(P-n,P)*F(lower,den)),min(uu,F(n,P)*x+F(P-n,P)*F(upper,den))

def action(Z,N,Y,lo,hi,v,g,L,caps=None,P=None,delta=F(1,20),srs_method="kl"):
    """Binary response counts or exact point residuals (lo=hi, Y=0).
    caps=None means arrays enumerate allowable domain, not merely observed rows.
    caps=(absolute v, absolute g, absolute (g-v)) in integer grid units otherwise.
    Distinct SRS row IDs and frozen actions must be enforced upstream.
    """
    Z=np.asarray(Z);arr=list(map(np.asarray,(N,Y,lo,hi,v,g)))
    if Z.ndim!=2 or Z.dtype.kind not in 'iu' or not Z.shape[1] or any(a.ndim!=1 or a.dtype.kind not in 'iu' or len(a)!=len(Z) for a in arr):raise ValueError('integer aligned arrays required')
    if any(abs(int(x))>10**9 for a in arr for x in a):raise ValueError('input magnitude exceeds reference contract')
    if not isinstance(L,int) or L<=0 or not isinstance(delta,F) or not 0<delta<1:raise ValueError('invalid parameters')
    N,Y,lo,hi,v,g=[a.astype(np.int64) for a in arr]
    if not 2<=sum(map(int,N))<=10**7:raise ValueError('sample size outside reference contract')
    if P is not None and (not isinstance(P,int) or P<4 or sum(map(int,N))>P):raise ValueError('invalid finite population')
    if any(np.any(x) for x in (N<0,Y<0,Y>N,abs(lo)>RS,abs(hi)>RS)):raise ValueError('counts or residual invalid')
    if caps is None:
        vmax=max(abs(v));gmax=max(abs(g));hmax=max(abs(g-v));b=max(max(abs(lo-v)),max(abs(hi-v)))+1
        width=lambda a,b:(min(min(a),min(b)),max(max(a),max(b)))
    else:
        vmax,gmax,hmax=map(int,caps);b=RS+vmax+1
        if max(abs(v))>vmax or max(abs(g))>gmax or max(abs(g-v))>hmax:raise ValueError('action cap violation')
    lo,hi,v,g=[a.astype(object) for a in (lo,hi,v,g)];d0=g*g-2*lo*g;d1=g*g-2*hi*g;z0=2*lo*(v-g)+g*g-v*v;z1=2*hi*(v-g)+g*g-v*v
    if caps is None:al,au=width(d0,d1);zl,zu=width(z0,z1)
    else:
        aa=gmax*(2*RS+gmax);zz=hmax*(2*RS+vmax+gmax);al,au=-aa,aa;zl,zu=-zz,zz
    # Separate upper and paired upper, each overall 95%. Joint interval has its own allocations.
    U0=gap_upper(Z,N,Y,np.array(lo,np.int64),np.array(hi,np.int64),np.zeros(len(v),np.int64),L,RS+1,delta/2,P)
    Us=gap_upper(Z,N,Y,np.array(lo,np.int64),np.array(hi,np.int64),np.array(v,np.int64),L,int(b),delta/2,P)
    _,a=scalar_interval(N,Y,d0,d1,int(al),int(au),delta/2,P,srs_method)
    _,c=scalar_interval(N,Y,z0,z1,int(zl),int(zu),delta/2,P,srs_method)
    l,u=scalar_interval(N,Y,z0,z1,int(zl),int(zu),delta/4,P,srs_method)
    pa=2*ERR*F(int(hmax),RS);pb=2*ERR*F(int(gmax),RS)
    return dict(separate=U0+a+pb,paired=Us+c+pa,joint_lower=l-pa,joint_upper=Us+u+pa,remainder=Us,original=U0)
