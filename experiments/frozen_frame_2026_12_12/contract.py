"""Basic input guards and fail-closed checks (not software verification)."""
from frozen_frame import direct,alternatives,F
import numpy as np
B=np.array([[1,-1],[1,1]],np.int64);N=np.array([10,10],np.int64);V=np.zeros(2,np.int64);R=V.copy();R2=N.copy();cases=0
for f in [direct,alternatives]:
 for a in [(B.astype(float),N,V,R,R2,2),(B,N.astype(float),V,R,R2,2),(B,N,V,R,np.array([-1,1]),2),(B,N,V,R,R2,0),(B,N,V,np.array([11,0]),R2,2)]:
  try:f(*a,RS=1)
  except ValueError:cases+=1
  else:raise AssertionError('invalid input accepted')
 for b,n,v,r,r2,l in [(B,N,V,R,R2,1),(B,np.array([20,0]),V,R,np.array([20,0]),2),(B,np.array([1,0]),V,R,np.array([1,0]),2)]:
  out=f(b,n,v,r,r2,l,RS=1);assert out[0]==out[1]==F(1);cases+=1
print('passed',cases,'guard/fallback cases')
