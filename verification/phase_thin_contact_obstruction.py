from math import cos,sin,pi
import numpy as np
rng=np.random.default_rng(310231)
k=0
for eps in [.001,.01,.03,.08]:
 for _ in range(1500):
  # Model a normal rank-three collar over S1. The base phase winds 3 times.
  t=rng.uniform(0,2*pi);x=rng.uniform(-1,1,3);r=np.linalg.norm(x)
  if k%19==0:r=0
  g=np.exp(3j*t);u=0 if r==0 else np.sin(1/r**2)/r
  beta=r*r*g*np.exp(1j*u);rho=abs(beta);chi=np.clip(rho/eps-1,0,1)
  repaired=g*max(rho,eps)*np.exp(1j*chi*u)
  assert abs(repaired)>eps*(1-1e-12) and abs(repaired-beta)<=4*eps+1e-12
  if rho>=2*eps:assert abs(repaired-beta)<1e-12
  M=np.eye(4,dtype=complex);M[-1,0]=repaired-beta
  v=rng.normal(size=4)+1j*rng.normal(size=4);v[-1]=beta*v[0]
  assert abs((M@v)[-1]-repaired*v[0])<1e-12 and np.linalg.det(M)==1
  k+=1
print(k,'finite phase repairs with nontrivial base winding, unbounded lifted angle, zero and nonzero normal radii, plus independent shear checks.')

# Independent chart check: use arbitrary U(2) changes of frame and all graph ranks,
# not just the scalar model above. Injectivity is checked by the Gram determinant.
rng=np.random.default_rng(330601)
total=0; minratio=[]
for i in range(720):
 A=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
 U,_=np.linalg.qr(A); line=U[:,0]; slope=U[:,1]*(0 if i%3==0 else rng.uniform(.01,3))
 B=np.zeros((4,2),dtype=complex);B[1:3,0]=line;B[0,1]=1;B[1:3,1]=slope
 old=0 if i%2==0 else rng.normal()+1j*rng.normal(); B[-1,1]=old
 # use changing input bases and nudge zero compensation without altering plane topology.
 T,_=np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)));B=B@T
 p0=B[0]; n0=B[-1]; extracted=np.vdot(p0,n0)/np.vdot(p0,p0)
 assert abs(extracted-old)<1e-12
 new=old if abs(old)>.15 else .1*np.exp(1j*i)
 repaired=B.copy();repaired[-1]+=(new-extracted)*B[0]
 W=repaired[1:]; gram=np.linalg.det(W.conj().T@W)
 assert abs(gram-(abs(new)**2+np.vdot(slope,slope)))<3e-13 and gram.real>.009999
 total+=1
print(total,'independent full-frame projection and positive Gram determinant tests after unitary reparametrization.')
