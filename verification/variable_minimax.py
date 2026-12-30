#!/usr/bin/env python3
import numpy as np
from itertools import combinations
rng=np.random.default_rng(212618)
# Verify the local transport formula on random pairs of nearby rank-two projections.
P0=np.diag([1.,1.,0.,0.,0.]);I=np.eye(5)
n=0
for eps in [.0001,.01,.03,.1,.4]:
 for trial in range(36):
  G=rng.normal(size=(5,5))+1j*rng.normal(size=(5,5));H=(G+G.conj().T)/2
  v,Q=np.linalg.eigh(H); V=(Q*np.exp(1j*eps*v))@Q.conj().T
  P=V@P0@V.conj().T;W=P@P0+(I-P)@(I-P0)
  u,s,vh=np.linalg.svd(W);U=u@vh
  assert np.linalg.norm(U@U.conj().T-I)<1e-11 and np.linalg.norm(U@P0@U.conj().T-P)<1e-11
  n+=1
print(n,'independent projector-polar transports.')
# Test charge insertion numerically in local four-plane with true varying field;
# exterior bottom two equal 2, maximum of local insertion tends to 2.
N=0
for eps in [.2,.03,.001,.00002]:
 for z in range(40):
  a,b=rng.normal(size=2)+1j*rng.normal(size=2)
  Y=np.vstack((np.eye(2),[[a,b],[-b.conjugate(),a.conjugate()]]))/np.sqrt(1+abs(a)**2+abs(b)**2)
  f=rng.uniform(0,eps); C=np.diag([4,2+f,2+f/2,2,2])
  K=np.vstack((np.zeros((1,2)),Y));cost=np.linalg.norm(C@K,2)
  assert 2-1e-12<=cost<=2+eps
  assert np.linalg.matrix_rank(C.T@C-4*np.eye(5),tol=1e-14)==3
  N+=1
print(N,'shrinking-ball variable-matrix upper-bound and exact nullspace fixtures.')
print('The clutching number, incidence obstruction, infimum equality and nonattainment are analytic, not numerical.')
# Independent check: rectangular fields in moving right singular bases,
# retaining repeated singular values and domain zero padding.
n=0
for vals,rows in [([7,5,3,2,1],8),([4,2,2,2,2],5),([4,2,2,0,0],3),([3,0,0,0,0],1),([0]*5,2)]:
 for j in range(41):
  def unitary(d):
   a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
   return np.linalg.qr(a)[0]
  U,V=unitary(rows),unitary(5)
  T=np.zeros((rows,5))
  for i in range(min(rows,5)):T[i,i]=vals[i]
  C=U@T@V.conj().T
  A=unitary(5)[:,:2]
  assert np.linalg.norm(C@A,2)>=vals[3]-1e-11
  assert abs(np.linalg.norm(C@V[:,3:],2)-vals[3])<1e-11
  assert abs(np.linalg.norm(C@V[:,1:],2)-vals[1])<1e-11
  K=V[:,1:]@unitary(4)[:,:2]
  assert np.linalg.norm(C@K,2)<=vals[1]+1e-11
  # A plane sharing one vector with the top two directions.
  K=np.column_stack((V[:,:2]@unitary(2)[:,0],V[:,2:]@unitary(3)[:,0]))
  assert np.linalg.norm(C@K,2)>=vals[1]-1e-11
  n+=1
print(n,'moving-basis rectangular, tied, deficient, and zero-spectrum plane fixtures (five checks each).')
