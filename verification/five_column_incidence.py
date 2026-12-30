#!/usr/bin/env python3
import numpy as np
from itertools import combinations
rng=np.random.default_rng(18816)
num=0;numh=0
for m in (2,3,4,5,11):
 for k in range(13):
  C=np.exp(1j*rng.uniform(-np.pi,np.pi,(m,5)))
  for a,b in combinations(range(5),2):
   pair=C[:,[a,b]]; gram=pair.conj().T@pair
   val=m-abs(gram[0,1]); assert abs(np.linalg.svd(pair,compute_uv=False)[-1]**2-val)<1e-10
   p=gram[0,1].conjugate()/abs(gram[0,1]) if abs(gram[0,1])>0 else 1
   assert abs(np.linalg.norm(pair[:,0]-p*pair[:,1])**2-2*val)<1e-10
   num+=1
  _,sv,Vh=np.linalg.svd(C,full_matrices=True); V=Vh.conj().T
  # Constant optimizer living in bottom four-plane; one Hopf pole includes v_2.
  residual=[]
  for z in range(17):
   a,b=(rng.normal(size=2)+1j*rng.normal(size=2)) if z else (0,0)
   W=np.vstack((np.eye(2),[[a,b],[-np.conjugate(b),np.conjugate(a)]]))/np.sqrt(1+abs(a)**2+abs(b)**2)
   K=V[:,1:]@W; assert np.linalg.norm(K.conj().T@K-np.eye(2))<1e-11
   residual.append(np.linalg.norm(C@K,2));numh+=1
  assert abs(max(residual)-sv[1])<1e-10
print(num,'phase-pair Gram/distance identities;',numh,'quaternionic-Hopf sample planes; all 65 constant-matrix maxima attain sigma_2 at a pole.')
print('Topological incidence and signed count are proved analytically, not inferred from sampling.')

# Independent transverse calibration in real coordinates: chart coordinates
# (ar,ai,br,bi,wr,wi), projection entries (wr,wi,ar,ai,-br,bi).
# Determinants are computed exactly by the permutation formula.
from itertools import permutations,product
def perm_sign(p):
 return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def det(A):
 from math import prod
 return sum(perm_sign(p)*prod(a[p[i]] for i,a in enumerate(A)) for p in permutations(range(len(A))))
def signed_perm(order,signs):
 return [[signs[i]*int(order[i]==j) for j in range(len(order))] for i in range(len(order))]
assert det(signed_perm([4,5,0,1,2,3],[1,1,1,1,-1,1]))==-1
assert det(signed_perm([0,1,2,3],[1,-1,1,-1]))==1
print('Signed zero index -1 and Hopf Euler charge +1 from independent integer determinants.')
# Exact enumeration of diagonal squared spectra: the largest pair minimum
# and the smallest four-space maximum both equal eigenvalue number two;
# smallest pair maximum equals number four. Includes M=1 and zero matrix.
n=0
from itertools import combinations_with_replacement
for raw in combinations_with_replacement(range(7),5):
 e=raw[::-1];pairs=list(combinations(e,2));quads=list(combinations(e,4))
 assert max(map(min,pairs))==min(map(max,quads))==e[1]
 assert min(map(max,pairs))==e[3];n+=1
print(n,'exact repeated/zero-spectrum constant-matrix extrema calibrations.')
