"""Interval certificate. Run python3 verify_transports.py. Requires mpmath, numpy."""
from itertools import combinations
import numpy as np
from mpmath import iv
iv.dps=35
R=iv.mpf
C=iv.mpc
I=C(0,1)
def conj(z):return C(z.real,-z.imag)
def rat(a,b):return R(int(a))/int(b)
def box(a,r): return a+R([-1,1])*r
def mag(v):return abs(v).b
def mid(v):return float(v.mid)
def strict(v):return v.a>0 or v.b<0
def dot(x,y):return sum((a*b for a,b in zip(x,y)),R(0))
def inn(x,y):return dot([conj(a) for a in x],y)
def mul(M,x):return [dot(r,x) for r in M]
def T(M):return list(zip(*M))
def delete(x,k):return [v for i,v in enumerate(x) if i!=k]
def unit(x):return [a/iv.sqrt(sum((abs(v)**2 for v in x),R(0))) for a in x]
def det(M):
    if len(M)==1:return M[0][0]
    return sum(((-1)**i*M[0][i]*det([delete(r,i) for r in M[1:]]) for i in range(len(M))), R(0))
def norm(M):return max(sum(mag(z) for z in r).b for r in M)
def pre(M):return [[R(float(y)) for y in row] for row in np.linalg.inv([[mid(z) for z in row] for row in M])]
def err(P,M):return [[(1 if i==j else 0)-dot(r,c) for j,c in enumerate(T(M))] for i,r in enumerate(P)]
def inside(a,b):return a.a>b.a and a.b<b.b
def coqs(w):
 a,b,h,k,c=w
 return [a*a-b*b+2*a*c+h*h-k*k, 2*a*b-2*b*c-2*h*k,4*(a*h-b*k)]
def covals(w):
 Q=coqs(w);p=w[2:]
 return [p[0]*Q[j]-p[j]*Q[0] for j in (1,2)]
def coder(w,h):
 a,b,p,q,c=w; A,B,P,Q,C_=h
 f=coqs(w)
 df=[2*(a*A-b*B+a*C_+A*c+p*P-q*Q),
     2*(a*B+A*b-b*C_-B*c-p*Q-P*q),
     4*(a*P+A*p-b*Q-B*q)]
 return [P*f[j]+p*df[j]-h[2+j]*f[0]-w[2+j]*df[0] for j in (1,2)]
F=[[1,I,0],[0,0,1],[1,-I,0],[0,0,0]]
D=[[1,I,0,0,0],[0,0,1,I,0],[0,0,0,0,1],[0,0,1,-I,0]]
F=[[v if hasattr(v,"_mpci_") else C(v) for v in r] for r in F]; D=[[v if hasattr(v,"_mpci_") else C(v) for v in r] for r in D]
def quat(q):
 a,b,c=unit(q)
 return [[0,a,b,c],[-a,0,conj(c),-conj(b)],[-b,-conj(c),0,conj(a)],[-c,conj(b),-conj(a),0]]
def jc(O,v): return mul(O,[conj(z) for z in v])
def init(q,rev):
 if rev:q=[-q[0],q[1],-conj(q[2])]
 return quat(q)
roots=[(( -4106904593441,1526450598492,10**13),(10**13,-1411759723833,7262008197395,-145935558088,7157715475329)),
       ((3464303943325,-2353613149984,10**13),(10**13,-3778214217962,-6621933777631,496392546524,6547879183617)),
       ((10**13,-8091790583271,-2611001961029),(2068790857353,-6421249278513,10**13,-3759195625436,-4653729340796))]
A=[C(3441,5994),C(5285,-4722),C(-720,1215)];B=[C(4127,5416),C(5084,-4459),C(-2562,-1161)]
g=[C(1),C(rat(1,2),iv.sqrt(3)/2),C(-rat(1,2),iv.sqrt(3)/2),C(-1),C(-rat(1,2),-iv.sqrt(3)/2),C(rat(1,2),-iv.sqrt(3)/2)]
W=[[g[(i*j)%6]/iv.sqrt(6) for j in range(2,6)] for i in range(6)]
mu=[C(rat(5,8),rat(2,8)),C(-rat(3,4),rat(1,4)),C(rat(1,8),-rat(3,8))]
def components(vs):return [vs[0].real,vs[1].real,vs[0].imag,vs[1].imag]
def lines(O,x):
 n=mul(F,x)
 return [n,jc(O,n)]
def loc(O,x,w,kx,kw):
 n,y=lines(O,x); tw=mul(D,w)
 val=components([inn(n,tw),inn(y,tw)])+covals(w)
 wcols=[components([inn(n,z),inn(y,z)])+coder(w,[R(int(i==k)) for i in range(5)]) for k,z in enumerate(T(D)) if k!=kw]
 xcols=[components([inn(z,tw),inn(jc(O,z),tw)])+[R(0),R(0)] for k,z in enumerate(T(F)) if k!=kx]
 return val,T(wcols+xcols)
def testroot(O,idx):
 rawx,raww=roots[idx];kx=rawx.index(10**13);kw=raww.index(10**13)
 x0=[rat(a,10**13) for a in rawx];w0=[rat(a,10**13) for a in raww]
 bx=[[ -41069046,15264506,10**8],[34643039,-23536131,10**8],[10**8,-80917906,-26110020]][idx]
 xwide=[box(rat(value,10**8),rat(int(k!=kx),10**5)) for k,value in enumerate(bx)]
 rW=rat(1,1000)
 wwide=[box(v,rW*int(k!=kw)) for k,v in enumerate(w0)]
 f0,j0=loc(O,x0,w0,kx,kw);P=pre(j0)
 J=loc(O,xwide,wwide,kx,kw)[1];E=err(P,J)
 # Exclude normalized tangent directions outside wwide for ANY curved root with x inside xwide.
 Pa=pre([r[:4] for r in j0[:4]])
 Ea=err(Pa,[r[:4] for r in J[:4]]);e=norm(Ea)
 assert e<.5
 rem=mul(Pa,loc(O,xwide,w0,kx,kw)[0][:4])
 assert max(map(mag,rem)) < rW.a*(1-e)
 assert norm(E)<.5
 # Tight Krawczyk existence. Wide uniqueness follows from preceding uniform contraction Jacobian.
 tiny=rat(1,10**10)
 xx=[box(v,tiny*int(k!=kx)) for k,v in enumerate(x0)]
 ww=[box(v,tiny*int(k!=kw)) for k,v in enumerate(w0)]
 Et=err(P,loc(O,xx,ww,kx,kw)[1]);et=norm(Et)
 assert max(map(mag,mul(P,f0))) < tiny.a*(1-et)
 assert all(inside(a,b) for i,(a,b) in enumerate(zip(xx,xwide)) if i!=kx)
 return xx,ww,kx,kw,round(float(norm(E)),6)
def quadratic_check(fun):
 f0,fh,f1=[fun(rat(i,2)) for i in range(3)]
 b=[f0,2*fh-(f0+f1)/2,f1]
 def sub(b,depth):
  if min(a.a for a in b)>0 or max(a.b for a in b)<0:return min(min(abs(float(a.a)),abs(float(a.b))) for a in b)
  assert depth<12
  a,m,c=b
  left=(a+m)/2;right=(m+c)/2;centre=(left+right)/2
  return min(sub([a,left,centre],depth+1),sub([centre,right,c],depth+1))
 return sub(b,0)
def hessian(Drows,nn):
 # Complementary-minor Cauchy-Binet: det of quadratic on nullspace, times det(D D^T).
 res=R(0);volume=R(0)
 for i,j in combinations(range(6),2):
  d=det([[v for k,v in enumerate(row) if k not in (i,j)] for row in Drows])
  volume+=d**2
  res+=nn[i]*nn[j]*d**2
 return res/volume
for idx,sd in enumerate([rat(14,100),R(1),R(1)]):
 O=init([a+(b-a)*sd for a,b in zip(A,B)],idx!=1)
 x,w,kx,kw,wide=testroot(O,idx)
 n=unit(mul(F,x));ell=[-z for z in unit(mul(D,w))];Y=jc(O,n);Z=jc(O,ell)
 def moved(t):
  m=mu[idx]*t
  y=[a+m*b for a,b in zip(Y,Z)];z=[b-conj(m)*a for a,b in zip(Y,Z)]
  return [[y[i]*n[j]-n[i]*y[j]+z[i]*ell[j]-ell[i]*z[j] for j in range(4)] for i in range(4)],y
 def angular(t):return det([r[:4] for r in loc(moved(t)[0],x,w,kx,kw)[1][:4]])
 def jacobian(t):return det(loc(moved(t)[0],x,w,kx,kw)[1])
 ag=quadratic_check(angular);jac=quadratic_check(jacobian)
 nn=[a.real for a in mul(W,n)]
 def rd(t):
  vv=mul(W,moved(t)[1])
  return [nn,[z.real for z in vv],[z.imag for z in vv],[R(1)]*6]
 # Find fixed nonzero minor(s) of the real rank-three singular angular system on successive dyadic pieces.
 def rankcheck(a,b,depth=0):
  dr=rd(R([a,b]))
  for sites in combinations(range(6),4):
   if strict(det([[r[k] for k in sites] for r in dr])):return
  assert depth<20
  m=(a+b)/2;rankcheck(a,m,depth+1);rankcheck(m,b,depth+1)
 rankcheck(0.,1.)
 h0=hessian(rd(R(0)),nn);h1=hessian(rd(R(1)),nn)
 assert h0.a>0 and h1.b<0
 # Real rank-two projection N_f -> ell, i.e. d*=1.
 proj=[inn(z,ell) for z in T(F)]
 assert any(strict(proj[i].real*proj[j].imag-proj[i].imag*proj[j].real) for i,j in combinations(range(3),2))
 A_,B_,C_,D_,E_=w
 coeff=[C(0),C(A_,B_),C(C_,D_),C(E_),C(C_,-D_),C(A_,-B_)]
 th=[sum((g[(i*j)%6]*c for j,c in enumerate(coeff)),C(0)).real for i in range(6)]
 assert all(strict(th[i]-th[j]) for i,j in combinations(range(6),2))
 st=det([[R(1),z.real,z.imag,u,z.real*u,z.imag*u] for u,z in zip(th,g)])
 assert strict(st) and strict(w[2])
 print(idx,'wide-Kraw',wide,'angular/J min',ag,jac,'H0,H1',mid(h0),mid(h1),'struct',mid(st),flush=True)
 # Tangent nullspace of Drows at saddle projects to two complex-independent W directions.
 assert all(strict(v) for v in nn) # no physical coordinate zero anywhere in the transport
 for endpoint in [R(1),rat(1,2)]:
  drows=rd(endpoint); success=False
  for piv in combinations(range(6),4):
   m0=[[r[k] for k in piv] for r in drows];d0=det(m0)
   if not strict(d0):continue
   dirs=[]
   for k in [k for k in range(6) if k not in piv]:
    v=[R(0)]*6;v[k]=d0
    for a,j in enumerate(piv):
     v[j]=-det([[r[k] if b==a else r[c] for b,c in enumerate(piv)] for r in drows])
    dirs.append([inn(col,v) for col in T(W)])
   for a,b in combinations(range(4),2):
    z=dirs[0][a]*dirs[1][b]-dirs[0][b]*dirs[1][a]
    if strict(z.real) or strict(z.imag):success=True;break
   if success:break
  assert success
 # Determinant numerator has degree <=4. Descartes in the Bernstein basis counts switches.
 def hnum(t):
  drows=rd(t)
  return sum((nn[i]*nn[j]*det([[a for k,a in enumerate(r) if k not in (i,j)] for r in drows])**2 for i,j in combinations(range(6),2)),R(0))
 from fractions import Fraction
 from math import comb
 M=[]
 for j in range(5):
  t=Fraction(j,4)
  M.append([Fraction(comb(4,k))*t**k*(1-t)**(4-k) for k in range(5)]+[Fraction(int(j==k)) for k in range(5)])
 for k in range(5):
  d=M[k][k];M[k]=[v/d for v in M[k]]
  for j in range(5):
   if j!=k:
    d=M[j][k];M[j]=[v-d*w for v,w in zip(M[j],M[k])]
 vals=[hnum(rat(i,4)) for i in range(5)]
 bern=[dot([rat(u.numerator,u.denominator) for u in row[5:]],vals) for row in M]
 assert all(strict(v) for v in bern)
 signs=[bool(v.a>0) for v in bern]
 assert sum(a!=b for a,b in zip(signs,signs[1:]))==1
 lo=R(0);hi=R(1)
 for it in range(13):
  m0=(lo+hi)/2; v=hnum(m0)
  assert strict(v)
  if v.a>0:lo=m0
  else:hi=m0
 print('single Hessian switch',float(lo.a),float(hi.b),'Bernstein signs',signs,flush=True)
 # A shorter endpoint t=1/2 is already a saddle and retains strict original mass plateaux.
 half=rat(1,2)
 hhalf=hessian(rd(half),nn)
 assert hhalf.b<0
 kk=1 if idx==1 else 2
 masses=[]
 for ix in range(64):
  t=R([ix/128,(ix+1)/128]); y=moved(t)[1]
  masses.append(abs(n[kk])**2+abs(y[kk])**2/(1+(abs(mu[idx])*t)**2))
 mlo=min(float(z.a) for z in masses);mhi=max(float(z.b) for z in masses)
 assert max(z.b for z in masses)<rat(31,100) if idx==0 else min(z.a for z in masses)>rat(67,100)
 print('half endpoint, mass window',mid(hhalf),mlo,mhi,flush=True)
