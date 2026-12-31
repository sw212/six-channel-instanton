# 06V-XLI: Exact angular aperture of the charge-two merger locus
from sympy import symbols,Poly,expand,diff,sqrt,simplify
import numpy as np
from scipy.optimize import brentq
q,t,S,x=symbols("q t S x");X=1-S;Y=S*(1-t)
D=(q+1)**2-(q-1)**2*Y-4*X;M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X*X+(2*q*q+16*q+22)*X+(q+1)**2
d=D.subs(S,1);m=M.subs(S,1);r=(4*M*D.diff(S)-D*M.diff(S)).subs(S,1);k=4*m*d.diff(t)-d*m.diff(t)
P=Poly(expand(4*d*d*m*m-4*d*m*r-t*(1-t)*k*k),t)
got=Poly(sum(a*x**i*(1+x)**(5-i) for (i,),a in P.terms()),x)
coeff=[9216*q**5*(q*q-6),1280*q**4*(18*q**3-9*q*q-108*q-53),64*q**3*(261*q**4-360*q**3-2218*q*q-2120*q-571),-48*q*q*(q+1)**2*(3*q**4-48*q**3+462*q*q+680*q+231),-16*q*(q+1)**4*(9*q**3+28*q*q+221*q+118),-4*(q+1)**6*(q*q+14*q+37)]
assert all(expand(got.nth(i)-v)==0 for i,v in enumerate(coeff));assert simplify((-diff(coeff[0],q)/coeff[1]).subs(q,sqrt(6))-432/sqrt(535)**2)==0
from sympy import lambdify
cs=lambdify(q,coeff,'numpy')
def aperture(qq):
 c=cs(qq);p=lambda x:np.polynomial.polynomial.polyval(x,c)
 return np.arctan(np.sqrt(brentq(p,0,5,xtol=5e-15)))
def inv(w,z,q):
 X=1-w*w-z*z;Y=w*w
 D=(q+1)**2-(q-1)**2*Y-4*X;M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X*X+(2*q*q+16*q+22)*X+(q+1)**2
 return D/M**.25
count=0
for qq in np.linspace(np.sqrt(6)+.0001,2.9999,13):
 angle=aperture(qq)
 for phi in list(np.linspace(0,np.pi/2,111))+[angle-.00002,angle+.00002]:
  n=np.array([np.cos(phi),np.sin(phi)]);d=1e-6
  g=np.array([(np.log(inv(*(n+d*e),qq))-np.log(inv(*(n-d*e),qq)))/(2*d) for e in np.eye(2)])
  assert bool(n@g+np.linalg.norm(g)<1)==bool(phi<angle);count+=1
for delta in (1.e-4,1.e-5,1.e-6):assert abs(aperture(np.sqrt(6)+delta)/np.sqrt(delta)-np.sqrt(432/535))<.001
print('Exact quintic coefficient and 432/535 aperture derivative identities.')
print(count,'independent raw-density angular decisions and three near-threshold asymptotic checks.')

from sympy import Rational, factor
# Positivity of each normalized derivative: Mobius q=(2+3v)/(1+v)
# maps v>0 onto the larger rational interval (2,3).
v=symbols("v",positive=True)
for a in coeff:
    n=diff(a/q**7,q).together().as_numer_denom()[0]
    n=Poly(n,q)
    ts=Poly(sum(b*(2+3*v)**j*(1+v)**(n.degree()-j) for (j,),b in n.terms()),v)
    assert all(z>0 for z in ts.all_coeffs())
lim=1408*x**5+15312*x**4+36288*x**3+26109*x**2-2835*x-6561
assert expand(got.as_expr().subs(q,3)+1024*lim)==0
assert lim.subs(x,Rational(4191,10000))<0<lim.subs(x,Rational(4192,10000))
print('Six exact coefficient-derivative positivity certificates and a rational endpoint bracket.')

# Independent optimizer check: both sides of the endpoint, without using the
# quintic when constructing the supporting velocity. For feasible velocities
# solve the original disk problem against continuous constrained optimization.
from scipy.optimize import minimize
def disk_G(y,Q):
 w,z=y; X=1-w*w-z*z;Y=w*w
 D=(Q+1)**2-(Q-1)**2*Y-4*X
 M=(Q+1)**2+(2*Q**2+16*Q+22)*X+4*X**2+(10*Q**2-2)*Y+(-2*Q**2+16*Q-22)*X*Y+(Q-1)**2*Y**2
 return D/M**.25
total=0
for Q in (2.48,2.55,2.72,2.91,2.99):
 phi0=aperture(Q)
 for f in (.12,.48,.85,1.07,1.3):
  p=f*phi0;n=np.array([np.cos(p),np.sin(p)])
  g=np.imag([np.log(disk_G(n+1j*1e-20*e,Q)) for e in np.eye(2)])/1e-20
  if f>1:
   assert np.linalg.norm(g)+n@g>1
   continue
  tau=.13*(1-n@g-np.linalg.norm(g))
  b=(g+tau*n)/(1-n@g-tau)
  assert np.linalg.norm(b)<1
  obj=lambda y:-(1+b@y)/disk_G(y,Q)
  op=minimize(obj,.4*n,method='SLSQP',constraints=[dict(type='ineq',fun=lambda y:1-y@y)],options={'ftol':1e-13,'maxiter':200})
  assert abs(op.fun-obj(n))<2e-9 and np.linalg.norm(op.x-n)<3e-5
  total+=1
print(total,'fresh continuous disk optimizations of the finite boost supplied by the boundary condition; ten infeasible exterior contacts checked.')


# 06V-XLII: A single-core zoom maximizes the limiting fractional curvature moment
# Round four-volume is normalized to one. Integrate in log stereographic
# radius s=log|X| and the first S^3 coordinate u with weight sqrt(1-u^2).
import numpy as np
from scipy.special import roots_jacobi
from scipy.integrate import quad
from math import log,cosh,tanh,pi
nodes,weights=roots_jacobi(26,.5,.5);weights=weights/sum(weights)
def density(s,lam,lk):
 q=1+2*lam**2/(1+np.sqrt(1+lam**2))
 z=s+lk;r=1/cosh(z);Y=r*r*nodes**2;X=tanh(z)**2
 M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
 H=lam*lam+r*r-(q-1)**2*Y/4
 return 12*(q+1)**2*lam**4*M/(3*(q+3)**2*H**4)*(cosh(s)*r)**4
def moment(lam,p,lk,part='all'):
 a,b=-64,64
 if part=='first':b=-lk
 if part=='second':a=-lk
 pts=sorted(set(z for z in [0,-lk,log(lam/2)-lk,log(2/lam)-lk] if a<z<b))
 return quad(lambda s:.75*cosh(s)**(-4)*np.dot(weights,density(s,lam,lk)**p),a,b,points=pts,epsabs=4e-11,epsrel=2e-10,limit=350)[0]
N=0
for lam in (.1,.01,.001,.0001):
 for lk in (0,log(lam/2),log(lam/2)+.7):
  for side in ('first','second'):
   assert abs(moment(lam,1,lk,side)-3)<1e-8;N+=1
print(N,'hemisphere energy calibrations in balanced, centered-core and displaced-scale gauges (mean energy 3 on each restricted measure).')
for p in (.25,.5,.75):
 at=[]
 for lam in (.1,.01,.001,.0001):
  b=moment(lam,p,0)/6**p
  z=moment(lam,p,log(lam/2))/3**p
  at.append([b,abs(z-1)])
 assert np.all(np.diff(np.array(at),axis=0)<0)
 assert at[-1][0]<.005 and at[-1][1]<.001
print('24 full fractional-moment integrals for three exponents across four scales in balanced and single-core zoom gauges.')
for R in (.05,.5,1.,3.,12.):
 vv=density(log(R),1e-5,log(.5e-5))
 assert np.max(abs(vv-3))<1.2e-7
print('Five anisotropic raw-density flat-core comparisons: the stereographic dilation factor is lambda/2 and the limiting round density is 3.')

