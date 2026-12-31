# 06V-XLIII: A uniform fractional-moment profile on the entire conformal group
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

# A stable independent one-dimensional evaluation, also for large rapidity.
def profile(p,d):
 return quad(lambda z:.75*np.exp(p*4*(np.logaddexp(z,-z)-np.logaddexp(z+d,-z-d)))*cosh(z)**(-4),-68,68,points=sorted(set(x for x in [-d,0.] if -68<x<68)),epsabs=1e-25,epsrel=1e-10,limit=300)[0]
for p in (.12,.25,.5,.75,.81):
 s=4*p; h=.001
 assert abs((1-profile(p,h))/h**2-s*(4-s)/10)<3e-7
 for d in (.03,.9,3.,7.):
  assert abs(profile(p,d)-profile(1-p,d))<1e-12
  assert profile(p,d) > profile(p,d+.01)
 if p!=.5:
  m=min(s,4-s);exact=6/((2-m)*(3-m))
  assert abs(profile(p,17)*np.exp(m*17)/exact-1)<.001
 else:
  assert abs(profile(p,23)*np.exp(2*23)/(12*23)-1)<.06
print('Five small-rapidity quadratic coefficients, twenty reciprocal-power and monotonicity tests, and five tail calibrations.')
errs=[]
for l in (.1,.05,.02,.01,.005):
 lk=log(l/2)
 def diff(z):
  e=density(z,l,lk) if z<=-lk else np.zeros(len(nodes))
  return .75*cosh(z)**(-4)*np.dot(weights,abs(e-3))
 err=quad(diff,-58,58,points=[0,-lk,-2*lk],epsabs=2e-10,epsrel=2e-5,limit=300)[0]
 assert err<15*l*l;errs.append(err/l**2)
print('Five absolute full hemisphere density errors bounded by 15 lambda^2 (unit volume); largest rescaled value %.6f.' % max(errs))
npair=0
for l in (.06,.015,.003):
 L=log(2/l)
 for lk in (0.,-.4*L,-L,-L-.65,L+.4):
  for p in (.25,.5,.75):
   d=min(abs(lk+L),abs(lk-L))
   true=moment(l,p,lk)/3**p
   assert abs(true-profile(p,d))<= (10*l*l)**p +profile(p,L)
   npair+=1
print(npair,'whole-density gauge comparisons against the nearer template, including balanced, drifting, matched and biased zooms.')

# Exact check of the radial ODE's boundary derivative using coth relations.
import sympy as sy
S,C,t,spow=sy.symbols('S C t spow')
B=C+t*S;Bd=S+t*C;w=1-t*t
# Multiply the pointwise identity by sinh(d) B^(s+2) / (s w).
ode=(spow+1)*S*Bd**2-S*B**2-4*C*B*Bd+(4-spow)*S*B**2
div=-4*t*B-(spow+1)*S*w
assert sy.rem(sy.expand(ode-div),C**2-S**2-1,C)==0
print('Exact spherical-profile ODE boundary derivative verified modulo cosh(d)^2-sinh(d)^2=1.')


# 06V-XLIV: The first positive excess above the limiting conformal supremum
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

# A stable independent one-dimensional evaluation, also for large rapidity.
def profile(p,d):
 return quad(lambda z:.75*np.exp(p*4*(np.logaddexp(z,-z)-np.logaddexp(z+d,-z-d)))*cosh(z)**(-4),-68,68,points=sorted(set(x for x in [-d,0.] if -68<x<68)),epsabs=1e-25,epsrel=1e-10,limit=300)[0]

for l in (.1,.05,.02,.01,.005):
 lk=log(l/2); h=l*l/4
 def diff(z):
  e=density(z,l,lk)/3 if z<=-lk else np.zeros(len(nodes))
  j=np.exp(4*(np.logaddexp(z,-z)-np.logaddexp(z+h,-z-h)))
  return .75*cosh(z)**(-4)*np.dot(weights,abs(e-j))
 err=quad(diff,-55,55,points=[0,-lk,-2*lk],epsabs=3e-13,epsrel=1e-4,limit=400)[0]
 assert err<4*l**4*(1+abs(log(l)))
print('Five corrected single-core absolute density error checks at fourth order with logarithmic allowance.')
for p in (.65,.75,.85,.93):
 m=4*(1-p);const=6/((2-m)*(3-m))
 out=[]
 for l in (.08,.025,.008,.0025):
  k=l/2; lk=log(k)-l*l/4
  I=moment(l,p,lk)/3**p
  out.append((I-1)/(const*k**(2*m)))
 assert abs(out[-1]-1)<.04 and abs(out[-1]-1)<abs(out[0]-1)
print('Sixteen full-density matched-zoom excesses against the predicted first correction at four fractional powers.')

# The first corrected dilation removes the complete pointwise linear
# variation, not just its integral. h=lambda^2, U=R^2, v=angular coordinate.
import sympy as sy
h,U,v=sy.symbols('h U v',nonnegative=True); q=1+h
r=h*U/(1+h*U/4)**2;X=1-r;Y=r*v**2
M=(q-1)**2*Y**2+(-2*q**2+16*q-22)*X*Y+(10*q**2-2)*Y+4*X**2+(2*q**2+16*q+22)*X+(q+1)**2
m=M/(3*(q+3)**2);a=h*U/4;delta=(q-1)**2*v**2/4
ratio=((q+1)**2/4)*m*(1+a)**4*(1+U)**4/((1+a)**2+(1-delta)*U)**4
assert sy.simplify(ratio.subs(h,0)-1)==0
assert sy.factor(sy.diff(ratio,h).subs(h,0)-(1-U)/(1+U))==0
print('Exact first variation of the full hemisphere density is the pure dilation mode (1-R^2)/(1+R^2) for all angles.')


# 06V-XLV: The logarithmic boundary layer at the conformally invariant power
import math
from scipy.integrate import quad
# Exact normalized round S4 cap volume (factorized to avoid cancellation).
def cap(cot):
 hyp=math.hypot(1,cot);c=cot/hyp
 one=1/(hyp*(hyp+cot)) if cot>=0 else 1-c
 return .25*one**2*(2+c)
cnt=0;worst=0
for rho in (.2,.07,.015,.003,.0005):
 for D in (0,.01,1.,3.,7.,13.,21.):
  a=math.cosh(D);b=math.sinh(D)
  for v in (0,.18,.73,.995,1.):
   z1=(a*math.cos(rho)+v*b)/math.sin(rho)
   z2=((a*(math.cos(rho)-1)+math.exp(-D))+(1-v)*b)/math.sin(rho)
   worst=max(worst,cap(z1)*cap(z2)/rho**8);cnt+=1
assert worst<1
print(cnt,'exact antipodal cap-product checks for axial, transverse and mixed boosts, including caps larger than hemispheres.')
# Independent moving-exponent integration of the entire curvature density.
# Round axial coordinate is z=log |y| in balanced coordinates. Integrate
# p powers against balanced energy using the forward length-factor weight.
import numpy as np
from scipy.special import roots_jacobi
n,w=roots_jacobi(14,.5,.5);w=w/sum(w)
def logcosh(z):return np.logaddexp(z,-z)-math.log(2)
def raw(L,tau,zoom):
 l=math.exp(-L);eta=tau/L;k=l/2;shift=math.log(k) if zoom else 0
 q=1+2*l*l/(1+math.sqrt(1+l*l))
 def integr(z):
  lc=logcosh(z); r2=math.exp(-2*lc);X=1-r2;Y=r2*n*n
  M=(q-1)**2*Y*Y+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X*X+(2*q*q+16*q+22)*X+(q+1)**2
  H=l*l+r2-(q-1)**2*Y/4
  le=math.log(4*(q+1)**2/(q+3)**2)-4*L+np.log(M)-4*np.log(H)
  lk=logcosh(z-shift)-lc
  return .25*np.dot(w,np.exp((1-eta)*le-4*lc-4*eta*lk))
 pts=[-L-30,-L,-L/2,0,L/2,L,L+30]
 return sum(quad(integr,a,b,epsabs=2e-10,epsrel=2e-10,limit=170)[0] for a,b in zip(pts,pts[1:]))
num=0
for tau in (0.,.06,.25,.8,2.5):
 for zoom in (False,True):
  limit=(1+math.exp(-8*tau)) if zoom else 2*math.exp(-4*tau)
  vals=[raw(L,tau,zoom) for L in (8.,24.,60.)]
  assert abs(vals[-1]-limit)<.055 and (tau==0 or abs(vals[-1]-limit)<abs(vals[0]-limit))
  num+=len(vals)
print(num,'full-curvature moving-exponent quadratures in balanced and core gauges, including exact-energy endpoint.')

