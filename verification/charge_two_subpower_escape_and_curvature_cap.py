# Independent reference for the axial limiting-profile asymptotic, using
# direct symmetric original-curvature integration for c increasing with L.
import math
import numpy as np
from scipy.special import roots_legendre,roots_jacobi
from scipy.optimize import brentq
n,w=roots_legendre(42); u,g=roots_jacobi(18,.5,.5); g/=g.sum()
def check(L,c):
 l=math.exp(-L); e=4*c*l*l; p=1-c*l*l
 # evaluate weights in logarithms to avoid forming lambda^-4
 cut=[0.,l]
 while 2*cut[-1]<math.pi/2:cut.append(2*cut[-1])
 cut.append(math.pi/2)
 a=np.concatenate([.5*(b+t+(b-t)*n) for t,b in zip(cut,cut[1:])])[:,None]
 da=np.concatenate([.5*(b-t)*w for t,b in zip(cut,cut[1:])])[:,None]
 r=np.sin(a);T=np.cos(a);X=T**2;Y=r**2*u**2
 q1=2*l*l/(1+math.sqrt(1+l*l));q=1+q1
 M=q1*q1*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
 ww=da*r**3*g*np.exp(p*(np.log(M)-4*np.log1p((r/l)**2*(1-q1*q1*u*u/4))))
 ww/=ww.sum()
 def slope(s):
  sh=np.sinh(s);ch=np.cosh(s);den=1+(r*sh)**2
  even=.5*np.log1p((r*sh)**2); odd=np.arctanh(T*np.tanh(s))
  return (ww*np.exp(-e*even)*(-r**2*sh*ch*np.cosh(e*odd)+T*np.sinh(e*odd))/den).sum()/l**2
 def gain(s):
  even=.5*np.log1p((r*np.sinh(s))**2);odd=np.arctanh(T*np.tanh(s))
  return (ww*(np.expm1(-e*even)*np.cosh(e*odd)+2*np.sinh(.5*e*odd)**2)).sum()/l**4
 z=brentq(lambda s:np.sinh(2*s)-4*c*s,.01,2*math.log(2+c)); t=brentq(slope,z*.7,z*1.25)
 H=4*c*(2*c*z*z-np.sinh(z)**2)
 return abs(z-t),abs(gain(t)/H-1)
for f in (lambda L:L/2,lambda L:L,lambda L:math.sqrt(L)*2):
 res=[check(L,f(L)) for L in (6,8,10,12,14)]
 assert res[-1][0]<1e-7 and res[-1][1]<1e-7
 assert all(res[i+1][k]<res[i][k] for i in range(4) for k in (0,1)),res
 print('growing-c final location error %.3g, relative gain error %.3g'%res[-1])
print('15 exact-density axial optimization diagnostics at growing c; not a global numerical proof.')

# Independently test the signed polar-pair derivative formula and fourth
# moment remainder using complex-step differentiation, without quadrature.
import cmath
from math import cosh,sinh,log1p,sqrt,exp
nc=0
for T in (0,.25,.65,.9,1.-2.**-20):
 for s in (.125,.8,1.4,3.1,4.6):
  for eps in (.0002,.075,.25):
   Z=s+1.e-20j;bp=cmath.cosh(Z)+T*cmath.sinh(Z);bm=cmath.cosh(Z)-T*cmath.sinh(Z)
   slope=((bp**(-eps)+bm**(-eps))/2).imag/1.e-20
   r2=1-T*T;u=r2*sinh(s)**2;even=.5*log1p(u);odd=cmath.atanh(T*cmath.tanh(s)).real
   dp=eps*exp(-eps*even)*(-r2*sinh(s)*cosh(s)*cosh(eps*odd)+T*sinh(eps*odd))/(1+u)
   assert abs(dp-slope)<2e-10
   assert -1e-12<=u-log1p(u)<=u*u/2+1e-12
   nc+=1
print(f'{nc} independent complex-step derivatives and nonnegative pole-pair Taylor remainder checks.')

# Rational Pythagorean sphere grid and rational axial boosts test exact
# fourth-root costs with the physical balanced charge-two polynomial.
from fractions import Fraction as F
from itertools import product
from math import sqrt,exp,log,sinh
from scipy.optimize import brentq,minimize_scalar
def e(q,x,y):
 X=x*x;Y=y*y
 D=(q+1)**2-(q-1)**2*Y-4*X
 M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
 return 64*(q*q-1)**2*M/D**4
count=0
for q in [F(101,100), F(6,5),F(2),F(3)]:
 J=e(q,1,0)
 for u,k in product([F(i,8) for i in range(-24,25)],[F(1,3),F(2,3),F(1),F(3,2),F(3)]):
  x=(1-u*u)/(1+u*u);y=2*u/(1+u*u)
  peak=max(k,1/k)**4*J
  assert e(q,x,y)*((k+1/k)/2+(k-1/k)*x/2)**4<=peak
  count+=1
 for k in [F(1,3),F(2),F(1)]:
  v=(k-1/k)/2;a=(k+1/k)/2
  assert e(q,1 if v>=0 else -1,0)*(a+abs(v))**4==J*max(k,1/k)**4
for c,h in product([.2,.5,.7,1,3,9],[.11,.49,1.01,1.8,2.7]):
 s=0 if c<=.5 else brentq(lambda z:sinh(2*z)-4*c*z,.00001,6)
 obj=lambda z:4*c*(2*c*z*z-sinh(z)**2)
 mx=max(obj(0),obj(h),-minimize_scalar(lambda z:-obj(z),bounds=(0,h),method='bounded').fun)
 assert abs(mx-obj(min(s,h)))<1e-7
print(f'{count} exact physical density/boost inequalities, 12 exact polar costs, and 30 constrained profile optimizations.')
