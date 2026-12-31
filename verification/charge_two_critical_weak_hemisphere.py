"""Independent critical-hemisphere calculations. Requires Python 3, SymPy and mpmath."""
from fractions import Fraction as Q
from math import isqrt
import sympy as S
import mpmath as mp
a=S.symbols("a",positive=True);r=S.sqrt(2);k=1+r;b=1/(r-(2+r)*a*a);H=r*b;x=k*a;d=x*x
A=(d+a*a)/2+a*x;B=d*d/8-d*a*a/4-a**4/24-a**3*x/6
C1=(2*b*B-A/2-d*(1+2*b*A)/4)/(1+d);h2=H*(1/(4*b)-S.Rational(5,8)+3*a*a/2)-C1
P=142*a**4+(489-165*r)*a*a-279+183*r
ratio=(40*r+54)/(3408*(12*r+17)*(a*a-2*r+3)*(r-1-a*a))
assert S.cancel(h2-ratio*P,extension=r)==0
print("Exact perpendicular splitting polynomial identity: verified.")
def F(x): return x if isinstance(x,I) else I(x)
class I:
 def __init__(self,l,h=None): self.l,self.h=Q(l),Q(l if h is None else h)
 def __add__(self,v): v=F(v);return I(self.l+v.l,self.h+v.h)
 __radd__=__add__
 def __neg__(self): return I(-self.h,-self.l)
 def __sub__(self,v): return self+(-F(v))
 def __rsub__(self,v): return F(v)+(-self)
 def __mul__(self,v):
  v=F(v);ls=[i*j for i in [self.l,self.h] for j in [v.l,v.h]];return I(min(ls),max(ls))
 __rmul__=__mul__
 def __truediv__(self,v):
  v=F(v); assert v.l*v.h>0;return self*I(1/v.h,1/v.l)
 def __rtruediv__(self,v):return F(v)/self
 def __pow__(self,n):
  z=I(1)
  for j in range(n): z=z*self
  return z
 def sqrt(self):
  assert self.l>=0;L=10**40
  return I(Q(isqrt(self.l.numerator*L*L//self.l.denominator),L),Q(1+isqrt(self.h.numerator*L*L//self.h.denominator),L))
r=I(2).sqrt();k=1+r;B0=489-165*r
a=((-B0+(B0**2-568*(-279+183*r)).sqrt())/284).sqrt()
b=1/(r-(2+r)*a*a);H=r*b;x=k*a;d=x*x;y=3*a
A=(d+a*a)/2+a*x;B=d*d/8-d*a*a/4-a**4/24-a**3*x/6
C=d**3/16-a*a*d*d/16+a**4*d/48+a**6/720+a**5*x/120
n=1+2*b*A;n1=2*b*B-A/2;n2=2*b*C-B/2;m=-d/4
cb=(n1+m*n)/(1+d)
cd=(2*b*(x**3/2-x*a*a/2-a**3/6)-(x+a)/2-x*n/2+m*2*b*(x+a)-2*x*cb)/(1+d)
hess=2*(b-H)/(1+d);ci2=(n2+m*n1+(d/48-7*d*d/96)*n)/(1+d)-cd*cd/(2*hess)
ce2=H*(Q(79,128)+y*y/48-y**4/24-a**3*y/6-a*y/(4*b)+(-Q(5,8)-y*y/6)*(1/(4*b)+a*y))
D4=ce2-ci2
assert Q(-284063,10**7)<D4.l<D4.h<Q(-284061,10**7)
print("Directed rational double-tie coefficient: -0.0284063 < delta_4 < -0.0284061.")
mp.mp.dps=65; M=mp.mpf;rt=mp.sqrt(2)
az=mp.sqrt((-(489-165*rt)+mp.sqrt((489-165*rt)**2-568*(-279+183*rt)))/284)
b=1/(rt-(2+rt)*az**2)
def obj(lam,b,ang,rr,Y,U):
 t=mp.sqrt(1-rr); q=2*mp.sqrt(1+lam**2)-1;X=1-rr
 p=(q-1)**2*Y**2+(-2*q**2+16*q-22)*X*Y+(10*q**2-2)*Y+4*X**2+(2*q**2+16*q+22)*X+(q+1)**2
 return (p/(3*(q+3)**2))**M('.25')*(lam**2+(4*b-lam**2)/2*(1-t*mp.cos(ang)+mp.sin(ang)*U))/(lam**2+rr-(q-1)**2*Y/4)
for sl in ['.02','.01','.005','.002']:
 l=M(sl); a=az
 core=lambda x:obj(l,b,a*l,l*l*x*x,0,l*x)
 equ=lambda y:obj(l,b,a*l,1,1-l*l*y*y,l*y)
 xc=mp.findroot(lambda x:mp.diff(core,x),((1+rt)*a,(1+rt)*a+.01))
 ye=mp.findroot(lambda y:mp.diff(equ,y),(3*a,3*a+.01))
 ans=(equ(ye)-core(xc))/(l**4)
 assert M('-.029')<ans<M('-.028')
print("Four direct 65-digit finite-scale stationary-value comparisons at the double tie: verified.")
for ll in ['.01','.09','.24']:
 l=M(ll);q=2*mp.sqrt(1+l*l)-1;beta=mp.sqrt(2*q*(q+3))-l*l
 assert abs(obj(l,beta/4,0,0,0,0)-obj(l,beta/4,0,1,1,0))<M('1e-60')
print("Three exact-axial tie calibrations against the original physical objective: verified.")
