from fractions import Fraction as F
from sympy import symbols, factor, cancel, diff, limit
q,w,r,d=symbols('q w r d',positive=True)
A=(3-q)/(q+3); B=A*(q+1)/(q-1)
h=(3-q)*(q+2)/(2*q)
# Obtain fourth power directly from MMM/D^4 along X=1-w², Y=w²
X=1-w*w; Y=w*w
D=(q+1)**2-(q-1)**2*Y-4*X
M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
V=64*(q*q-1)**2*M/D**4*(1+r*w)**4/(1-r*r)**2
L=r/(1+r*w)-A*w/(1-A*w*w)-2*B*w/(1+B*w*w)
assert cancel(diff(V,w)/(4*V)-L)==0
assert cancel(L.subs(w,1)-r/(1+r)+h)==0
assert cancel(h-__import__('sympy').Rational(1,2)-(6-q*q)/(2*q))==0
assert limit(((A/2+B)/(3-q)),q,3)==__import__('sympy').Rational(5,12)
checked=0
for i in range(1,41):
 Q=F(1)+F(i,20); U=(3-Q)/(3+Q); Vv=U*(Q+1)/(Q-1); hh=(3-Q)*(Q+2)/(2*Q)
 # Include exact critical case for all applicable samples.
 for R in [F(0),F(1,20),F(1,4),F(1,2),F(9,10),F(99,100)]+([hh/(1-hh)] if 0<hh<F(1,2) else []):
  W=[F(j,30) for j in range(31)]
  ll=[R/(1+R*t)-U*t/(1-U*t*t)-2*Vv*t/(1+Vv*t*t) for t in W]
  assert (ll[-1]>=0)==(R/(1+R)>=hh)
  signs=[(x>0)-(x<0) for x in ll]
  assert signs==sorted(signs,reverse=True)
  # Undifferentiated raw, rational, boosted boundary density (constant removed).
  f=[(1+R*t)**4*(Q+3+(Q-3)*t*t)**2/((Q-1)*(Q+3)-(Q-3)*(Q+1)*t*t)**4 for t in W]
  for j in range(30):
   if ll[j+1]>=0:assert f[j+1]>=f[j]
   if ll[j]<=0:assert f[j+1]<=f[j]
   checked+=1
print('Full rational round density and boosted derivative agree identically; threshold and abelian crossover coefficient verified.')
print(checked,'exact mesh intervals: sign order, meridian values and pole selection, including equality thresholds and q=3.')

from sympy import symbols, diff, factor, expand, cancel
from fractions import Fraction as F
q,y,z,t,r=symbols('q y z t r')
x=1-t-y
D=(q+1)**2-(q-1)**2*y-4*x
M=(q-1)**2*y*y+(-2*q*q+16*q-22)*x*y+(10*q*q-2)*y+4*x*x+(2*q*q+16*q+22)*x+(q+1)**2
assert expand(diff(D,y)-(3-q)*(q+1))==0
assert expand(diff(M,y)-(3-q)*(-6*(q+3)+2*(5-q)*t+6*(3-q)*y))==0
c=2*q*q+16*q+22
P=4*(1-z*z)**2+c*(1-z*z)+(q+1)**2
B=(q+1)**2-4+4*z*z
assert expand(B-D.subs({y:0,t:z*z}))==0
assert expand(P-M.subs({y:0,t:z*z}))==0
L=diff(B,z)/B-diff(P,z)/(4*P)
assert cancel(L.subs(z,1)-(q*q+8*q+19)/(q+1)**2)==0
assert expand(diff(P,z,2)-(48*z*z-2*(8+c)))==0
assert cancel(diff(L,z).subs(z,0)-(8/((q+1)**2-4)+(8+c)/(2*P.subs(z,0))))==0
print("Exact full-density restriction and derivative identities passed.")
count=0
for i in range(1,41):
 Q=1+F(i,20); C=2*Q*Q+16*Q+22
 for R in map(F,[0,'1/20','1/4','1/2','9/10','99/100',1]):
  def v(Z):
   BB=(Q+1)**2-4+4*Z*Z
   PP=4*(1-Z*Z)**2+C*(1-Z*Z)+(Q+1)**2
   dP=-2*Z*(8*(1-Z*Z)+C)
   return R/(1+R*Z)-8*Z/BB+dP/(4*PP),(1+R*Z)**4*PP/BB**4
  mesh=[v(F(j,40)) for j in range(41)]
  assert mesh[0][0]==R and mesh[-1][0]<0
  signs=[(p>0)-(p<0) for p,_ in mesh]
  assert signs==sorted(signs,reverse=True) if R else signs==[0]+[-1]*40
  for (a,b),(aa,bb) in zip(mesh,mesh[1:]):
   if a<0:assert bb<b
   if aa>0:assert bb>b
   count+=1
print(count,"exact rational meridian intervals, including q=3 and formal r=1.")

# Full-density numerical stress test, independent of derivative-sign comparisons.
from scipy.optimize import minimize_scalar
import numpy as np
rng=np.random.default_rng(65317)
count=0
for q in (1.01,1.1,1.5,2.,2.5,2.999,3.):
  for vel in (.001,.08,.5,.89,.999,1.):
    def raw(Z,Y,ori=1.):
      X=1-Z-Y
      den=(q+1)**2-(q-1)**2*Y-4*X
      num=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
      return num*(1+vel*np.sqrt(Z)*ori)**4/den**4
    opt=minimize_scalar(lambda z:-raw(z*z,0),bounds=(0,1),method='bounded',options={'xatol':1.e-13})
    peak=-opt.fun
    assert opt.success and 0<opt.x<.8
    for i in range(70):
      Z=rng.uniform(0,1);Y=(1-Z)*rng.uniform();ori=rng.uniform(-1,1)
      assert raw(Z,Y,ori)<=peak*(1+1e-11)
      if q<3: assert raw(Z,Y)<raw(Z,0)
      else: assert abs(raw(Z,Y)/raw(Z,0)-1)<3e-14
      count+=1
print(count,"direct five-coordinate peak comparisons with arbitrary transverse directions/latitude; circular degeneracy and formal limiting displacement tested.")

from sympy import symbols, diff, simplify, factor, cancel
import math
q,X,Y,z,s,r,u=symbols('q X Y z s r u')
D=(q+1)**2-(q-1)**2*Y-4*X
M=(q-1)**2*Y**2+(-2*q**2+16*q-22)*X*Y+(10*q**2-2)*Y+4*X**2+(2*q**2+16*q+22)*X+(q+1)**2
F=M/D**4/(M/D**4).subs({X:1,Y:0})
fx=diff(M,X)/M-4*diff(D,X)/D; fy=diff(M,Y)/M-4*diff(D,Y)/D
a=2*(q*q+4*q+19)/(3*(q-1)*(q+3)); b=2*(3-q)*(3*q+1)/((q-1)*(q+3)); A=(3-q)/(q+3); B=A*(q+1)/(q-1)
assert cancel(((1-z)*fx+z*fy).subs({X:1-z,Y:z,q:3})-20*__import__('sympy').Rational(1,9))==0
assert cancel(fx.subs({X:1,Y:0})-a)==0
assert cancel(2*A+4*B-b)==0 and cancel(diff(b.subs(q,(3-s)/(1+s)),s).subs(s,0)-__import__('sympy').Rational(20,3))==0
assert cancel(F.subs({X:1-z,Y:z})-(1-A*z)**2/(1+B*z)**4)==0
l2=(q-1)*(q+3)/4
assert cancel(D.subs({X:1-r*r,Y:u*u})-4*(l2+r*r-(q-1)**2*u*u/4))==0
assert factor(M.subs({X:1,Y:0}))==3*(q+3)**2
print('Exact axial normal coefficient, angular splitting, circle identity, bubble denominator and mass normalization checks passed.')
from scipy.integrate import quad
from scipy.special import i0e
for t in [0,.001,.1,1,3,10,100,1000]:
 raw=4*quad(lambda x:math.exp(-t*math.sin(x)**2),0,math.pi/2)[0]
 assert abs(raw-2*math.pi*i0e(t/2))<1e-11
for p in [.51,.625,.75,1.,1.25,2,4,16]:
 # Radial beta variable u=r²/(1+r²); weighted quadrature resolves p near 1/2.
 val=math.pi**2*quad(lambda v:v,0,1,weight='alg',wvar=(0.,4*p-3))[0]
 assert abs(val/(math.pi**2/((4*p-1)*(4*p-2)))-1)<1e-10
print('8 angular quadratures and 8 radial beta coefficients (including p=.51).')

# Independent quadrature of the full density rather than the limit kernels.
import numpy as np
from scipy.special import roots_legendre, i0e
pino=np.pi
def spectrum(q,R,Z):
    # spherical coordinates v length sin(t), angle theta, X=(1-R)*(1-Z), Y=(1-R)*Z
    X=(1-R)*(1-Z); Y=(1-R)*Z
    D=(q+1)**2-(q-1)**2*Y-4*X
    M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
    return 64*(q*q-1)**2*M/D**4
u,w=roots_legendre(220); ang=(1+u)*pino/4; W=w*pino/4
R=np.sin(ang[:,None])**2; Z=np.sin(ang[None,:])**2
weight=16*pino*(W*np.sin(ang)**2*np.cos(ang))[:,None]*W[None,:]
assert abs(weight.sum()-8*pino**2/3)<3e-12
# ps heads to zero, stays at 1 and grows, as well as exact circle.
for p in (800,3200,12800):
    for s in (0,p**-2,p**-1,p**-.75):
        q=(3-s)/(1+s); J=192*(q+1)**2/((q-1)**2*(q+3)**2)
        mean=np.sum(weight*(spectrum(q,R,Z)/J)**p)
        asym=(9*pino/(20*p))**1.5*2*pino*i0e(10*p*s/3)
        assert abs(mean/asym-1)<.019, (p,s,mean/asym)
# Independent check of outer coefficient and two-core concentration through
# pole coordinates: polar direction u=w/r has S3 density 4 pi sqrt(1-u²).
def bubblemoment(q,p):
    l2=(q-1)*(q+3)/4; J=12*(q+1)**2/l2**2
    # |y|=sin(ang), y_4/|y|=cos(phi) with both signs
    rr=np.sin(ang[:,None])**2; YY=rr*np.cos(ang[None,:])**2
    XX=1-rr
    mm=((q-1)**2*YY**2+(-2*q*q+16*q-22)*XX*YY+(10*q*q-2)*YY+4*XX**2+(2*q*q+16*q+22)*XX+(q+1)**2)/(3*(q+3)**2)
    ww=16*pino*(W*np.sin(ang)**3)[:,None]*(W*np.sin(ang)**2)[None,:]
    return np.sum(ww*mm**p/(l2+rr-(q-1)**2*YY/4)**(4*p))
for p in (.2,.3):
    outer=bubblemoment(1+1e-10,p)
    near=bubblemoment(1+1e-7,p)
    assert abs(near/outer-1)<.0004
q=1.00001; l2=(q-1)*(q+3)/4
for p in (.8,1.,1.5):
    norm=bubblemoment(q,p)*l2**(4*p-2)
    coef=2*pino**2/((4*p-1)*(4*p-2))
    assert abs(norm/coef-1)<.001
# Difference between logarithmic moments removes the non-universal O(1).
for q1,q2 in [(1+1e-4,1+1e-5),(1+1e-5,1+1e-6)]:
    lr=.5*np.log(((q1-1)*(q1+3))/((q2-1)*(q2+3)))
    assert abs((bubblemoment(q2,.5)-bubblemoment(q1,.5))/(4*pino**2*lr)-1)<.004
print("Full-density quadrature: 12 joint large-p cases, 2 outer, 3 two-core, and 2 critical logarithmic differences agree with the analytic asymptotics at the tested scales.")
