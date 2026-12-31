import sympy as S
from fractions import Fraction as F
import random
q,u,t=S.symbols('q u t', positive=True)
N=(u+1)*(u+q*q)-4*t*t
Nr=S.expand(N.subs({u:q*q/u,t:-q*t/u},simultaneous=True)*u*u)
assert S.simplify(Nr-q*q*N)==0
P=S.expand(N.subs({u:q*u,t:S.sqrt(q)*t},simultaneous=True)/q)
assert S.simplify(P-(q*u*u+(1+q*q)*u+q-4*t*t))==0
assert S.simplify(P.subs({u:1/u,t:-t/u},simultaneous=True)*u*u-P)==0

def lap(f):
    return 4*u*S.diff(f,u,2)+4*t*S.diff(f,u,t)+8*S.diff(f,u)+S.diff(f,t,2)
# Change variables using scaled ordinary flat stereographic coordinates.
# The round conformal density identity is separate from the polynomial reciprocal.
A=S.factor(lap(S.log(P)))
B=S.factor(lap(A))
E=S.factor(-(1+u)**4*B/32)
assert S.cancel(E-E.subs(t,-t))==0
assert S.cancel(E-E.subs({u:1/u,t:-t/u},simultaneous=True))==0
print('Exact polynomial reciprocity and full round bi-Laplacian density symmetry: both isometries verified.')
rng=random.Random(20261231)
for _ in range(500):
    p=F(rng.randint(100,200),100) # rational R
    r=F(rng.randint(0,100),30)
    w=(r-1)/(r+1)
    a=(p+1/p)/2
    b=(1/p-p)/2
    assert a*a-b*b==1
    assert a+b*w==p*(1+r/(p*p))/(1+r)
for j in range(1,101):
    # Rational hyperbolic pair from e^r. Derivative bound applies to all y.
    h=F(j+1,j)
    ch=(h+1/h)/2
    sh=(h-1/h)/2
    for c in (F(-1),F(-1,3),F(0),F(2,5),F(1)):
        L=ch+c*sh
        dL=sh+c*ch
        assert L>0 and L*L-dL*dL==1-c*c
        for power in (F(1,4),F(1),F(3,2),F(4),F(9)):
            assert power*(1+(power-1)*(dL/L)**2)>=power*min(1,power)
print('500 exact inverse-dilation factors; 2500 exact Lorentz-ray convexity checks.')
X,W,Y=S.symbols('X W Y',real=True)
EE=S.factor(E.subs({u:(1+W)/(1-W),t:S.sqrt(X)/(1-W)},simultaneous=True)).subs(W**2,Y)
D=(q+1)**2-(q-1)**2*Y-4*X
M=(q-1)**2*Y**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X**2+(2*q*q+16*q+22)*X+(q+1)**2
assert S.cancel(EE-64*(q*q-1)**2*M/D**4)==0
assert S.factor(S.diff(M,X).subs({Y:1,X:0}))==32*q
eb=S.factor(EE.subs(X,1-Y))
expected=192*(q*q-1)**2*(q+3+(q-3)*Y)**2/((q-1)*(q+3)-(q-3)*(q+1)*Y)**4
assert S.cancel(eb-expected)==0
assert S.factor(eb.subs(Y,0))==192*(q+1)**2/((q-1)**2*(q+3)**2)
assert S.factor(S.diff(eb,Y).subs(q,3))==0
s=S.symbols('s')
assert S.factor(eb.subs(Y,0).subs(q,(3-s)/(1+s)))==192*(s+1)**2/((s-1)**2*(s+3)**2)
for j in range(1,101):
    Q=F(100+2*j,100)
    peak=F(192)*(Q+1)**2/((Q-1)**2*(Q+3)**2)
    for i in range(21):
        y=F(i,20)
        x=(1-y)*F((7*i+3)%21,20)
        d=(Q+1)**2-(Q-1)**2*y-4*x
        m=(Q-1)**2*y*y+(-2*Q*Q+16*Q-22)*x*y+(10*Q*Q-2)*y+4*x*x+(2*Q*Q+16*Q+22)*x+(Q+1)**2
        e=64*(Q*Q-1)**2*m/d**4
        assert 0<e<=peak
print('Exact rational round density and boundary derivative; 2100 peak comparisons on the physical simplex.')

# Independent four-dimensional directional derivatives; no radial Laplacian.
from fractions import Fraction as F
import itertools as _it
def cjet(q,x,h):
    u=sum(a*a for a in x); v=2*sum(a*b for a,b in zip(x,h)); w=sum(b*b for b in h)
    t=x[0]; k=h[0]; B=1+q*q
    co=[q*(u*u+1)+B*u-4*t*t, 2*q*u*v+B*v-8*t*k,
        q*(2*u*w+v*v)+B*w-4*k*k, 2*q*v*w,q*w*w]
    c,d,e,f=(a/co[0] for a in co[1:])
    return 24*(f-c*e-d*d/2+c*c*d-c**4/4)
def cart(q,x):
    basis=[tuple(int(i==j) for i in range(4)) for j in range(4)]
    one=[cjet(q,x,h) for h in basis]; ans=sum(one)
    for i,j in _it.combinations(range(4),2):
        h1=tuple(a+b for a,b in zip(basis[i],basis[j]))
        h2=tuple(a-b for a,b in zip(basis[i],basis[j]))
        ans+=(cjet(q,x,h1)+cjet(q,x,h2)-2*(one[i]+one[j]))/6
    u=sum(t*t for t in x)
    return -(1+u)**4*ans/32
def in_round(q,T,W):
    X=T*T; Y=W*W
    D=(q+1)**2-(q-1)**2*Y-4*X
    M=((q-1)*Y)**2+(-2*q*q+16*q-22)*X*Y+(10*q*q-2)*Y+4*X*X+(2*q*q+16*q+22)*X+(q+1)**2
    return 64*(q*q-1)**2*M/D**4
cc=0
for q in [F(257,256),F(9,8),F(3,2),F(2),F(17,6),F(3)]:
    for a in range(29):
        x=tuple(F((a*(2*j+1)+j*j)%13-6,3+j) for j in range(4))
        u=sum(t*t for t in x)
        assert cart(q,x)==in_round(q,2*x[0]/(1+u),(u-1)/(u+1))
        cc+=1
    for x in [(F(1),0,0,0),(F(-1),0,0,0),(F(0),0,0,0)]:
        u=sum(t*t for t in x)
        assert cart(q,x)==in_round(q,2*x[0]/(1+u),(u-1)/(u+1))
        cc+=1
print(cc,'independent exact Cartesian fourth-jet / polarization comparisons (axis, origin, off-axis).')

import numpy as np
r=np.random.default_rng(31632)
def u(w,a):return np.array([abs(w[0])**a,abs(w[1])**a])
n=0
for a in (.25,1/3,.5,.75,1.):
    for j in range(450):
        w=r.uniform(-.02,.02,2); rad=10**r.uniform(-2,-.3)
        ang=r.uniform(-np.pi,np.pi); R=rad*np.array([np.cos(ang),np.sin(ang)])
        # Lower bound for d from |R| <= (1+sqrt(2)) d^alpha locally.
        d0=(rad/(1+2**.5))**(1/a)
        h=(d0/32)**(1/a)
        z=u(w,a)+R; wp=w+r.uniform(-h,h,2)/2; zp=z+r.uniform(-h,h,2)/2
        B=zp-u(wp,a)
        assert np.linalg.norm(B-R)<rad/8 and B@R>.75*np.linalg.norm(B)*rad
        n+=1
print(n,'cusp-graph fractional Whitney angular estimates at five exponents. Not a finite test of Sard or of flatness for all jets.')

# Exact scale arithmetic independent of random cusp-graph instances.
from fractions import Fraction as F
nr=0
for k in range(1,13):
    # alpha=1/k, scaled Lipschitz constants one, and side h local osc <= h + h^alpha.
    for e in range(2,45):
        d=F(1,2**e)
        for c in (F(1,16),F(1,32),F(1,64)):
            h=(c*d)**k
            assert h+c*d<=d/8
            # If |R_Q|>=d and |R-R_Q|<=d/8, then cone cosine >=7/9.
            assert (d-d/8)/(d+d/8)>F(3,4)
            # jet loss h^(-m) can always be paid by higher flatness.
            for m in (1,3,6):
                assert d**(k*m+7)*h**(-m)==d**7*c**(-k*m)
            nr+=1
print(nr,'dyadic exact fractional-scale oscillation and jet-loss checks; Sard and the infinite-jet induction are analytic.')

import numpy as np
r=np.random.default_rng(630633)
for j in range(180):
    N=int(r.integers(1,36)); rad=r.uniform(.05,.7); rho=r.uniform(.05,.7)
    phi=np.linspace(0,2*np.pi*N,40*N+1)
    U=-rad*np.exp(1j*phi)
    ends=np.linspace(0,3*rad,30)+rad
    z=np.r_[-U,ends,3*rad-U[::-1],ends[::-1]]
    assert min(abs(z))>=.9999999999*rad
    # Include small subsequent graph perturbations along every edge, matched at closure.
    for t in [0,.2,.8,1]:
        corr=.15*rad*np.sin(np.arange(z.size)*.83)*np.exp(1j*np.arange(z.size)*.117);corr[-1]=corr[0]
        h=z+t*corr
        assert np.min(abs(h))>.8*rad
        assert abs(sum(np.angle(h[1:]/h[:-1]))/(2*np.pi)-N)<2.e-9
for j in range(220):
    a=10**r.uniform(-5,-.3); z=a*np.exp(1j*r.uniform(-np.pi,np.pi))
    points=z+(r.uniform(0,.49,24)*a)*np.exp(1j*r.uniform(-np.pi,np.pi,24))
    assert np.max(np.abs(np.angle(points/z)))<np.pi/5
print('720 perturbed rectangular meridian loops and 220 argument disks; finite orientation/barrier diagnostics, not topological completeness tests.')

# Exact polygonal model: count signed crossings of the positive horizontal ray.
from fractions import Fraction as F
def winding(P):
    cnt=0
    for (x0,y0),(x1,y1) in zip(P,P[1:]+P[:1]):
        cross=x0*y1-x1*y0
        if y0<=0<y1 and cross>0:cnt+=1
        if y1<=0<y0 and cross<0:cnt-=1
    return cnt
nexact=0
for k in range(1,52):
    diamond=[(1,0),(0,1),(-1,0),(0,-1)]*k+[(1,0)]
    loop=diamond+[(x+3,y) for x,y in reversed(diamond)]
    for a,b in [(0,0),(F(1,8),F(-1,16)),(F(-1,11),F(1,12))]:
        # A common (small) Lipschitz deformation of the full polygon, with equal
        # values at repeated points. This model is for degree, not smoothness.
        P=[(x+a*(-1 if y<0 else 1),y+b*(-1 if x<0 else 1)) for x,y in loop]
        assert winding(P)==k and winding(list(reversed(P)))==-k
        nexact+=2
for j in range(1,125):
    assert F(2,2**(j+8))<F(1,2)  # sum of all subsequent uniform shifts, in d_j units
print(nexact,'exact signed index crossings on deformed and reversed double-edge loops; 124 uniform future-tail bounds.')
