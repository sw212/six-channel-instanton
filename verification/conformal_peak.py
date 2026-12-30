"""Independent exact checks: no conformal minimization is approximated numerically."""
from fractions import Fraction as F
from itertools import product
from sympy import symbols, diff, log, factor, series, sqrt, simplify
# Direct symbolic bi-Laplacian in SO(3)-invariant coordinates (x1,t=|x_perp|²).
x,t,e,k=symbols('x t e k',positive=True)
u=(x-1)**2+t;v=(x+1)**2+t
# Work with the polynomial numerator of f.  The removed log poles are biharmonic.
P=u*v+e*(u+v)  # e = ell²
D=lambda h: diff(h,x,2)+6*diff(h,t)+4*t*diff(h,t,2)
h=log(P)
# On-axis Δ²h = h_xxxx+12 h_xxt + 60 h_tt .
axis=factor(-(diff(h,x,4)+12*diff(h,x,2,t,1)+60*diff(h,t,2)).subs(t,0)/2)
E=factor(e**2*((1+x*x)/2)**4*axis/48)
assert factor(E.subs(x,1)-(1+e/4)**2)==0
# Avoid symbolic series of a rational 16th-degree denominator around a coalescent pole.
from sympy import cancel
Z=cancel(E.subs(x,1+e*k))
assert factor(Z.subs(e,0)-1)==0
assert factor(diff(Z,e).subs(e,0)-(F(1,2)+4*k-4*k*k))==0
print('Direct axial bi-Laplacian: exact centre value and exact first correction for arbitrary axial displacement.')
# Rational off-axis replay via an independent differentiated harmonic potential.
def density(x,e):
    f=F(1);q=[F(0)]*4;H=[[F(0)]*4 for _ in range(4)]
    for p in (-1,1):
        y=[x[0]-p,*x[1:]];u=sum(v*v for v in y)
        f+=e/u
        for i in range(4):
            q[i]-=2*e*y[i]/u**2
            for j in range(4):H[i][j]+=8*e*y[i]*y[j]/u**3-2*e*(i==j)/u**2
    flat=sum(v*v for h in H for v in h)/f**2-4*sum(q[i]*H[i][j]*q[j] for i,j in product(range(4),repeat=2))/f**3+3*sum(v*v for v in q)**2/f**4
    return flat*((1+sum(v*v for v in x))/2)**4*e**2/48
n=0
for l,p,z in product((F(1,64),F(1,128),F(1,256)),(-1,1),[(F(1,2),0,0,0),(1,0,0,0),(0,F(1,3),0,0),(F(1,4),-F(1,3),F(1,5),0)]):
    e=l*l;y=[p+e*z[0],*(e*j for j in z[1:])];a=density(y,e);assert density([-j for j in y],e)==a
    coeff=F(1,2)+4*p*z[0]-4*sum(j*j for j in z)
    assert abs((a-1)/e-coeff) < 200*e
    n+=1
print('Exact rational off-axis coefficient bounds and reflection pairs:',n)
# Positive hyperbolic parametrization b=sinh U, w=tanh V gives cosh(U+V)/cosh V.
a,b=symbols('a b',positive=True)
ch=lambda a:(a+1/a)/2
sh=lambda a:(a-1/a)/2
assert factor(ch(a)+sh(a)*sh(b)/ch(b)-ch(a*b)/ch(b))==0
print('Exact positive-parameter Lorentz identity gives the global pair lower bound.')

