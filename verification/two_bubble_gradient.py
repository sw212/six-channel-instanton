"""Exact local checks for the gradient budget. No phase realization is assumed."""
from fractions import Fraction as Q
from itertools import product
from sympy import symbols,log,diff,factor,simplify,limit,oo

# Euclidean four-dimensional radial Laplacian: u=r^2, Δf=4u f''+8f'.
u,a,b=symbols('u a b',positive=True)
def D(f):return 4*u*diff(f,u,2)+8*diff(f,u)
assert factor(-D(D(log(a/u+b)))/2-48*a*a*b*b/(a+b*u)**4)==0
rad=1-3/(1+u)**2+2/(1+u)**3 # fraction of unit bubble energy in r<=sqrt(u)
assert factor(diff(rad,u)-6*u/(1+u)**4)==0 and rad.subs(u,0)==0 and limit(rad,u,oo)==1
print('two symbolic identities: exact radial bi-Laplacian density and enclosed energy fraction')
# Independently evaluate curvature density in the rational 't Hooft ansatz off both poles.
# Away from the poles Δf=0, so -1/2 Δ²log(f) is given using only first and second derivatives.
def energy(x,centres,ell):
    f=Q(1);G=[Q(0)]*4;H=[[Q(0)]*4 for _ in G]
    for p in centres:
        y=[v-Q(p if i==0 else 0) for i,v in enumerate(x)]
        t=sum(v*v for v in y)
        f+=ell**2/t
        for i,j in product(range(4),repeat=2):
            H[i][j]+=ell**2*(8*y[i]*y[j]/t**3-2*int(i==j)/t**2)
        for i in range(4):G[i]-=2*ell**2*y[i]/t**2
    assert sum(H[i][i] for i in range(4))==0
    E=sum(h*h for row in H for h in row)/f**2-4*sum(G[i]*H[i][j]*G[j] for i,j in product(range(4),repeat=2))/f**3+3*sum(z*z for z in G)**2/f**4
    return E
count=0
for ell,p,j in product((Q(1,8),Q(2,5),Q(1),Q(3,2)),(-1,1),range(1,13)):
    x=(Q(p)+Q(j,7),Q(j,11),Q(j%3,2),Q(j%5,3))
    t=sum((v-Q(p if i==0 else 0))**2 for i,v in enumerate(x))
    assert energy(x,[p],ell)==48*ell**4/(ell**2+t)**4
    count+=1
print('exact one-centre density checks:',count)
count=0;worst=Q(0)
for p,l,j in product((-1,1),(Q(1,4),Q(1,2),Q(1),Q(3,2)),range(1,10)):
    delta=l*Q(1,10**6)
    v=[Q(j%3+1,3),Q(j%4-2,4),Q(j%5-2,5),Q(j%7-3,7)]
    x=[(p if i==0 else 0)+delta*v[i] for i in range(4)]
    E=energy(x,[-1,1],l); expected=48*(1+l*l/4)**2/l**4
    relative=abs(E/expected-1);worst=max(worst,relative);assert relative < Q(1,100000)
    count+=1
print('exact rational two-centre near-core comparisons:',count,'all relative errors < 1/100000')
# Frame-free row means cancel for drifting row phases, but column means do not.
from sympy import Matrix,I,diag
C=Matrix([[1,I,1,-I],[I,1,-I,1],[-1,I,1,I]])
L=diag(I,-1,-I);R=diag(1,I,-1,I)
assert (L*C).H*(L*C)==C.H*C and (C*R).H*(C*R)!=C.H*C
print('row-rephasing preserves the Gram matrix; a column rephasing need not')
