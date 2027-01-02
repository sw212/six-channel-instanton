"""Exact physical five-site Fourier calculation for the saturation contact.

This checker uses only rational arithmetic in Q[z]/(z^4+z^3+z^2+z+1).
The factor i in differentiated phase entries is removed throughout.
It checks each of 30 independent real phase jets after fixing column 0.
No numerical eigenvalue or rank threshold is used.
"""
from fractions import Fraction as R
class Z:
    __slots__=('c',)
    def __init__(self,x=0):
        if isinstance(x,Z):self.c=x.c
        elif isinstance(x,(tuple,list)):self.c=tuple(R(a) for a in x)
        else:self.c=(R(x),R(0),R(0),R(0))
    def __add__(self,y):
        return Z(tuple(a+b for a,b in zip(self.c,Z(y).c)))
    __radd__=__add__
    def __neg__(self):return Z(tuple(-a for a in self.c))
    def __sub__(self,y):return self+-Z(y)
    def __rsub__(self,y):return Z(y)+-self
    def __mul__(self,y):
        out=[R(0)]*7
        for i,a in enumerate(self.c):
            for j,b in enumerate(Z(y).c):out[i+j]+=a*b
        for k in range(6,3,-1):
            t=out[k]
            for j in range(1,5):out[k-j]-=t
        return Z(out[:4])
    __rmul__=__mul__
    def __truediv__(self,y):return Z(tuple(a/R(y) for a in self.c))
    def __eq__(self,y):return self.c==Z(y).c
    def conj(self):return sum((a*w[-j%5] for j,a in enumerate(self.c)),Z())
z=Z((0,1,0,0));w=[Z(1)]
for j in range(4):w.append(w[-1]*z)
assert sum(w)==0 and w[4]*z==1
def power(k):return w[k%5]
pairs=[(a,s) for a in range(3) for s in (1,-1)]
C=[[Z(s)]+[power(a*b) for b in range(5)] for a,s in pairs]
# Physical unnormalized Fourier vectors (support on the five Fourier columns).
W=[[Z(0)]+[power(-r*b) for b in range(5)] for r in range(5)]
def mv(mat,vec):return [sum(a*b for a,b in zip(row,vec)) for row in mat]
for r in range(5):
    assert mv(C,W[r])==[Z(5*(a==r)) for a,s in pairs]
assert [row[0] for row in C]==[Z(s) for a,s in pairs]
# Index r is bright Fourier for 0,1,2, dark for 3,4.
tot=0;rank_tests=0;top_tests=0
for j0,(a0,s0) in enumerate(pairs):
    for b0 in range(5):
        d=[[Z(0)]*6 for _ in pairs] # dC/i
        d[j0][b0+1]=C[j0][b0+1]
        def fp(a,k):return power(k*b0)/10 if a==a0 else Z()
        def fm(a,k):return s0*fp(a,k)
        for r in range(5):
            out=mv(d,W[r])
            for a in range(3):
                ep=(out[2*a]+out[2*a+1])/2
                op=(out[2*a]-out[2*a+1])/2
                assert ep==5*fp(a,a-r)
                assert op==5*fm(a,a-r)
                tot+=2
            if r in (3,4):
                # Vanishing of all two odd pair contrasts is precisely P_L dC W_r=0.
                for a in (1,2):
                    assert ((out[2*a]-out[2*a+1])-(out[0]-out[1]))/10==fm(a,a-r)-fm(0,-r)
                    rank_tests+=1
        # Direct derivative of the left Gram, divided by i,
        # compressed into normalized even row vectors.
        for a in range(3):
            for b in range(3):
                direct=Z()
                for s in range(2):
                    for t in range(2):
                        ra,rb=2*a+s,2*b+t
                        direct+=sum(d[ra][j]*C[rb][j].conj()-C[ra][j]*d[rb][j].conj() for j in range(6))/2
                assert direct==10*(fp(a,a-b)-fp(b,a-b))
                top_tests+=1
        # Real phase Fourier coefficients obey the exact involution.
        for k in range(5):
            assert fp(a0,k).conj()==fp(a0,-k)
            assert fm(a0,k).conj()==fm(a0,-k)
print('Exact base singular-vector equations: 5 Fourier columns plus sign column.')
print(f'{tot} direct even/odd Fourier component checks on all 30 physical angle jets.')
print(f'{rank_tests} independent left-null contrasts; {top_tests} direct compressed Gram derivative identities.')
print('All arithmetic exact in the fifth cyclotomic field; factors of i are tracked separately.')
