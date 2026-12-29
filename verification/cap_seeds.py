"""Exact seed nonvanishings for both coordinate chambers of the fold cap."""
import sympy as s
I=s.I
r=s.sqrt(3)
w=(1+I*r)/2
g=s.Matrix([s.simplify(s.expand_complex(w**j)) for j in range(6)])
f=s.ones(6,1)
a=s.eye(6)[:,5]
W=s.eye(6)-(f*f.H+g*g.H)/6
def simp(m):
    return m.applyfunc(lambda v:s.simplify(s.expand_complex(v)))
def verify(X,Y,k):
    x=X+s.conjugate(g[5])
    h=simp(s.Matrix([x*s.conjugate(z)+Y*z**2+s.conjugate(z)**2 for z in g]))
    ff=(k*h+s.conjugate(k*x)*g).applyfunc(s.expand_complex)
    assert all(v.as_real_imag()[1].simplify()==0 for v in ff)
    b=simp(ff-ff[0]*f);b[5]=0
    H=simp(s.Matrix.hstack(f,g.applyfunc(s.re),g.applyfunc(s.im),b,a))
    n=H.T.nullspace()[0]
    E=simp(s.Matrix.hstack(f,g,a,b)); assert E.rank()==4
    assert all(v==0 for v in simp(E.H*n))
    seed=simp(s.Matrix([n.dot(b.applyfunc(lambda z:z**2)),
                           s.re(n[2]*(W*b)[2]),(n.T*g.applyfunc(lambda z:z**2))[0],
                           s.im(-I*n[0]*(W*a)[0])]))
    print('X,Y',X,Y,'Qbb, tilt, dark Fourier pairing, omitted derivative',list(seed))
    assert abs(X)!=1 and all(v!=0 for v in seed)
    return seed
if __name__=='__main__':
    for X in (0,2):
        verify(X,I,1-I)
