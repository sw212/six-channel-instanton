#!/usr/bin/env python3
"""Exact pointwise equality example from Part III; no floating-point arithmetic."""
from fractions import Fraction as Q

# A phase is sign * zeta**power, zeta a primitive fifth root of unity.
# The column 0 sign alternates; the other columns repeat each Fourier row.
C = [[((-1)**s, 0)] + [(1, a*b % 5) for b in range(5)]
     for a in range(3) for s in range(2)]
assert all(sign in (-1, 1) for row in C for sign, _ in row)

def inner(u, v):
    """Return coefficients in the rational basis 1,zeta,zeta²,zeta³."""
    h = [0] * 5
    for (su, a), (sv, b) in zip(u, v):
        h[(b-a) % 5] += su*sv
    return tuple(h[j]-h[4] for j in range(4))

columns = list(zip(*C))
assert [inner(col, columns[0]) for col in columns] == [(6,0,0,0)]+[(0,0,0,0)]*5
# CC* has integral entries on this example.
gram = []
for u in C:
    row = []
    for v in C:
        value = inner(v, u)
        assert value[1:] == (0, 0, 0)
        row.append(value[0])
    gram.append(row)

def rank(cols):
    a = [list(map(Q, row)) for row in zip(*cols)]
    i = 0
    for j in range(len(cols)):
        k = next((k for k in range(i,len(a)) if a[k][j]),None)
        if k is None: continue
        a[k], a[i] = a[i], a[k]
        p = a[i][j]
        a[i] = [z/p for z in a[i]]
        for k in range(i+1,len(a)):
            c = a[k][j]
            a[k] = [z-c*y for z,y in zip(a[k],a[i])]
        i += 1
    return i

eig = [(10,[int(i//2==k) for i in range(6)]) for k in range(3)]
eig += [(6,[1,-1,1,-1,1,-1]), (0,[1,-1,-1,1,0,0]), (0,[0,0,1,-1,-1,1])]
for lam, v in eig:
    assert [sum(a*b for a,b in zip(row,v)) for row in gram] == [lam*x for x in v]
assert rank([v for _,v in eig]) == 6
positive = [lam for lam,_ in eig if lam]
M, N, r = len(C), len(columns), len(positive)
alpha = Q(M*N,r)
condition_sq = Q(max(positive),min(positive))
rel_op = max(abs(lam-alpha) for lam in positive)/alpha
frobenius_sq = sum((lam-alpha)**2 for lam in positive)
assert condition_sq == Q(N-1,N-3)
assert rel_op == Q(2,N)
assert frobenius_sq == Q(4*M**2,r*(r-1))
print("Exact arithmetic: Q[zeta]/(1+zeta+zeta^2+zeta^3+zeta^4)")
print("C*C e_0 = 6 e_0; eigenvalues of CC*:", *(lam for lam,_ in eig))
print("Independent eigenvectors: 6; rank:",r)
print("Squared positive-spectrum condition number:",condition_sq)
print("Relative operator deviation:",rel_op)
print("Squared Frobenius deviation:",frobenius_sq)
print("All three pointwise bounds attained. No global optimality test.")
