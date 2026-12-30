import numpy as np

rng = np.random.default_rng(614)
def op(a):
    return np.linalg.norm(a, 2)
def proj(v):
    return v @ v.conj().T
residual_proofs = gram_proofs = fixtures = 0
for m in (3, 4, 5, 8, 16):
    for j in range(100):
        phase = rng.uniform(-np.pi, np.pi, (m, 5))
        C = np.exp(1j*phase)
        A = np.exp(1j*(phase + rng.normal(0, 0.001, (m,5))))
        A += 0.0002*(rng.normal(size=A.shape)+1j*rng.normal(size=A.shape))
        _, ca, vh = np.linalg.svd(A, full_matrices=True)
        _, cc, wh = np.linalg.svd(C, full_matrices=True)
        ca = np.pad(ca,(0,max(0,5-len(ca))))
        cc = np.pad(cc,(0,max(0,5-len(cc))))
        V, W = vh.conj().T, wh.conj().T
        Pv = proj(V[:,3:])
        P = proj(W[:,3:])
        noise = rng.normal(size=(5,2))+1j*rng.normal(size=(5,2))
        Q = proj(np.linalg.qr(V[:,3:]+0.015*noise)[0])
        D = op(C-A)
        S = np.sqrt(5*m)
        # Same-point fixture with Q constant, h=0, eta=D.
        a = ca[2]-D
        R = op(A@Q)+D
        assert cc[2]+1e-10 >= a
        assert cc[3] <= min(ca[3]+D,R)+1e-10
        assert op(C@Q) <= R+1e-10
        if R<a:
            assert op((np.eye(5)-P)@Q) <= R/a+1e-10
            assert op(P-Q) < 1+1e-10
            residual_proofs += 1
        E=(2*S+D)*D
        g=ca[2]**2-ca[3]**2
        assert op(C.conj().T@C-A.conj().T@A) <= E+1e-10
        if g>E and ca[2]-ca[3]>2*D:
            assert op(P-Pv) <= np.sqrt(2)*E/(g-E)+1e-10
            gram_proofs += 1
        fixtures += 1
print(f"{fixtures} deterministic rectangular phase-matrix fixtures")
print(f"{residual_proofs} direct residual gap and projection bounds")
print(f"{gram_proofs} Gram gap and projector perturbation bounds")
print("Local numerical diagnostics only; global conclusion follows from the proved covering and bundle argument.")

