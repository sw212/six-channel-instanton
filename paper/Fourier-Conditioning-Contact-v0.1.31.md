---
title: "The Fourier conditioning contact is not locally compatible with BPST saturation"
subtitle: "Six-channel companion: an exact first-variation obstruction and a quantitative conditioning slope"
date: "2 January 2027"
geometry: margin=0.85in
---

## Result and scope

The charge-one construction in [Six channels realize the charge-one instanton, v0.1.2](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.2), retained unchanged in [v0.1.30](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.30), is a proposed smooth computer-assisted existence proof. Part III gives the universal worst-point bound $\kappa_+^2\ge 5/3$ for six channels and an exact **pointwise** equality example. Whether any global charge-one field attains that bound remains open. We address that particular equality example and its constant row/column phase and permutation orbit; we neither classify the equality locus nor claim global nonattainment.

Let $C$ be a smooth $6\times6$ unit-entry-modulus matrix field of constant rank four, with $K=\ker C$, projection $P_K$, and induced connection $\nabla^K=P_Kd$. Let $B=K^\perp$, and $\kappa_+^2=\sigma_1(C)^2/\sigma_4(C)^2$. Suppose at a point $p$ the matrix equals the example of Part III, up to constant row/column diagonal unitaries and permutations. Thus, writing $\zeta=e^{2\pi i/5}$, rows are indexed by $a=0,1,2$ and $\epsilon=\pm1$, and the six columns are a sign column and five Fourier columns:
$$
C_0{}_{(a,\epsilon),0}=\epsilon,\qquad
C_0{}_{(a,\epsilon),1+b}=\zeta^{ab}\quad (0\le b<5).
$$
All normalizations of this equality orbit below are constant, except for a **left** row dephasing which leaves $K$ pointwise unchanged.

**Theorem.** At this equality contact the coordinate section $P_K e_0$ has real differential of rank at most two, irrespective of any bound on nearby conditioning. In particular it cannot be a transverse zero of this rank-two complex bundle section.

If the squared positive-spectrum condition number is at most $5/3$ in a neighbourhood of $p$, then the curvature of $\nabla^K$ at $p$ is restricted to a one-dimensional real skew algebra in a fixed antiunitary real structure. Consequently such a neighbourhood cannot carry the BPST connection.

More quantitatively, equip the base with a Riemannian metric and write $T_X=(I-P_K)(d_XP_K)|_K$ for the second fundamental derivative. Set
$$
T_*=\max_{|X|=1}\|T_X\|_{\rm F},\qquad
\mu=\max_{\substack{|X|=|Y|=1\\X\perp Y}}\|F_K^-(X,Y)\|_{\rm F},
$$
where $F_K^-$ is the odd part under the antiunitary involution on $K_p$ specified below. If $\mu>0$, there exists a unit $X$ such that
$$
\liminf_{t\downarrow0}\frac{\kappa_+^2(C(\exp_p(tX)))-5/3}{t}
 \ \ge\ \frac{5\mu}{12T_*}>0. \tag{1}
$$
For the canonical BPST connection on the unit round sphere, $\mu=1/\sqrt2$. In that case (1) is at least $5/(12\sqrt2\,T_*)$, and, if $L_*=\sup_{|X|=1}\|d_X C\|_{\rm F}$ at $p$, it is also at least $5\sqrt3/(12L_*)$. This is a local first-variation obstruction, not a uniform global improvement of $\sqrt{5/3}$.

## Exact physical Fourier coordinates

All statements are invariant under constant row/column phases and permutations: left multiplication leaves the kernel, and right constant unitary multiplication transports it by a fixed unitary, preserving the projection connection up to that identification. Locally multiply rows by the appropriate smooth phases to make their sign-column entries exactly $\epsilon$ at every nearby point. This does not change $K$ or $C^*C$, nor any singular values. No varying column phase is used.

The right orthonormal Fourier basis of the five-column block is
$$
w_r=(0,\zeta^{-rb}/\sqrt5)_{b=0}^4,\qquad 0\le r<5.
$$
The left vectors $v_a=(e_{a,+}+e_{a,-})/\sqrt2$ and $u=(\epsilon)_{a,\epsilon}/\sqrt6$ are orthonormal. Direct summation gives
$$
C_0e_0=\sqrt6\,u,\quad C_0w_a=\sqrt{10}\,v_a\ (a=0,1,2),\quad C_0w_r=0\ (r=3,4).
$$
Thus the bright right basis is $(e_0,w_0,w_1,w_2)$, the dark basis is $(w_3,w_4)$, the two left null directions are the odd pair vectors with the three pair amplitudes summing to zero, and the positive squared singular spectrum is $(10,10,10,6)$.

Write the local angular derivatives in the row-dephased gauge as
$$
d_X C_{(a,\epsilon),1+b}=i\zeta^{ab}\phi_{a,\epsilon,b},\qquad \phi_{a,\epsilon,b}\in\mathbb R,
\quad d_X C_{(a,\epsilon),0}=0.
$$
For each real tangent direction $X$ define the real pair averages/differences $\phi_a^\pm(b)=(\phi_{a,+,b}\pm\phi_{a,-,b})/2$ and their Fourier coefficients
$$
f^\pm_a(k)=\frac15\sum_{b=0}^4 \zeta^{kb}\phi^\pm_a(b),\qquad f^\pm_a(-k)=\overline{f^\pm_a(k)}.
$$
The $a$th even and odd pair components of $(d_X C)w_r$ are respectively $i\sqrt5 f_a^+(a-r)$ and $i\sqrt5 f_a^-(a-r)$, in the unnormalized pair-amplitude convention. Differentiate $CP_K=0$ on $K_p$:
$$
 C_0T_Xw_r=-(d_XC)w_r,\qquad r=3,4. \tag{2}
$$
Because the image is orthogonal to the two left odd null directions, each of $f^-_a(a-r)$ must be independent of $a$. At $a=1$, the two frequencies are $-2,2$; reality therefore forces the two common values to be $\bar E,E$, respectively, for one complex $E=E(X)$. This uses the rank-four tangent equation, not any spectral optimization.

Put $A_a=f^+_a(1)$ and $D_a=f^+_a(2)$ (the name $D_a$ here is a scalar coefficient, not the physical diagonal isometry). From (2) and the displayed singular vectors the complete right second fundamental matrix is
$$
T_X=-i\begin{pmatrix}
 \sqrt5\bar E&\sqrt5 E\\
 D_0&A_0\\
 \bar D_1&D_1\\
 \bar A_2&\bar D_2
\end{pmatrix}. \tag{3}
$$
The factor $\sqrt5$ in the first row is exact: pairing $(d_XC)w_r$ with $u$ gives $i\sqrt{30}$ times the common odd coefficient, and dividing by $\sqrt6$ gives $i\sqrt5$.

Let $J_K$ exchange the two dark basis vectors and conjugate coefficients, and $J_B$ conjugate coefficients and exchange $w_0,w_2$, fixing $e_0,w_1$. Both are antiunitary involutions of square $+1$. Because $P_K e_0=0$ at the contact, its covariant and ordinary derivative there is $T_X^*e_0=i\sqrt5(E,\bar E)^T$. This lies in the anti-real plane of $J_K$, a real two-space. This proves the nontransverse assertion, without assuming that a zero necessarily has zero local index.

## Spectral saturation constrains the second fundamental derivative

Use the left Gram $CC^*$ to compute the first variation $H_X$ compressed into the three-dimensional eigenspace $\operatorname{span}(v_0,v_1,v_2)$ of eigenvalue ten. If $M_{ab}=f_a^+(a-b)$ for $a,b=0,1,2$, direct differentiation gives
$$
 H_X=10i(M-M^*),\qquad
 \|H_X\|_{\rm F}^2=200\bigl(|A_0-A_1|^2+|A_1-A_2|^2+|D_0-D_2|^2\bigr). \tag{4}
$$
Indeed, the normalized even-row compression of $(d_X C)C^*+C(d_X C)^*$ has entry $10i[f_a^+(a-b)-f_b^+(a-b)]$. The diagonal vanishes, and each off-diagonal difference contributes twice its squared modulus.

The simple eigenvalue six at $p$ is isolated from the zero eigenspace and the triple eigenvalue ten. It is the positive minimum eigenvalue on a sufficiently small neighbourhood and is differentiable. Its derivative in every direction is zero: in the right Gram the Rayleigh quotient on $e_0$ is the squared norm of the sign column, identically six, and at $p$ this vector is a simple eigenvector. The trace of the Gram is identically 36. If $\kappa_+^2\le5/3$ near $p$, then $36\le(1+3(5/3))\lambda_{\min}=6\lambda_{\min}$, so $\lambda_{\min}\ge6$. Moreover $\lambda_{\max}\le(5/3)\lambda_{\min}=10+o(t)$ on every curve through the contact. Every unit vector in the triple left top eigenspace has Rayleigh quotient ten at the contact; its first derivatives in both directions must vanish by this spectral upper bound. Polarization yields $H_X=0$ for every $X$. Formula (4) now says
$$
 A_0=A_1=A_2,\qquad D_0=D_2. \tag{5}
$$
The unreduced $D_1$ and common odd coefficient $E$ need not vanish.

For arbitrary rank-four jets define the real-form parts
$$
T_X^{\rm good}=(T_X-J_B T_X J_K)/2,\qquad
T_X^{\rm bad}=(T_X+J_B T_X J_K)/2.
$$
The map $T\mapsto J_B T J_K$ is a real orthogonal involution in the Frobenius metric, so the two parts have orthogonal squared norms. The first and third rows of (3) already have the requisite anti-real symmetry; the two paired exterior Fourier rows match exactly when $A_0=A_2,D_0=D_2$. In all cases direct substitution gives
$$
\|T_X^{\rm bad}\|_{\rm F}^2=\tfrac12(|A_0-A_2|^2+|D_0-D_2|^2).
$$
Subtract this from (4) divided by 200. The exact nonnegative difference is
$$
\frac{\|H_X\|_{\rm F}^2}{200}-\|T_X^{\rm bad}\|_{\rm F}^2
 =\tfrac12(|A_0-2A_1+A_2|^2+|D_0-D_2|^2). \tag{6}
$$
Thus $\|T_X^{\rm bad}\|_{\rm F}\le\|H_X\|_{\rm F}/(10\sqrt2)$; the algebraic constant in this jet estimate is sharp (take $A_0=-A_2\ne0,A_1=0,D_0=D_2$). Sharpness of the jet estimate does not assert realization of such a jet by an actual BPST field.

## Curvature restriction and a positive directional slope

The projection curvature, evaluated at the contact, is
$$
F_K(X,Y)=T_X^*T_Y-T_Y^*T_X.
$$
When (5) holds, (3) has $J_B T_X J_K=-T_X$ for every $X$. Hence $J_KF_K(X,Y)J_K=F_K(X,Y)$. In an orthonormal basis for the real structure, the anti-Hermitian matrices commuting with $J_K$ are real skew matrices, forming $\mathfrak{so}(2)$, of real dimension one. In the $(w_3,w_4)$ basis this is the span of $i\operatorname{diag}(1,-1)$. The BPST curvature at any point spans $\mathfrak{su}(2)$, of real dimension three, a contradiction. This proves the local nonattainment assertion.

Without a condition cap, put $F_K^-=(F_K-J_KF_KJ_K)/2$. The good-good and bad-bad curvature terms are even. Only four mixed products survive:
$$
F_K^-= (T_X^{\rm good})^*T_Y^{\rm bad}
 +(T_X^{\rm bad})^*T_Y^{\rm good}
 -(T_Y^{\rm good})^*T_X^{\rm bad}
 -(T_Y^{\rm bad})^*T_X^{\rm good}.
$$
The Frobenius product inequality, orthogonality of good/bad and (6) imply, with $H_*=\max_{|X|=1}\|H_X\|_{\rm F}$,
$$
\mu\le4T_*\frac{H_*}{10\sqrt2},
\qquad H_*\ge\frac{5\sqrt2\,\mu}{2T_*}.
$$
The latter is used only if $\mu>0$, which also implies $T_*>0$. For a trace-zero Hermitian three-by-three matrix $H$, $\|H\|_{\rm F}\le\sqrt2\|H\|_{\rm op}$: the sum of the eigenvalues on either sign is zero in combination, and with three eigenvalues the sole eigenvalue of one sign bounds the sum of the absolute values of the other two. Thus choose a maximizing unit direction and, if necessary, reverse it; the linearity $H_{-X}=-H_X$ gives $\lambda_{\max}(H_X)\ge H_*/\sqrt2$. On the curve $\exp_p(tX)$ the Rayleigh quotient of the corresponding unit vector in the triple eigenspace is $10+t\lambda_{\max}(H_X)+o(t)$, whereas the simple minimum is $6+o(t)$. Dividing yields
$$
\liminf_{t\downarrow0}\frac{\kappa_+^2-5/3}{t}\ge\frac{\lambda_{\max}(H_X)}6
 \ge\frac{5\mu}{12T_*}.
$$

For the unit round BPST normalization, the core manuscript computes $F=d\bar q\wedge dq/(1+|q|^2)^2$. The round metric is $4|dq|^2/(1+|q|^2)^2$, so on orthonormal real planes the three imaginary quaternion matrices have coefficient $1/2$. For any fixed unit $X$, varying $Y\perp X$ over its unit sphere realizes every half-unit imaginary quaternion, after an orthogonal change of tangent frame and a unitary gauge. Two of the three trace-free anti-Hermitian directions are odd under $J_K$. Thus $\mu=1/\sqrt2$ in this normalization. Finally (2), before any variable dephasing as well, gives $\|T_X\|_{\rm F}\le\|d_X C\|_{\rm F}/\sqrt6$ by the norm of the rank-four pseudoinverse. This yields the stated phase-speed form of (1). For a different conformal parametrization the corresponding local $\mu$ replaces the round value.

## Audit of the earlier construction and limits

The source reviewed is the actual public v0.1.30 tree at commit c22149c1e763960db3d2a14ec1c664a5a12a0009, not the older unresolved 06L stage. The following exact dependency checks matter for this companion:

* Part III's pointwise Fourier example gives the sign column and three duplicated mutually orthogonal Fourier rows, hence the spectrum and coordinate contact used above. Its numerical question is explicitly left open, distinct from existence.
* Part II section 8 uses the moving horizontal isometry $V=DFU$. Its equation $U'=-F^*D^*D'FU$ makes $V^*dV=0$ on scalar pulses and plateaux. For a Hopf frame $Z$ the equality $(VZ)^*d(VZ)=Z^*dZ$ checks the actual connection, not just its $c_2$. Compactness then converts the asserted everywhere rank to a positive fourth singular gap.
* The published gluing uses three simple coordinate returns of indices $+1,-1,+1$ for each original hole. Our rank-at-most-two differential at the canonical equality point excludes that point (up to the stated fixed coordinate orbit) at a transverse return. It does not show that the actual gluing passes through such a point, nor disprove the existence construction. Degenerate zeros can carry nonzero degree and are not excluded by the rank statement.

A fresh offline replay of the immutable source verified its full repository checksum manifest, the original 18-chart interval test (1,781,316 visits and 890,667 accepted leaves; 94 root-box inclusions in three enclosures), the coordinate inequalities, all transports and both exact fold seeds, matching the distributed 54-line verification log byte for byte. The independent original pointwise conditioning test also matched. These tests are not formal verification of the full smooth gluing; the mathematical reduction and continuous estimates still need independent human review.

The new computations are independent of the existence gluing. The first exact checker uses the fifth cyclotomic field to compare raw physical derivatives on all 30 dephased angular coordinate jets: 900 Fourier components, 120 left-null contrasts and 270 compressed Gram entries. The separate real-structure checker uses exact complex-rational coefficients (and the exact $\sqrt5$ normalization), verifies 105 full real-basis and pair-sum norm identities determining (6), the sharp defect example, 28 curvature pairs in the eight-real-dimensional cap-preserving tangent space, and all 196 mixed-jet curvature identities. Three half-quaternion generators independently give squared Frobenius norm $1/2$. The proofs concern every actual smooth rank-four germ through the stated contact; the finite checks do not assume that guessed independent jets integrate to phase matrices.

The problem still open is whether some **other** equality-contact type can permit a whole charge-one family with worst condition number $\sqrt{5/3}$, or whether the bound is only an infimum or admits a strict universal improvement. The new obstruction eliminates the concrete Fourier equality example as a local patch of an optimally conditioned BPST field. AI-assisted research draft, not externally peer reviewed.
