# Two-vector compression and gauge-invariant derivative budgets

Stefan Welsh · 30 December 2026 · AI-assisted research companions, human review pending. The two parts give independent necessary obstructions; the charge-one proof and all prior manuscripts remain unchanged.

# Part I. Two-vector compression for the gap-free five-column obstruction

06V-XVI · Stefan Welsh · 30 December 2026 · AI-assisted research addendum; human review pending.

Use the setting of the [gap-free reference theorem](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.5), with continuous unit-phase \(M\times5\) matrices, continuous rank-two reference \(Q\) of nonzero second Chern class on the sphere \(S^4\), and \(M\ge3\). Set \(S(C)=\sum_{j=2}^5\sigma_j(C)^2\), padding singular values by zero if necessary. Define, for \(0\le S\le5(M-1)\),
\[
 B=M-1,\quad P=M-S/5,\quad q=\sqrt{1-S/(5B)},\quad d=B(1-q)^2,\quad H=4P+d.
\]
Then define
\[
 \Phi_M(S)=\sqrt{\frac{10d}{H+\sqrt{H^2-16d}}}.
\]
The following stronger contact bound does not assume any singular gap. At each Euler contact for the reference, if \(r=\|CQ\|<\sqrt5\), then \(r\ge\Phi_M(S(C))\). Consequently with \(m=\inf\sigma_3(C)\) and \(\rho=\sup r\),
\[
 \rho\ge\Phi_M(2m^2).
\]
Also reject from a finite mesh exactly as in XV, replacing its local contact threshold by \(R_v<\Phi_M(S_v)\) at every vertex. This requires certified \(R_v<\sqrt5\) to use the contact theorem, automatic in the strict test since \(\Phi_M\le\sqrt5\). If a lower bound \(S_v>5(M-1)\) is certified, the data are already incompatible with unit phases. There is no claim that either bound is globally sharp.

## Proof: use both components of the lifted vector

Dephase the first row; carry the reference bundle with it. All singular values and residuals are preserved. In this gauge \(e=\mathbf1/\sqrt5\), \(H_0=e^\perp\), and projection of the dephased reference to \(H_0\) is injective when \(\rho<\sqrt5\): a unit vector along \(e\) already has first-row residual \(\sqrt5\). Its projected image has rank two and its complement in \(H_0\) has nonzero second Chern class by Whitney multiplication and \(H^2(S^4)=0\). Projecting each \(v_i=5e_i-\sqrt5 e\) into this complement gives a section that must vanish because its Euler class is nonzero; no three of the five \(v_i\) can lie in a common two-plane. Thus the five labelled tests encounter at least three distinct points. At a contact of coordinate \(i\), the reference contains \(k=v_i+t e\), with \(v_i=5e_i-\sqrt5 e\), \(t\in\mathbb C\).

In addition multiply rows by conjugates of their \(i\)-th entries. This preserves the residual and singular values and leaves the first row unchanged. The \(i\)-th column now consists of ones. Let \(w=Ce/\sqrt5\) be the column of row averages; \(w_1=1\) and \(|w_l|\le1\). By the best-rank-one Frobenius inequality applied to the matrix \(Cee^*\),
\[
 S(C)\le\|C-Cee^*\|_F^2=5(M-\|w\|^2),
\]
in particular \(S(C)\le5B\). Put \(\eta=\|w_{2:M}\|/\sqrt B\le q\). Write \(\alpha=1-t/\sqrt5\). Then the exact relations are
\[
 Ck=5(\mathbf1-\alpha w),\qquad
 \|k\|^2=5(4+|1-\alpha|^2).
\]
Set \(\beta=r^2/5<1\). Using the first entry and the reverse triangle inequality on the remaining entries,
\[
 (1-\beta)|1-\alpha|^2+B(1-|\alpha|\eta)^2\le4\beta.
\]
Since \(|1-\alpha|\ge|1-|\alpha||\), minimizing the left side over \(z=|\alpha|\ge0\) gives
\[
 \frac{(1-\beta)B(1-\eta)^2}{1-\beta+B\eta^2}\le4\beta .
\]
The quotient on the left is nonincreasing in \(\eta\in[0,1]\), so it remains necessary with \(\eta\) replaced by \(q\). Multiplying its positive denominator and writing \(P=1+Bq^2\), we get
\[
 4\beta^2-(4P+d)\beta+d\le0 .
\]
This quadratic has nonnegative discriminant: at \(\beta=0\) its value is \(d\ge0\), and at \(\beta=1\) it is \(4(1-P)\le0\). The smaller root lies in \([0,1]\) and is \(2d/(H+\sqrt{H^2-16d})\). Therefore \(r\ge\Phi_M(S(C))\). Monotonicity of this bound in \(S\) also follows directly from the quotient inequality before multiplication, since \(q\) decreases with \(S\); at \(q=0\) it follows by continuity. If \(r\ge\sqrt5\), the inequality is automatic. The bound \(S(C)\le5B\) holds after first-row dephasing anywhere on the sphere, regardless of contacts, so the global substitution \(S\ge2m^2\) is legitimate even if \(\rho\ge\sqrt5\). For \(\rho<\sqrt5\), XV gives the nonempty contact set; in fact at least three distinct contacts satisfy the bound.

## Comparison with the simpler previous expression

The initial bound in XV was \(S\le2\sqrt{20M(M-1)}r/\sqrt{1-r^2/5}\). Merely retaining the rank-one-comparator estimate on \(\|w\|^2\) in that proof gives the intermediate result
\[
 r\ge\Psi_M(S)=\frac{S}{\sqrt{80B(M-S/5)+S^2/5}}.
\]
The new bound dominates this as well, as \((1-q)^2\ge(1-q^2)^2/4\) implies \(d\ge S^2/(100B)\), while the denominator in the quotient is \(P-\beta\le P\). Thus the quadratic inequality implies \(\beta\ge d/(4P+d)\ge\Psi_M(S)^2/5\). The first comparison remains valid when \(\beta\ge1\), because \(\Psi_M\le\sqrt5\); the new threshold is strictly greater than the prior threshold for \(S>0\).

## Scope of extremality

The scalar compression is exact as a function of the specified row-average norm alone when the minimum residual is below \(\sqrt5\): for fixed \(\eta\), take \(w=(1,\eta,\ldots,\eta)\) and real \(\alpha\ge0\) minimizing the quotient. Such averages with the \(i\)-th entry fixed to one can be realized by the other four unit phases in conjugate pairs (choose two pairs with cosine \((5\eta-1)/4\)). But the actual spectral tail \(S(C)\) can be smaller than \(5(M-\|w\|^2)\), and the local vector need not belong to a global nontrivial reference with small residual. Neither pointwise nor global sharpness as a function of \(m\) follows. The diagnostic script checks scalar algebra and representative contact matrices, not topology.


## Reproducibility and limitations

Run `python3 verification/five_column_compression.py` with NumPy. The independent tests use exact rational characteristic polynomials on the two-dimensional extremizing configuration, including the repeated-root boundary, and test complex row/column rephasings without presupposing a real phase array. The companion is a quantitative five-column exclusion test, not an existence proof, a new instanton, or a statement that the inequalities are sharp over globally nontrivial bundles.


# Part II. A derivative and plaquette budget for topological charge

Stefan Welsh · 30 December 2026 · AI-assisted research addendum; human review pending.

On the unit round \(S^4\), let \(C\) be smooth, with \(N\ge3\) columns and a smooth rank-two bottom right singular bundle \(K\) separated by \(g(x)=\sigma_{N-2}-\sigma_{N-1}>0\) (zero-pad the singular spectrum). Set \(L(x)=\sup_{|X|=1}\|d_XC\|_F\). Then
\[
 |\langle c_2(K),[S^4]\rangle|\le\frac{3}{\pi^2}\int_{S^4}(L/g)^4\,d{\rm vol}\le8\sup(L/g)^4 .
\]
No unit-modulus, exact-rank or ASD assumption is needed.

For the bottom projection \(P\), differentiating \(C^*C\) in singular-vector bases gives the off-diagonal derivative block \(T_X=(I-P)d_XP|_K\). Each entry has the two derivative entries divided by \(\sigma_a-\sigma_i\), weighted by \(\sigma_a/(\sigma_a+\sigma_i)\) and \(\sigma_i/(\sigma_a+\sigma_i)\), where \(a\) is a top and \(i\) a bottom index. Terms with unavailable left vectors have zero coefficient. By weighted Cauchy–Schwarz, summing over the disjoint top–bottom and bottom–top blocks gives \(\|T_X\|_F\le L/g\). The projection curvature on an orthonormal frame is \(F_{ij}=T_i^*T_j-T_j^*T_i\), hence \(\|F_{ij}\|_F\le2(L/g)^2\). The trace-curvature square has zero integral since \(H^2(S^4)=0\). In the remaining Chern–Weil term, expanding \({\rm tr}(F\wedge F)\) into its three complementary index pairs and applying \(2ab\le a^2+b^2\) yields \((8\pi^2)^{-1}\int\sum_{i<j}\|F_{ij}\|_F^2\), hence the asserted coefficient and the volume factor \(8\pi^2/3\).

The fourth-root exponent is attained up to a fixed constant in the **topological** category: compose the smooth charge-one matrix with a degree-\(k\) map, constructed by inserting the same smooth degree-one ball map, constant on a collar, into \(|k|\) disjoint radius-\(\asymp |k|^{-1/4}\) balls in a fixed chart, reversing orientation for negative \(k\). This has Lipschitz constant \(O(|k|^{1/4})\), preserves the positive singular gap, and multiplies \(c_2\) by \(k\). This is not an assertion that the pullback connection is ASD at higher charge; the constant 8 is not shown optimal. The classical disjoint-ball degree method is discussed by [Gromov](https://repo-archives.ihes.fr/FONDS_IHES/I_Prepublications/GROMOV/1990-1995/M_94_06/M_94_06_web.pdf#page=74). The accompanying finite diagnostics check the differentiated Gram equation and the pointwise curvature estimate. They do not realize a high-charge ASD field.

**Gauge-invariant, anisotropic refinement.** For a smooth entrywise unit-phase \(M\times N\) family with \(N\ge4\), choose global real phases \(\Phi=(\phi_{ij})\), possible on simply connected \(S^4\). Let \(\Phi^\circ=P_M\Phi P_N\), with \(P_d=I-\mathbf1\mathbf1^T/d\), and define \(H(X,Y)=\langle d_X\Phi^\circ,d_Y\Phi^\circ\rangle_F\), \(L^\circ=\sup_{|X|=1}\sqrt{H(X,X)}\). This is the simultaneous orthogonal removal of row and column phase motion. In terms of locally differentiated four-entry phase products,
\[
 H(X,X)=\frac1{MN}\sum_{i<i',j<j'}|d_X(\phi_{ij}-\phi_{ij'}-\phi_{i'j}+\phi_{i'j'})|^2 .
\]
The factor follows by applying the pairwise variance identity in the two index directions. Rephasing by global diagonal unitaries preserves the singular gap and identifies the bottom bundle, but a column rephasing generally changes its projected connection.

Apply the differentiated Gram bound to \(e^{i\Phi^\circ}\) in every tangent direction. The pulled-back trace metric \(G_K(X,Y)=\operatorname{Re}\operatorname{tr}(T_X^*T_Y)\) therefore satisfies \(G_K\preceq g^{-2}H\). It uses the off-diagonal block, not the full projection derivative (whose squared norm is twice as large). Determinant monotonicity, also at singular \(H\) by continuity, bounds the local four-volume by \(g^{-4}\sqrt{\det H}\). Lim, Jung and Yang, [A periodic table of quantum geometric inequalities, Theorem S2 (trace-metric normalization)](https://arxiv.org/html/2612.21554v1), use the classical Pontryagin comass to establish the sharp Grassmannian \(\operatorname{ch}_2\)-density bound \(3/(2\pi^2)\) times this volume when the occupied and empty ranks are at least two. On \(S^4\), integration of \(c_1^2\) vanishes, so
\[
 \boxed{|k|\le\frac{3}{2\pi^2}\int_{S^4}g^{-4}\sqrt{\det H}\,d{\rm vol}\le4\sup(L^\circ/g)^4.}
\]
The two occupied/two empty quaternionic tangent plane with unit quaternion matrices divided by \(\sqrt2\) has six curvature matrices of squared Frobenius norm two, attaining the Grassmannian density. This checks the normalization, but does not establish a global optimal constant for phase matrices. The independently audited centered formula measures topological charge, not invariance of the actual ASD connection.


## Verification of Part II

Run `python3 verification/phase_derivative_budget.py` with NumPy. The replay covers 1,920 differentiated rectangular Gram blocks, 480 complementary curvature bounds, 200 plaquette variance/rephasing tests and quaternionic normalization. Independent analytic checks include the cited trace-metric comass and 100 finite-difference projector tests. These local tests are not a global high-charge ASD simulation.
