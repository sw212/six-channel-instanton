# Gap-free rejection of a specified nontrivial reference bundle

Stefan Welsh · 30 December 2026 · AI-assisted research addendum, human review pending.

Let \(Q:S^4\to\mathrm{Gr}_2(\mathbb C^5)\) be a continuous orthogonal projector with \(c_2(\operatorname{im}Q)\ne0\), not assumed to be a singular subspace of \(C\). Let \(C:S^4\to\mathbb C^{M\times5}\), \(M\ge3\), be continuous and entrywise unit modulus. Put \(r(x)=\|C(x)Q(x)\|_{\rm op}\), \(\rho=\sup r\), and \(m=\inf\sigma_3(C)\). Then
\[
 \rho\ \ge\ f_M(m)=\frac{m^2}{\sqrt{20M(M-1)+m^4/5}}.
\]
There is **no singular-gap assumption**. This bound concerns the residual against a specified nontrivial reference, not a claim about the Chern class of a gapless numerical kernel.

**Proof.** Dephase the first row by a continuous diagonal unitary and carry \(Q\) with it; \(r\), all singular values and the bundle class are preserved. If \(\rho<\sqrt5\), projection onto \(H=e^\perp\), \(e=(1,\dots,1)/\sqrt5\), embeds \(\operatorname{im}Q\) in \(H\), since \(\sqrt5|e^*k|\le r\|k\|\). The complex rank-two complement has second Chern class \(-c_2(Q)\). The five sections obtained by projecting \(v_i=5e_i-\sqrt5e\) onto that complement must vanish. As any three \(v_i\) are independent, at least three distinct contacts result. At a contact \(k=v_i+te\) belongs to \(\operatorname{im}Q\); \(\|k\|^2=20+|t|^2\le20+r^2\|k\|^2/5\). The first-row cancellation \(Cv_i=(I-we_1^*)Ck\), \(w=Ce/\sqrt5\), has norm \(\|w\|\le\sqrt M\). Comparing to the rank-one matrix repeating column \(i\) and omitting the zero first-row defect gives
\[
 \sum_{j=2}^5\sigma_j(C)^2\le
 \frac{2\sqrt{20M(M-1)}\,r(x)}{\sqrt{1-r(x)^2/5}}.
\]
The left side is at least \(2m^2\); monotonicity and rearrangement give the claimed bound. If \(\rho\ge\sqrt5\) the inequality is automatic. No step uses singular-subspace invariance of \(Q\).

**Finite mesh improvement.** For an independently verified \(h\)-net, sample errors \(\eta\), Lipschitz constants \(L,\Lambda\) for \(C,Q\), put \(D=\eta+Lh\),
\[
 a_v=\underline{\sigma_3(A_v)}-D,\qquad
 R_v=\overline{\|A_vQ(v)\|}+D+\sqrt{5M}\Lambda h .
\]
If \(a=\min_v a_v>0\) and \(\max_v R_v<f_M(a)\), reject. There is no separate test \(R_v<a_v\) required, nor any numerical estimate of \(\sigma_4\). More locally, set \(S_v=\sum_{j=2}^5(\max(0,\underline{\sigma_j(A_v)}-D))^2\). If every \(R_v<\sqrt5\) and every \(S_v>2\sqrt{20M(M-1)}R_v/\sqrt{1-R_v^2/5}\), reject, even if \(\sigma_3\) becomes small elsewhere. This follows because all possible Euler contact points are excluded by the local inequalities. Enclosures must be certified and the matrices, metric and reference projector evaluated in a common global ambient frame. Neither test certifies feasibility if it fails. No new charge-one or higher-charge realization, no claim of an optimal leakage constant.

**Sharpening (independent Astra Ultra audit).** At each contact put \(S=\sum_{j=2}^5\sigma_j^2\) (pad zeros for \(M<5\)). The rank-one comparator \(Cee^*\) has squared error \(5M-\|Ce\|^2\), so \(S\le5(M-\|w\|^2)\). Replace \(\sqrt M\) by \(\sqrt{M-S/5}\) in the exact first-row cancellation bound. Consequently
\[
 r\ge F_M(S):=\frac{S}{\sqrt{80(M-1)(M-S/5)+S^2/5}}.
\]
The function \(F_M\) increases on \(0\le S\le5M\): the sign of its derivative for positive \(S\) is that of \(80(M-1)(M-S/10)>0\). Using \(S\ge2m^2\) yields the strictly stronger gap-free global bound
\[
 \rho\ge\frac{m^2}{\sqrt{20(M-1)(M-2m^2/5)+m^4/5}}.
\]
For \(\rho\ge\sqrt5\) this again follows automatically from \(F_M(S)\le\sqrt5\). At a verified mesh, \(R_v<F_M(S_v)\) on all balls rejects the proposed nontrivial reference, without requiring a singular gap. This new pointwise sharpening also applies to the true bottom-two subbundle when gapped. It improves the previous universal bound, not an optimality assertion.

The bound strengthens the direct finite-mesh test in [the five-column robustness companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.4). The accompanying numerical fixtures test local algebra, not the global topology.

