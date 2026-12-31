# 06V-XXIII. Sharp row counts for nonattainment of the five-column charged residual

Let $C:S^4\to M_{M,5}(\mathbb C)$ be smooth and entrywise unimodular; use the continuous extremal-flag hypothesis and notation $m=\max\sigma_4$, $t=\min\sigma_2$ of the [variable five-column minimax and attainment companions](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.9). The ordered $\sigma_j$ are the five square roots of the ambient Gram eigenvalues, including zeros. The flag consists of continuous mutually orthogonal Gram-invariant top and bottom two-planes realizing those respective pairs of extreme eigenvalues. The charge is $\langle c_2(K),[S^4]\rangle$. The earlier formula gives minimax $m$ at the bottom-plane charge and $\max(m,t)$ at every other charge. The optimization variable is any continuous complex rank-two subbundle of the trivial five-bundle, measured by the uniform operator norm of $C$ restricted to it. This is not an ASD or prescribed-connection problem. We construct three exact thresholds: the least row count for nonattainment is **four** if $m=t>0$, **two** if the optimum is zero, and **five** if the matrix is required to have full column rank everywhere. In each example the bottom-plane charge is zero; all nonzero charges have the announced exact infimum but fail to attain it. Approximating sequences exist by 06V-XX. We do not claim that this classifies every matrix at the threshold.

## Four rows and five columns: one strictly slack direction does not suffice

Let $f(q)=(1-q_5)/2$ on $S^4$, vanishing precisely at the north pole $p$. Choose sufficiently small $\delta>0$ and set $z=e^{i(\pi/2+\delta f)}$. Use rows
$$
 \begin{pmatrix}
 1&1&B&B&B\\
 1&1&z&1&1\\
 1&1&1&z&1\\
 1&1&1&1&z
 \end{pmatrix}.
$$
Write $w=z+2$, $c=|z-1|^2$, $T=11+|w|^2=20-2c$. A fixed orthogonal decomposition of column space consists of the duplicate-column difference, two nontrivial last-three Fourier modes, and the symmetric two-space. The squared singular values are respectively $0$, $c,c$, and those of the symmetric block's Gram, where the block in normalized symmetric bases is
$$
 S=\begin{pmatrix}\sqrt2&\sqrt3 B\\ \sqrt6 & w\end{pmatrix}.
$$
Its squared Frobenius norm is $T$, and $|\det S|^2=2|w-3B|^2$. To set the smaller eigenvalue to $2$, take
$$
 h=\frac{|w|^2+9-(T-2)}{6|w|}=0,\qquad B=i\,w/|w|.
$$
In fact $h$ vanishes identically, not just at the pole. Thus the symmetric Gram eigenvalues are $2,T-2$. At $p$ the full sorted spectrum is $(14,2,2,2,0)$. For small positive $\delta$ it is $(T-2,c,c,2,0)$ with $c>2$ away from $p$, so $m=t=\sqrt2$. The symmetric low and high eigenlines are smooth even at $p$ because the two eigenvalues within the symmetric block remain distinct. Their dependence only on $f$ gives trivial line bundles. Together with the fixed difference line and a fixed choice of one Fourier mode they give continuous extremal planes.

For cost $\sqrt2$, the Gram minus $2I$ restricts to a nonpositive quadratic form on $K_q$. Off $p$ the ambient form has three positive, one zero, and one negative direction. A two-plane contains a nonzero vector orthogonal to the negative line. Such a vector must lie in the zero line, since the form on the remaining directions is positive off that line. Hence $K_q$ contains the symmetric low eigenline for every $q\ne p$. By continuity it contains that same line at $p$. The quotient is another complex line; $H^2(S^4;\mathbb Z)=0$ and the Whitney product imply $c_2(K)=0$. This is nonattainment even with $\sigma_5<t$ everywhere (one strictly slack direction at the minimizing contact), unlike the sufficient condition $\sigma_4<t$ there in XXII. Fewer than four rows force $\sigma_4=0$ identically, precluding equal *positive* thresholds. By XXII, unequal thresholds always attain for all charges under the flag hypothesis.

## Five rows and five columns: a full-rank phase counterexample

Use the circulant with generating row $(Z,1,e^{iu},e^{iu},1)$, $u=\delta f$. Its fixed Fourier basis has Gram eigenvalues $A_0$, $A_1$ twice and $A_2$ twice, where $A_j=|Z+2\cos(2\pi j/5)+2\cos(4\pi j/5)e^{iu}|^2$. Take $Z=e^{i\alpha}$ and start at $(\alpha,u)=(\pi/2,0)$. At this point $A_0=17$, $A_1=A_2=2$, and $\partial_\alpha A_1=2$. The real implicit-function theorem supplies a smooth $\alpha(u)$ making $A_1=2$. Explicitly, put $w=2\cos(2\pi/5)+2\cos(4\pi/5)e^{iu}$, $h=(1-|w|^2)/(2|w|)$; then $Z=(w/|w|)(h-i\sqrt{1-h^2})$, smooth near $u=0$ since $w(0)=-1$, $h(0)=0$. The derivative of $A_2-A_1$ in $\alpha$ at $u=0$ vanishes identically; its $u$ derivative at the base is
$$
 4\big(\cos(8\pi/5)-\cos(4\pi/5)\big)=2\sqrt5>0.
$$
Independently, $|2a+2be^{iu}|=|2b+2ae^{iu}|$ for $a=\cos(2\pi/5)$ and $b=\cos(4\pi/5)$, so along the implicit solution the exact difference is $A_2-A_1=2\sqrt5(\cos(u-\alpha)-\cos\alpha)$. Its right derivative at zero agrees. Thus for all small $u>0$, $A_0>A_2>A_1=2$; at $u=0$ the four nonconstant modes tie. Constant Fourier directions supply a flag, and $m=t=\sqrt2$. Away from the pole the Gram minus $2I$ is positive semidefinite with fixed two-dimensional kernel, forcing any optimal $K$ to coincide with that plane on a dense set and hence globally. All nonzero charges fail to attain. Full column rank requires at least five rows.

## Two rows suffice at zero threshold, but one does not

Let the rows be $(1,1,1,1,1)$ and $(e^{i\delta f},e^{i\delta f},1,1,1)$ with $0<\delta<2\pi$. Off $p$ the kernel is the *fixed* three-plane defined by $x_1+x_2=0=x_3+x_4+x_5$. At $p$ the rank is one, so $m=t=0$. Take a constant bottom plane within this three-plane, and take the orthogonal complement of the whole three-plane as the top two-plane. Any continuous $K$ with cost zero must lie inside the same fixed three-plane globally. Its quotient there is a line, so $c_2(K)=0$. With just one unimodular row the kernel is a trivial four-plane bundle: a smooth diagonal unitary identifies it with the zero-sum hyperplane. Every integer charge can be realized in that four-plane by pulling back the quaternionic Hopf line along a map $S^4\to S^4$ of appropriate signed degree; cost zero is attained. The zero optimum here concerns charged comparison planes, not a constant-rank-two kernel of the phase matrix.

## Further direction

The small-row result settles the row-count question and refutes replacing two strict bottom directions with one. It leaves open the general contact-locus criterion for attainment when $m=t$; in particular, can changes in the zero line along an extended contact set permit a charged optimizer when $\sigma_4=t$ at all minimizing contacts? The proofs here are exact, not based on sampled eigenvalues. No global charged phase realization or connection classification is inferred.

## Independent square construction with freely prescribed nearby Fourier eigenvalues

For the square example a more flexible local synthesis is available. Let $\zeta=e^{2\pi i/5}$ and $v_j=\zeta^{j^2}e^{i\theta_j}$, $j\in\mathbb Z/5$, with $\sum_j\theta_j=0$ to remove the common phase. Its periodic autocorrelations $R_k=\sum_j\bar v_jv_{j+k}$ give $R_0=5$, $R_{-k}=\bar R_k$ and $R_k(0)=\zeta^{k^2}\sum_j\zeta^{2kj}=0$ for $k\ne0$. Direct differentiation gives
$$
 dR_k=i\zeta^{k^2}(\zeta^{-2k^2}-1)\sum_j\zeta^{2kj}\,d\theta_j .
$$
Every displayed factor for $k\ne0$ is nonzero and $2k$ permutes the nonzero Fourier frequencies. Hence the real derivative from the four-dimensional real mean-zero tangent to the space of conjugate-symmetric nonzero autocorrelations has zero kernel, and is an isomorphism. Taking the discrete Fourier transform of $(R_k)$ gives the real Gram eigenvalues of the circulant (up to reversing the Fourier labels). The inverse-function theorem therefore realizes *every* sufficiently small perturbation of $(5,5,5,5,5)$ of sum 25 by an exact smooth choice of five phases. For instance choose eigenvalues $5+\varepsilon(4-3f/2,-1+f,-1+f/2,-1,-1)$ for all sufficiently small positive $\varepsilon$; compactness places the whole trajectory in the same inverse neighborhood. This gives a second full-rank counterexample, with the same unequal upper three eigenvalues as XXII away from the pole. This local result for circulant Grams is not a claim of arbitrary noncirculant Gram synthesis or of global invertibility.

## Audit and provenance

The threshold statements are about nonattainment among charged comparison planes with a continuous extremal flag, not BPST existence or a new charge-two construction. An independent AI-assisted audit checked the global extension of the forced line at the one-point contact, the quotient-line Chern argument, the zero-cost four-plane clutching construction, all three row lower bounds, and the conjugate-paired real differential in the local Fourier synthesis. Besides direct Gram replays, the checker evaluates the four-row Gram characteristic polynomial in exact finite-field arithmetic using both signs of the square root at distinct phase samples. For the chirp it checks the four-by-four derivative determinant at primitive fifth roots in three prime fields. These are finite diagnostics of the algebra, not substitutes for the global arguments. Research note dated 31 December 2026; not human peer reviewed.
