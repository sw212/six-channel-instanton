# Charge-two instanton curvature: peak migration and moment transitions

Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research companion; not human peer reviewed.

The [balanced equal-scale charge-two density](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.17) has two antipodal curvature maxima, degenerating into a circle at one end of the family. Part I determines when an axial conformal boost merges these peaks. Part II shows that no purely transverse boost merges them. Part III determines curvature-moment asymptotics at both endpoints. These results concern the same family of connections, not a phase construction for charge two.

## I. Axial conformal boosts: two moving charge-two peaks and their exact merger threshold

06V-XXXV. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited working note; not human peer reviewed.

**Question.** The balanced representative of 06V-XXXIV already minimizes the peak. Where do the curvature maxima go if one deliberately observes that *same* instanton after a nonoptimal axial boost? Use $1<q=(3-s)/(1+s)\le3$, $J$ the balanced peak, $w$ round latitude, $T$ the real equatorial component. Reflect $w$ so that the inverse boost factor is $(1+rw)/\sqrt{1-r^2}$ with $0\le r<1$. All locations below are in **balanced target coordinates**; their conformal preimages are the observed maximizing points.

**Result.** For $1<q<3$ and $0<r<1$, there is exactly one maximizing latitude $0<w\le1$ and the maximizers there are $T=\pm\sqrt{1-w^2}$, with all three imaginary coordinates zero. These are one point if $w=1$. The pole is reached by a finite boost exactly when $q>\sqrt6$ and
$$
 r\ge r_* = \frac{h}{1-h},\qquad h=\frac{(3-q)(q+2)}{2q}.
$$
Here $r_*$ is used only when $q>\sqrt6$. For $q\le\sqrt6$ the maximizing latitude stays strictly below one for every finite boost. At $r=0,q<3$ the two balanced maxima have $w=0$. At $q=3$ the balanced maximizing circle is selected down to the pole by every nonzero boost.

**Proof.** At fixed $w$ the boost factor does not depend on $T$; strict increase of balanced density in $X=T^2$ from 06V-XXXIV gives $X=1-w^2$. From that notebook's exact boundary density, the boosted fourth root divided by $J^{1/4}$ is
$$
 H_r(w)=\frac{1+rw}{\sqrt{1-r^2}\,G(w)},\qquad
 G(w)=\frac{1+Bw^2}{\sqrt{1-Aw^2}},\quad
 A=\frac{3-q}{q+3},\quad B=\frac{A(q+1)}{q-1}.
$$
For $q<3$ both $A,B>0$, $A<1$; at $r>0$ the negative half is dominated by the positive half except at zero. The power series of $G$ on $[0,1]$ has nonnegative even coefficients, with strictly positive quadratic coefficient. Thus $G''>0$ throughout the interval. The sign of $H_r'$ is that of $N=rG-(1+rw)G'$, with $N(0)=r$ and $N'=-(1+rw)G''<0$. There is one interior zero if $N(1)<0$, and otherwise the unique maximum is $w=1$, including equality. Now $G'(1)/G(1)=A/(1-A)+2B/(1+B)=h$. The endpoint condition is $r/(1+r)\ge h$; some $r<1$ meets it iff $h<1/2$, equivalently $q^2>6$. At $q=3$ one has $G=1$ and the result is immediate.

**Local profiles.** For fixed $q<3$, set $\kappa=A/2+B$. The optimal latitude satisfies $w=r/(2\kappa)+O_q(r^3)$ at zero boost by the implicit function theorem and signed reflection. Substitution gives
$$
 \max_w H_r=1+\left(\frac12+\frac1{4\kappa}\right)r^2+O_q(r^4).
$$
For fixed $q\in(\sqrt6,3)$ at a merger from below one has
$$
 1-w = c(q)(r_*-r)+O_q((r_*-r)^2),\qquad
 c(q)=\frac{(1-h)^2 G(1)}{G''(1)}>0 .
$$
Indeed at the critical point $N_w=-(1+r_*)G''(1)$, $N_r=G(1)-G'(1)$. Thus the two real coordinates vanish as $|T|\sim\sqrt{2c(q)(r_*-r)}$, but the underlying gauge field stays in the same gauge-conformal equivalence class.

At $q=3$, the gain starts linearly instead: $\max H_r=\sqrt{(1+r)/(1-r)}$. For $d=3-q\downarrow0$ and $r/d\to\tau\in[0,\infty)$, the uniform first-order expansion is $H_r(w)=1+d[\tau w-5w^2/12+o(1)]$ on $[0,1]$ since $\kappa/d\to5/12$. Consequently the first-order gain divided by $d$ is the maximum of this quadratic in the limit and $w\to\min(6\tau/5,1)$. This is a crossover of the chart-dependent peak coordinates, not a new minimax representative or a phase realization.

**Verification.** The diagnostic constructs the derivative directly from the full boundary density and boost, independently of $G$, and compares its signs at a rational mesh with the threshold and meridian value comparisons. It also checks the endpoint case $q=5/2$, $r=r_*$ and the exactly degenerate $q=3$ limit. Independent symbolic identities plus rational-grid checks corroborate the analytic location proof; they are not a search over all conformal boosts.


## II. Transverse conformal boosts preserve the two charge-two peaks

06V-XXXVII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited working result; not human peer reviewed.

In contrast to the axial migration in 06V-XXXV, we consider a conformal boost directed along one imaginary stereographic coordinate of the balanced charge-two density of 06V-XXXIV. The following statements concern the locations in **balanced target coordinates**, before applying the inverse conformal map to recover observed points. They do not assert uniform separation in the boosted domain in the singular velocity limit.

**Theorem.** Let $1<q=(3-s)/(1+s)\leq3$, and let $0<r<1$ be the transverse boost velocity. For $q<3$, there are precisely two global maximizing points. Their latitude is zero, they have a common imaginary coordinate $z=z(q,r)\in(0,1)$ along the boost, their other two imaginary coordinates vanish, and their real coordinates are $T=\pm\sqrt{1-z^2}$. For $q=3$, the maximizing set is the full circle $T^2+w^2=1-z^2$ at that displaced imaginary coordinate. At fixed $q$, $z$ tends to a strictly interior point as $r\uparrow1$; in particular neither the pair nor the circle merges in the balanced coordinates.

**Proof.** Let $X=T^2$, $Y=w^2$ and $Z=|v|^2$ with $X+Y+Z=1$. The balanced density is
$$
E=64(q^2-1)^2M/D^4,\quad
D=(q+1)^2-(q-1)^2Y-4X,
$$
$$
M=(q-1)^2Y^2+(-2q^2+16q-22)XY+(10q^2-2)Y+4X^2+(2q^2+16q+22)X+(q+1)^2.
$$
At fixed $Z$, the conformal factor is maximized by aligning $v$ with the boost. With $X=1-Z-Y$, the derivatives in the latitude variable are
$$
D_Y=(3-q)(q+1),\qquad
M_Y=(3-q)[-6(q+3)+2(5-q)Z+6(3-q)Y].
$$
The bracket is negative: on the simplex the two positive terms are at most $\max(2(5-q),6(3-q))<6(q+3)$. Here $D>0$ on the simplex since $(q+1)^2>4$ and $(q+1)^2>(q-1)^2$. Also $M>0$: the mixed coefficient is at least $-8$ for $1\leq q\leq3$, and $(10q^2-2)Y\geq8Y\geq8XY$. Consequently the density strictly decreases with $Y$ for $q<3$. At $q=3$, both derivatives vanish, giving the whole circle at fixed $Z$.

On the face $Y=0$, let $z=\sqrt Z$, $c=2q^2+16q+22$, and define
$$
B(z)=(q+1)^2-4+4z^2,\quad P(z)=4(1-z^2)^2+c(1-z^2)+(q+1)^2,\quad G(z)=B(z)P(z)^{-1/4}.
$$
The boosted fourth root, up to positive constant factors independent of $z$, is $(1+rz)/G(z)$. On $[0,1]$ the positive function $B$ increases and is strictly convex, and $P>0$ decreases with
$P''(z)=48z^2-2(8+c)<0$.
The function $P^{-1/4}$ is positive, increasing and strictly convex by direct differentiation. Hence $G''>0$. The derivative of the objective has the sign of
$$
N(z)=rG(z)-(1+rz)G'(z),\qquad N'(z)=-(1+rz)G''(z)<0.
$$
At zero $N(0)=rG(0)>0$. At one,
$$
G'(1)/G(1)=\frac{q^2+8q+19}{(q+1)^2}>1.
$$
Thus $N(1)<0$ even for $r=1$, which proves uniqueness of the interior maximum, and continuity of the unique root through the formal limiting value $r=1$. The boost itself is not a smooth conformal diffeomorphism at that limiting velocity. Symmetry and the implicit function theorem give $z=rG(0)/G''(0)+O_q(r^3)$ at small $r$. One scalar bisection on $N$ suffices to find the maximizing points.

The rational check verifies the complete density restriction and derivative identities symbolically and checks 11,200 exact rational meridian intervals. The proof applies to pure transverse boosts, not arbitrary mixtures with an axial boost, and makes no higher-charge phase-realization assertion.

**Independent check.** Direct maximization of the original density, with 2,940 full-sphere comparisons, checks the reduction without relying on the candidate derivative or on a fitted bound. [Balanced density and hypotheses, v0.1.17](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.17).


## III. Charge-two curvature moments: a circle-to-two-peaks transition and the bubbling threshold

06V-XXXVI. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited; not human peer reviewed. All integrals use unnormalized round volume on the unit four-sphere. This concerns the known balanced charge-two representative, not a construction of phase rows. Write $s\in[0,1)$, $q=(3-s)/(1+s)$, $J=192(q+1)^2/[(q-1)^2(q+3)^2]$ and $F=E/J$ as in 06V-XXXIV.

### A crossover uniform across joint rates

Let $p\to\infty$ and $s\downarrow0$ along any joint sequence, allowing $s=0$. Then
$$
 \int_{S^4} F^p\,dv \sim \left(\frac{9\pi}{20p}\right)^{3/2}\Phi\left(\frac{20}{3}ps\right),
 \qquad \Phi(t)=\int_0^{2\pi}e^{-t\sin^2\theta}\,d\theta
 =2\pi e^{-t/2}I_0(t/2).
$$
There is no assumption that $ps$ has a finite limit. A circular maximum contributes three Gaussian normal dimensions at $s=0$. At $ps\to\infty$ the two angular maxima resolve and supply a fourth Gaussian factor: $\Phi(t)\sim2\sqrt{\pi/t}$. For fixed $s\in(0,1)$ the analogous isolated-peak formula is
$$
 \int F^p\,dv\sim\frac{2\pi^2}{p^2\alpha^{3/2}\sqrt\beta},\quad
 \alpha=\frac{2(q^2+4q+19)}{3(q-1)(q+3)},\qquad
 \beta=\frac{2(3-q)(3q+1)}{(q-1)(q+3)}.
$$
For $p>1$ these describe the conformally minimized moments, because the same balanced representative minimizes each such moment by 06V-XXXIV. No comparative conformal claim for $p<1$ is intended.

**Proof.** Parametrize the sphere away from a null set by $(T,v,w)=(\sqrt{1-|v|^2}\cos\theta,v,\sqrt{1-|v|^2}\sin\theta)$ with $v\in B^3$. The round measure in these coordinates is exactly $d^3v\,d\theta$: the angular metric contributes $1-|v|^2$, the transverse block determinant its reciprocal, and cross terms vanish. Set $\rho=|v|^2$, $z=\sin^2\theta$. With $X=(1-\rho)(1-z)$, $Y=(1-\rho)z$, insert the rational density $64(q^2-1)^2 M(X,Y)/D(X,Y)^4$ of 06V-XXXIV. Logarithmic differentiation gives
$$
 -\partial_\rho\log F|_{\rho=0,q=3}=20/9 \quad (0\le z\le1),\qquad
 -\partial_\rho\log F|_{\rho=z=0}=\alpha.
$$
At $\rho=0$ the exact boundary ratio is $F=(1-Az)^2/(1+Bz)^4$, where $A=(3-q)/(q+3)$ and $B=A(q+1)/(q-1)$. In particular $-\partial_z\log F|_{\rho=z=0}=2A+4B=\beta=(20/3)s+O(s^2)$. For fixed $s>0$ quadratic expansion at the two isolated angular maxima and Gaussian rescaling give the stated factor $2$. At $s=0$ the maximum is the whole circle and is strictly separated from its compact complement outside each tubular neighborhood.

For arbitrary joint rates $s\to0$, the radial expansion $\log F=\log F(0,z)-(20/9+O(s))\rho+O(\rho^2)$ is uniform in $z$. All denominators are bounded away from zero near the circle for small $s$. The ratio $F(\rho,z)/F(0,z)$ is uniformly strictly below one off a fixed tube by compactness at $s=0$ and continuity. Rescaling $v=p^{-1/2}y$ in the tube and bounding by $e^{-c|y|^2}$ gives the radial Gaussian equivalent uniformly in $z$. On the circle $\log F(0,z)=-(20/3)sz(1+O(s))$ uniformly in $z$ (the equality at $z=0$ is exact). Hence the angular integral is squeezed between $\Phi(t(1\pm O(s)))$ at $t=(20/3)ps$. Their ratios to $\Phi(t)$ tend to one: on bounded subsequences use continuity, and for $t\to\infty$ use two one-dimensional Gaussian neighborhoods of 0 and $\pi$. This proves the joint equivalent.

### Opposite limit: a moment transition at p = 1/2

Let now $q\downarrow1$ and hold $p>0$ fixed. Put $\lambda=\sqrt{(q-1)(q+3)}/2$ (asymptotic to the original scale $\ell$), $y=(v,w)\in B^4$, $r=|y|$. This chart has two sheets $T=\pm\sqrt{1-r^2}$ with volume $d^4y/\sqrt{1-r^2}$ per sheet. Put $m_q(y)=M(1-r^2,w^2)/[3(q+3)^2]$. Then exactly
$$
 F=m_q(y)\left(\frac{\lambda^2}{\lambda^2+r^2-(q-1)^2w^2/4}\right)^4,\qquad J\lambda^4=12(q+1)^2.
$$
The factor $m_q$ is uniformly bounded as $q\to1$ and is $1+O(r^2)$ near either pole. For $p>1/2$,
$$
 \int E^p\,dv\sim 2J^p\lambda^4\frac{\pi^2}{(4p-1)(4p-2)}.
$$
For $p=1/2$,
$$
 \int E^{1/2}\,dv\sim4\pi^2 J^{1/2}\lambda^4\log(1/\lambda).
$$
For $0<p<1/2$,
$$
 \frac{\int E^p\,dv}{J^p\lambda^{8p}}
 \longrightarrow 2\int_{B^4}\frac{m_1(y)^p r^{-8p}}{\sqrt{1-r^2}}\,d^4 y.
$$
This threshold describes integrability of the outer bubble tail, not conformal minimization at fractional $p$.

**Proof.** The exact formula follows by substitution of $X=1-r^2$, $Y=w^2$ in $D,M$. In $r\le1/2$, rescale $y=\lambda u$; for $p>1/2$ the integrand after extracting $J^p\lambda^4$ is dominated by $C(1+|u|^2)^{-4p}$ and converges to that function without the constant. In $r\ge1/2$ the contribution is $O(J^p\lambda^{8p})$ since the chart Jacobian is integrable. The whole-space integral is $\pi^2\Gamma(4p-2)/\Gamma(4p)$. At $p=1$ the predicted total energy tends to $16\pi^2$. At $p=1/2$ on $r\le1/2$, the factor $m_q^{1/2}/\sqrt{1-r^2}=1+O(r^2)$ uniformly (shrink the ball to a smaller fixed radius if necessary). The anisotropy changes the denominator by a relative $O((q-1)^2)$. Consequently its leading integral per pole after factoring out $J^{1/2}\lambda^4$ is $2\pi^2\int_0^{1/2}r^3/(\lambda^2+r^2)^2\,dr=2\pi^2\log(1/\lambda)+O(1)$; all remaining relative errors vanish. Below the threshold $C r^{-8p}/\sqrt{1-r^2}$ provides integrable domination in $B^4$ and gives the final limit.

**Provenance.** Input: the exact balanced charge-two density in 06V-XXXIV (six-channel v0.1.17). These are analytic consequences of that density. Exact derivative/substitution checks and quadratures are reproducibility diagnostics, not independent experimental measurements or peer review.

**Independent check.** Direct quadrature of the full rational density covers the circular, intermediate and isolated-peak regimes; at the other endpoint it checks outer, core and logarithmic coefficients separately. The definite integrals in the proof supply the coefficients. [Balanced density and hypotheses, v0.1.17](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.17).


