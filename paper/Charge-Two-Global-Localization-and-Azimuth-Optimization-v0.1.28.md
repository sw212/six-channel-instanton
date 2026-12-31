# Charge-two conformal moments: global tilt tolerances, rapidity retuning and the azimuth price

## Global localization and uniqueness of constrained finite-tilt retuning

06V-LXII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Keep the balanced equal-scale, fixed-polynomial setting and notation of 06V-LXI. Every sequence of boosts with normalized regret $(F_{\max}-F)/(\epsilon^2D_*)$ bounded satisfies
$$
 |D-D_*|=O(1),\qquad \theta=O(\lambda).
$$
The converse is immediate from LXI, with its full limiting profile. Thus an $o(\epsilon^2D_*)$-optimal sequence necessarily and sufficiently has $D-D_*\to0$ and $\theta/\lambda\to0$. For any bounded prescribed tilt $a=\theta/\lambda$, and any azimuth, the *global* optimizer over $D\ge0$ is unique for small $\lambda$ and has $D=D_*-\tfrac12\log(1+a^2/2)+o(1)$, uniformly on bounded $a$ and all azimuths. Its regret and peak limits are the LXI values, now over unrestricted rapidities. These statements concern the conformal charge-two moment, not existence of phase rows.

**Radial compactness is not assumed.** Put $L=\log(1/\lambda)$ and $c=\lambda^{-\alpha}$ with fixed $0<\alpha<2$. The axial gain $F_{\max}-1\sim\epsilon^2D_*^2/2$ by LIV, and $D_*\to\infty$. Every bounded-regret sequence therefore has $F\ge1$. The estimates used in LIV apply to this entire superlevel, not just to the exact maximizers: the cap/Jensen argument excludes $D>2L+C$, and the reflected positive cap bound implies $e^{2D}\le Cc(1+L)^2$ throughout $F\ge1$. In the ball enlarged by a fixed multiplicative factor in the last bound, write $b=vP+w$, $w\perp P$. The estimate
$$
 (F-1)/\epsilon=-\tfrac12\log(1+|w|^2)+o(1)
$$
is uniform there, hence $F\ge1$ implies $w=o(1)$. LIV also gives the uniform $C^2_w$ comparison on a small fixed tube, so the transverse Hessian satisfies $F_{ww}\le-c_0\epsilon I$ throughout that tube inside the original radius. The segment $(v,tw)$ for $0\le t\le1$ only decreases rapidity. Reflection gives $\partial_wF(v,0)=0$. Integrating this Hessian bound yields
$$
 F(v,0)-F(v,w)\ge\tfrac12c_0\epsilon|w|^2 .
$$
The axialized boost therefore also has bounded normalized regret, and $|w|=O(\sqrt{\epsilon D_*})$.

To localize the axial rapidity $s=\operatorname{arsinh}|v|$, let $s_c$ solve $\sinh(2s_c)=4cs_c$. LIV proved the uniform axial approximation $F(s,0)=1+\lambda^4 H_c(s)+o(\epsilon^2)$ throughout the enlarged ball, with $H_c(s)=4c(2cs^2-\sinh^2s)$. The model increases up to $s_c$ and decreases thereafter for $s\ge0$. Also $D_*=s_c+o(1)$. At $s_c\pm K$, $K>0$ fixed, the axial normalized losses tend respectively to $g_0(\pm K)$, where $g_0(d)=(e^{2d}-1)/2-d$ by LXI. These two points are inside the enlarged ball eventually, since $e^{2s_c}\asymp c s_c$ and its upper radius has $e^{2D}\asymp c (1+L)^2$; the multiplicative margin tends to infinity for every fixed $K$. Both $g_0(\pm K)$ tend to infinity as $K\to\infty$. Monotonicity of the model and the uniform absolute error then exclude every $s$ outside $[s_c-K,s_c+K]$ for any prescribed bounded loss after choosing a sufficiently large fixed $K$. We have not assumed monotonicity of the true axial moment outside that interval.

Since $D=\operatorname{arsinh}\sqrt{v^2+|w|^2}$ differs from $s$ by at most $|w|=o(1)$, the radial displacement is bounded. Now $|w|=\sinh D\sin\theta$, $\lambda e^{D_*}\asymp\sqrt{\epsilon D_*}$, and $0\le\theta\le\pi/2$ imply $\theta=O(\lambda)$. This proves global compactness of every fixed regret sublevel in the scaled coordinates. It proves the little-$o$ assertion as well, since $g_a(d)=(e^{2d}-1)/2-d+a^2e^{2d}/4$ is nonnegative and its sole zero on $a\ge0$ is $(0,0)$.

**Strict radial curvature in the localized chart.** To establish uniqueness rather than only the limit of the optimal location, differentiate with respect to $D$ at fixed direction, $p,\lambda$. The identity $\mathbb E Z=\tfrac12\mathbb E\log(1+hR)$ from LXI gives
$$
 (\mathbb E Z)'=\tfrac12(h'/h)\mathbb E Q,\quad
 (\mathbb E Z)''=\tfrac12(h''/h)\mathbb E Q-
 \tfrac12(h'/h)^2\mathbb E Q^2,\qquad Q=hR/(1+hR).
$$
On compact scaled windows $h\lambda^2\to0$, $h'/h\to2$, $h''/h\to4$. Uniform integrability of $R/\lambda^2$ yields $\mathbb E Q/(h\lambda^2)=2+a^2+o(1)$ and $\mathbb E Q^2/(h\lambda^2)=o(1)$ (truncate $R/\lambda^2$ first). Moreover $Z_D=(\sinh D+x\cosh D)/B$, $Z_{DD}=R/B^2=1-Z_D^2$, $|Z_D|\le1$. We have $\mathbb E|Z_D-\operatorname{sgn}x|\le e^{2D}\mathbb E R=o(1)$ using $\partial_x Z_D=B^{-2}$, and $\mathbb E|Z-D\operatorname{sgn}x|=o(1)$ by LXI. Hence $(\mathbb E Z^2)'=2D+o(D_*)$, and $|(\mathbb E Z^2)''|\le2+2D e^{2D}\mathbb E R=O(1)$ because $\epsilon D_*^2\to0$. Differentiating the bounded exponential Taylor remainder twice costs $O(\epsilon^3(1+D)^3)=o(\epsilon^2D_*)$ since the first two derivatives of $Z$ are bounded. The normalized regret converges on the compact chart also in its first two *radial* derivatives, to $g_a'(d)=(1+a^2/2)e^{2d}-1$ and $g_a''(d)=2(1+a^2/2)e^{2d}>0$.

At any bounded prescribed $a$, trial $D=D_*$ has uniformly bounded normalized loss. A global optimal $D\ge0$ exists by continuity and the reciprocal cap bound beyond $2L+C$; its improvement is above the balanced value for small $\lambda$. By the first part all such optimizers lie in a common fixed compact $d$ interval (contradiction by sequences). The strictly positive limiting curvature there gives strict radial convexity of the loss and a unique global minimizer; it satisfies the stated limit uniformly. No uniqueness in azimuth or full multi-direction second-derivative limit is claimed.

**Consequence for a prescribed minimum angular mismatch.** If directions are constrained by $\theta\ge a_0\lambda$, with fixed $a_0\ge0$, the optimal moment still has normalized loss tending to $\tfrac12\log(1+a_0^2/2)$. Indeed a boundary trial realizes this limit; all optimizers have bounded scaled coordinates by global compactness, and $\min_d g_a(d)$ is strictly increasing for $a>0$. Thus all optimizing sequences have $a\to a_0$ and $d\to-\tfrac12\log(1+a_0^2/2)$. This is a limiting statement, not exact finite-scale selection of the constrained boundary direction.

**An independent global exclusion using cap mass.** Here is a proof of global localization independent of the transverse Hessian argument. The normalized physical density is at most $C\lambda^{-4}$ relative to round probability: its maximum is bounded by the physical peak to power $p$ and a fixed fraction of that value occurs on core caps of total volume comparable to $\lambda^4$ (equivalently, use the explicit physical chart bounds of LIV). A round cap $1+n\cdot y<t$, $0<t<1$, has probability $3t^2/4-t^3/4$ on $S^4$. Hence for $x=n\cdot y$, $U=\log_+(\lambda^2/(1+x))$ has tail at most $C e^{-2v}$, uniformly in $n$. Two such cap bounds give $\Pr(1-x^2\ge c_0\lambda^2)\ge1/2$ for small fixed $c_0>0$. The boost multiplier $B=\cosh D+x\sinh D$ satisfies $B\ge\cosh(D)(1+x)/2$. Integrating the tail of $U$ thus bounds $F\le\exp[\epsilon(2L-D+C)]$, because $\mathbb E e^{\epsilon U}\le1+C\epsilon/(2-\epsilon)$. For $D\ge3L$ this excludes all fixed regret sublevels: LIV's axial gain is $\sim\epsilon^2D_*^2/2$.

On $0\le D\le3L$ put $Z=\log B$. Reflection gives $\mathbb E Z=\tfrac12\mathbb E\log(1+(1-x^2)\sinh^2D)\ge0$, and $|Z|\le D$. At the axial optimum LXI gives $\mathbb E Z=(1+o(1))\epsilon D_*/2$, $\mathbb E Z^2=D_*^2+o(D_*)$; the factor $1/2$ follows from $\mathbb E(1-T^2)\sim2\lambda^2$ and $\lambda^2e^{2D_*}\sim2\epsilon D_*$. The latter is the exact consequence of $\sinh(2s_c)=4\lambda^{-\alpha}s_c$, $D_*=s_c+o(1)$, and $\epsilon=4\lambda^{2-\alpha}$. Taylor's remainder divided by $\epsilon^2D_*$ is $O(\epsilon L^2)=o(1)$. Uniformly, therefore,
$$
 \frac{F_{\max}-F}{\epsilon^2D_*}\ge
 \frac{D_*^2-D^2}{2D_*}+\frac{\mathbb E Z}{\epsilon D_*}-\tfrac12+o(1).
$$
Below $D_*$ the first term grows at least as $(D_*-D)/2$. Above $D_*$, let $d=D-D_*$; the first term is no worse than $-C d$, while the positive cap event gives $\mathbb E Z\ge\tfrac14\log(1+c\epsilon D_* e^{2d})$. For $d\to\infty$ this term divided by $\epsilon D_*$ dominates $d$, by considering $\epsilon D_*e^{2d}\le1$ and its complement; on the latter $1/(\epsilon D_*)\gg L$. Thus $d$ is bounded. The core mass bound from LXI then excludes $\theta/\lambda\to\infty$. The converse uses LXI directly.

**All angular tolerances at a prescribed loss.** Identify the two pole charts by central symmetry and use $u$ for a tangent vector of magnitude $\theta/\lambda$ pointing along the transverse tilt (the origin represents zero tilt). For every fixed $K>0$, the full closed sets in $(d,u)$ of regret at most $K\epsilon^2 D_*$ converge in Hausdorff distance to
$$
 \left\{(d,u): e^{2d}(1/2+|u|^2/4)-1/2-d\le K\right\}.
$$
The localization just proved is uniform for each fixed $K$ by contradiction by sequences, and gives the outer inclusion with LXI's compact-window convergence. For the inner inclusion every boundary point is approximable by strictly interior points: the limiting smooth function has its sole stationary point at $(0,0)$ with value zero. Compactness yields uniform Hausdorff convergence rather than pointwise membership only. The two extremal allowed rapidity offsets tend to the roots of $(e^{2d}-1)/2-d=K$. The maximum allowable tilt is $\lambda\sqrt{2(e^{2K}-1)}+o(\lambda)$, attained asymptotically only at $d\to-K$, by minimizing in $d$ before solving for $|u|$. Neither statement determines a finite-scale equality case in azimuth.

Source: [Released finite-tilt moment and entropy companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.27). Verification checks the stated reductions and finite parameter examples; the limiting assertions use the analytic arguments.

## A Lambert rapidity gives every inverse-logarithmic retuning correction

06V-LXIII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

This is a successor to the global compactness and uniqueness in 06V-LXII in the same balanced equal-scale charge-two polynomial regime, $p=1-\lambda^{2-\alpha}$, $0<\alpha<2$ fixed. Write $s=D_*$ for the exact axial optimizer, $d=D-s$, $a=\theta/\lambda$, $A=1+a^2/2$, $h=-\tfrac12\log A$, $g_a(d)=(A e^{2d}-1)/2-d$. For bounded $a,d$ and arbitrary azimuth, the absolute moment regret divided by $\epsilon^2$ is
$$
 s g_a(d)-d^2/2 + o(s^{-N})
$$
for each fixed $N$, also with its first two radial derivatives. The constant may depend on the compact window, $\alpha$ and $N$. This refines a leading profile of size $s$, rather than an all-order estimate of the raw uncentered moment.

For the *globally optimal* rapidity at prescribed bounded core tilt, define
$$
 d_{\mathrm W}=-s-\tfrac12 W_{-1}(-2s A e^{-2s}).
$$
Then $D_{\rm opt}=s+d_{\mathrm W}+o(s^{-N})$ for every fixed $N$. The lower real Lambert branch gives the bounded solution, not the other branch at large negative offset. The minimized scaled loss is $s g_a(d_{\mathrm W})-d_{\mathrm W}^2/2+o(s^{-N})$. Its scaled radial curvature (in $\epsilon^2s$ units) is $2+(2d_{\mathrm W}-1)/s+o(s^{-N})$. The peak relative to the untilted best gauge is $e^{4d_{\mathrm W}}+o(s^{-N})$. In particular
$$
 d_{\mathrm W}=h+\frac{h}{2s}+\frac{h-h^2}{4s^2}+O(s^{-3}),\qquad
 \frac{F_{\max}-F_{\rm opt}}{\epsilon^2}
 =s\frac{\log A}{2}-\frac{h^2}{2}-\frac{h^2}{4s}+O(s^{-2}).
$$
No uniformity at the two excluded detuning endpoints, or claim about actual charge-two phases, is made.

**Quantitative physical control.** Set $L=\log(1/\lambda)$, $c=\lambda^{-\alpha}$, $\tau=\min(\alpha,2-\alpha)>0$, so $s\asymp_\alpha L$, $\epsilon=4\lambda^{2-\alpha}$, and $e^{2s}\asymp cL$. LIV's physical chart estimates for $r^2=1-T^2$ give $\mathbb E r^2=2\lambda^2+O(\lambda^4(1+L+c))$, $\mathbb E r^4=O(\lambda^4(1+L))$. For $x=n\cdot y$, $R=1-x^2$, LXI's reflection identity and $\sqrt R\le r+\sin\theta$ give uniformly
$$
 \mathbb E R=(2+a^2)\lambda^2+O(\lambda^4(1+L+c)),\qquad
 \mathbb E R^2=O(\lambda^4(1+L)).
$$
For $D=s+d$, $H=\sinh^2D$, $Z=\log(\cosh D+x\sinh D)$, expand the exact reflected mean $2\mathbb E Z=\mathbb E\log(1+HR)$. The difference from $H(2+a^2)\lambda^2$ has first two $D$ derivatives and value bounded by
$$
 C\big[e^{2s}\lambda^4(1+L+c)+e^{4s}\lambda^4(1+L)\big].
$$
Indeed $|\log(1+t)-t|\le t^2/2$; for derivatives use $|H'|+|H''|\le C H$ and $(HR)/(1+HR)\le HR$. For the second moment, $|Z-D\operatorname{sgn}x|$, $|Z_D-\operatorname{sgn}x|$, and $|Z_{DD}|$ have expectations $O(e^{2s}\mathbb E R)$ by the exact first derivatives in $x$ and $Z_{DD}=R/B^2$. Therefore $\|\mathbb E Z^2-D^2\|_{C^2_d}\le C(1+D)e^{2s}\mathbb E R$ by $|Z_D|\le1$ (use $|Z_D^2-1|\le2|Z_D-\operatorname{sgn}x|$). The exponential Taylor remainder through order two, also with two derivatives, costs $C\epsilon^3(1+D)^3$ since $|Z|\le D$ and $|Z_{DD}|\le1$.

It follows on every fixed window, where the term $1$ cancels in all regret differences, that
$$
 \frac{F(D,n)-1}{\epsilon^2}
 = \tfrac12D^2-\frac{\lambda^2(2+a^2)}{2\epsilon}\sinh^2D
   + O_{C^2_d}(\lambda^\tau(1+L)^4).
$$
For example, the second mean error after division by $\epsilon$ is $O(\epsilon L^3)$, and the first is $O(L\lambda^2(1+L+c))$. These are exponentially small in $L$ times a polynomial because $\alpha$ is fixed.

**Use the exact score before substituting any root.** At $a=d=0$ the exact axial derivative vanishes; thus $\lambda^2\sinh(2s)/\epsilon=s+O(\lambda^\tau(1+L)^4)$. Consequently $\lambda^2\sinh^2(s+d)/\epsilon=(s/2)e^{2d}+O_{C^2_d}(\lambda^\tau(1+L)^4)$; the constant $-\lambda^2/(2\epsilon)$ and the decaying exponential terms can be dropped at this accuracy because $\lambda^2/\epsilon=1/(4c)$. Subtract the value at $s$ along the axis to get the stated profile. This exact-score normalization is important at and beyond the first correction.

The reduced stationary equation is $A e^{2d}=1+d/s$. Its bounded root is unique for large $s$ by strict local slope and is expressed by $W_{-1}$. The expansion in powers of $1/s$ follows either by substitution at $d=h$ or by the analytic implicit function theorem there. By LXII every prescribed-tilt global maximum is in a common compact $d$ interval. There the analytic loss curvature is at least a positive constant times $s$ in the present units. Thus the superalgebraically small score error transfers to the root, optimized value and its curvature. At the reduced root the second derivative is exactly $2s+2d_{\mathrm W}-1$. Finally LXI's pole and global peak sandwich has multiplicative gap $1+O(a^2\lambda^2)$, which is smaller than any fixed inverse power of $s$. These are inverse-rapidity asymptotics of the physical solution; the Lambert formula is not an exact identity at nonzero $\lambda$.

Independent audit: writing the bounded score as $2(d-h)=\log(1+d/s)$ yields the two stated inverse-rapidity coefficients directly by Taylor expansion. The other Lambert branch instead gives $D$ tending to zero and lies outside the localized maximizing chart. The physical remainder is uniform only for each fixed interior exponent; the estimates need not survive taking either endpoint together with the scale limit.

Source: [Released finite-tilt moment and entropy companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.27). Verification checks the stated reductions and finite parameter examples; the limiting assertions use the analytic arguments.

## Exact azimuth ordering of charge-two conformal moments and peak

06V-LXIV. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

In the balanced equal-scale charge-two family fix a nonzero rapidity $D$ and a polar tilt $0<\theta\le\pi/2$. Write $n=\cos\theta P+\sin\theta v$, where $P$ is the pole axis, $v\in S^3$ is transverse, and let $e$ be the distinguished transverse coordinate in the physical density of the balanced chart. The only azimuth parameter is $\phi=\arccos|v\cdot e|\in[0,\pi/2]$. For every sufficiently small physical scale $\lambda>0$, the ordering in $\phi$ is exact, not an asymptotic tie breaker:

* For $0<p<1$ or $p>5/4$, the physical $p$-moment strictly decreases as $\phi$ increases. Alignment with $e$ maximizes the moment; every orthogonal azimuth minimizes it. This also holds for the compensated entropy at $p=0$, not for the raw zeroth moment.
* For $1<p<5/4$, the moment strictly increases: the preferred azimuth reverses. At $p=1$ and $p=5/4$ the moment is azimuth-independent. In fact the normalized moment at $5/4$ is exactly $\cosh D$, independent of the polar tilt as well.
* The transformed pointwise peak strictly decreases with $\phi$, regardless of $p$. Thus in the finite-tilt subcritical-power regime the moment-preferred azimuth also has the larger peak; between $1$ and $5/4$ the two azimuth preferences are opposite.

This gives exact angular ordering, even when its finite difference is far smaller than the leading LXI or LXIII radial profile. It does not give the size of that difference, a new unconstrained optimizer above power one, or a phase realization.

**Physical monotonicity in the distinguished squared coordinate.** At each physical latitude $T$ set $r^2=1-T^2$, write the transverse coordinate as $ru$ with $u$ round on $S^3$, put $X=T^2$, $Y=r^2(u\cdot e)^2$. For the balanced density $E$, the exact formula of the preceding curvature manuscripts gives, up to a positive scale constant,
$$
 E(T,u)=\frac{M_q(X,Y)}{[\lambda^2+r^2-(q-1)^2 Y/4]^4},\qquad q=2\sqrt{1+\lambda^2}-1>1 .
$$
The denominator is positive at small $\lambda$, nonincreasing in $Y$. The numerator is positive in this small-scale regime, and its derivative in $Y$ is
$$
 2(q-1)^2Y+(-2q^2+16q-22)X+10q^2-2 .
$$
Its affine part at $X=0$ and $1$ is respectively $10q^2-2>0$ and $8(q-1)(q+3)>0$. Therefore at every nonpole latitude $E(T,u)$ is a strictly increasing smooth function of $(u\cdot e)^2$. This is an exact property of this special family; an approximate isotropic two-core model alone would give no selection.

**Conditional angular convolution.** The transformed $p$-moment is proportional to $\int E(T,u)^p B^k d\nu$, $B=\cosh D+(T\cos\theta+r\sin\theta\,u\cdot v)\sinh D$, $k=4(p-1)$; the factor of proportionality is independent of azimuth. At fixed $T$ pair $u$ with $-u$. Set $b_0=\cosh D+T\cos\theta\sinh D$, $b_1=r\sin\theta\sinh D$. Then $b_0>b_1\ge0$ and the angular kernel is
$$
 G(z)=\tfrac12[(b_0+b_1z)^k+(b_0-b_1z)^k],\quad z=|u\cdot v|.
$$
It increases strictly on $0<z<1$ if $k<0$ or $k>1$, decreases strictly if $0<k<1$, and is constant if $k=0,1$ (here $r>0$). This is the sign of $k(k-1)$, by differencing the two first derivatives. At $p=5/4$ central symmetry of $E^p$ cancels the linear term in $B$, giving the exact normalized value. At $p=1$ the exponent is zero.

For clarity on why strict angular ordering follows, use an orthonormal basis of a two-plane containing $e,v$; in parallel cases use any plane containing $e$. For uniform $u\in S^3$, conditional on projected radius $t\in(0,1)$ the angle $s$ in this plane is uniform on the circle. Its contributions are $u\cdot e=t\cos s$ and $u\cdot v=t\cos(s-\phi)$. The two factors are even $\pi$-periodic functions $f(s)$ and $g(s-\phi)$, and $f$ strictly decreases on $(0,\pi/2)$. If $G$ increases, so does $g$ decrease on this interval. For their convolution $I(\phi)$, differentiation and pairing $s-\phi$ at $\pm t'$ give
$$
 I'(\phi)=-\int_0^{\pi/2} g'(t')\,[f(\phi+t')-f(\phi-t')]\,dt'
$$
up to a positive normalization. The square-cosine difference is $-\sin(2\phi)\sin(2t')<0$ in the interior, so the bracket is strictly negative there. This proves strict decrease for $0<\phi<\pi/2$; the sign reverses for a strictly decreasing $G$. Integration in $T$ and projected radius preserves strictness. The entropy derivative of the unnormalized power integral at $p=0$ is $\int B^{-4}(\log E+4\log B)d\nu$ (additive normalization constants do not affect the ordering). The second term is direction-independent under round volume. The first uses the same convolution with strictly increasing $\log E$ and $k=-4$, again giving strict decrease. Differentiation is legitimate at finite scale since the density is smooth and positive on the compact sphere.

**Peak ordering without moment limits.** The transformed peak equals $\max_y E(T,u) B^4$. For each nonpole latitude maximizing in the signs of the transverse coordinates lets one replace $u\cdot v$ by $|u\cdot v|$ since $E$ is even there. Both positive factors now strictly increase in the absolute projections on their respective axes. The angular maximum occurs in their plane: normalizing a nonzero projection onto the plane increases both absolute projections unless the radius was already one, with a strict increase when at least one is nonzero. A vanishing projection is not optimal. The resulting problem on the circle of length $\pi$ has a maximizer on the short arc joining the two axes. To see that it suffices to search that arc, let $s_1,s_2$ be the two circle distances of any point to the axes. Since $s_1+s_2\ge\phi$, some point of the short arc has distances $t_1\le s_1,t_2\le s_2$ with $t_1+t_2=\phi$. For $0\le\phi_1<\phi_2\le\pi/2$, start with a maximizing pair of distances for $\phi_2$ and shorten them to sum to $\phi_1$: at least one strictly decreases. The strictly decreasing positive angular factors then give a strictly larger peak at $\phi_1$ on that same latitude. The global maximizing latitude cannot be a pole: along the transverse tilt direction at either pole, $E$ changes by $O(r^2)$ whereas the positive boost multiplier increases linearly by $r\sin\theta\sinh D+O(r^2)$. Taking a maximizing latitude for $\phi_2$ therefore proves the global strict inequality. At $D=0$ or $\theta=0$ the azimuth is immaterial, as required.

Independent audit: the projected-radius conditional law may be computed either in a transverse two-plane or by conditioning first on a single semicircle-distributed coordinate and then on a uniform sphere coordinate in its orthogonal three-space. Both give the stated angular ordering. The peak comparison is strict because the maximizer cannot sit at either polar endpoint for positive tilt; no strict angular claim applies at zero tilt or zero rapidity.

Source: [Released finite-tilt moment and entropy companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.27). Verification checks the stated reductions and finite parameter examples; the limiting assertions use the analytic arguments.

## The first physical azimuth splitting comes from an intermediate annulus

06V-LXV. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

In the balanced polynomial regime of LXI–LXIV take fixed $0<\alpha<2$, $D=D_*+d$, $\theta=a\lambda$, bounded $a\ge0,d$, $\phi$ the angle of the prescribed transverse axis to its distinguished line. Let $F_\perp$ denote the orthogonal azimuth at the same $D,\theta$. Uniformly throughout that window,
$$
 F(D,\theta,\phi)-F_\perp(D,\theta)
 =\frac{\epsilon\lambda^4}{12}\sin^2\theta\,\sinh^2D\,\cos^2\phi\,[1+o(1)].
$$
Both sides vanish at zero tilt or orthogonal azimuth. Equivalently, the aligned-minus-orthogonal gap in units $\epsilon^2D_*$ is $a^2 e^{2d}\lambda^4[1+o(1)]/24$. Thus all inverse-rapidity retuning orders can miss a nonzero exact azimuth preference. After optimizing the rapidity **separately** at each prescribed azimuth, the same formula holds with $e^{2d}$ replaced by $e^{2h}$, $h=-\tfrac12\log(1+a^2/2)$ in these units, and with the $\cos^2\phi$ factor when compared to the optimal orthogonal value. This is a moment difference, not a peak difference or a phase construction.

**Relative angular reduction, not subtraction of large approximations.** Fix $T$, $r=\sqrt{1-T^2}$ and $b_0=\cosh D+T\cos\theta\sinh D$. The paired angular kernel divided by $b_0^{-\epsilon}$ is $G(z)=((1+\beta z)^{-\epsilon}+(1-\beta z)^{-\epsilon})/2$ with $\beta=r\sin\theta\sinh D/b_0$, $z=|u\cdot v|$. Uniformly in $T$, $\beta\le\sin\theta\sinh D=o(1)$: maximize $\sqrt{1-T^2}/(\cosh D+T\cos\theta\sinh D)$, obtaining $1/\sqrt{1+\sinh^2D\sin^2\theta}$. The elementary even binomial series or mean-value theorem gives $G'(z)=\epsilon(1+\epsilon)\beta^2 z[1+O(\beta^2)]$ uniformly, including the vanishing limits. In LXIV's conditional circle derivative the other factor has a single sign throughout the integral. Consequently the derivative of the *azimuth comparison* may be replaced by that of the quadratic kernel $1+\epsilon(1+\epsilon)\beta^2 z^2/2$ with relative error $O(\sup\beta^2)$, not an absolute error magnified by the small anisotropy. Integrate in $\phi$ from the perpendicular case, and then in latitude. Reflection kills the quadratic cross term, giving a factor $\cos^2\phi$. It remains to evaluate the positive weighted contrast
$$
 H=\mathbb E_{\mu_p}\big[b_0^{-2-\epsilon} r^2(u_1^2-u_2^2)\big],
$$
where $u_1=u\cdot e$ and $u_2$ is any perpendicular transverse coordinate. Specifically the desired difference is $(1+o(1))\epsilon(1+\epsilon)\sin^2\theta\sinh^2D\cos^2\phi\, H/2$. In $H$ positivity is after angular integration, not pointwise.

**The intermediate physical scale.** Write $E_0(r)=E(T,u)|_{u_1=0}$, $\Phi(r,u)=E(T,u)/E_0(r)$. The exact density in LXIV gives
$$
 \Phi=(1+A_r u_1^2+B_r u_1^4)(1-C_r u_1^2)^{-4},\quad
 A_r=\frac{r^2[8(q-1)(q+3)+(2q^2-16q+22)r^2]}{M_q(1-r^2,0)},
$$
with $B_r=(q-1)^2r^4/M_q(1-r^2,0)$ and $C_r=(q-1)^2r^2/[4(\lambda^2+r^2)]$. For small $\lambda$, $M_q(1-r^2,0)$ stays between two positive constants on $0\le r\le1$. If $r\to0$, $\lambda/r\to0$, then $A_r/r^4\to1/6$, $B_r/r^4,C_r/r^4\to0$, because $q-1=O(\lambda^2)$ and $M_q(1,0)\to48$. Thus the angular contrast
$$
 k(r)=\mathbb E_{S^3}[(u_1^2-u_2^2)(\Phi^p-1)]
$$
satisfies $k(r)/r^4\to1/72$ in this intermediate regime: $p\to1$ and $\mathbb E[(u_1^2-u_2^2)u_1^2]=1/12$. Globally $0\le k(r)\le C(r^4+\lambda^2r^2)$ by the coefficient bounds and angular monotonicity.

On either hemisphere, normalized mass excluding $\Phi^p$ has radial density
$$
 (6+o(1))\lambda^{-4}\left[\frac{M_q(1-r^2,0)}{M_q(1,0)}\right]^p
 (1+r^2/\lambda^2)^{-4p}\frac{r^3\,dr}{\sqrt{1-r^2}} .
$$
The prefactor follows by core scaling: each hemisphere carries half the total, the rescaled radial integral is $\int_0^\infty s^3/(1+s^2)^4 ds=1/12$, and $\Phi$ and the base numerator ratio tend to one in the core. The integrable tail is the same as in LIX; equivalently, on the full range $(1+r^2/\lambda^2)^{4(1-p)}=1+o(1)$ uniformly since $\epsilon\log(1/\lambda)\to0$. Also $b_0^{-\epsilon}=1+o(1)$ since $|\log b_0|\le D$. The positive hemisphere, and $r$ bounded away from zero on the negative one, contribute $o(\lambda^4)$ to $H$: $b_0^{-2}=O(e^{-2D})$ there and the remaining weighted integral is $O(\lambda^4)$ (the $\lambda^2r^2$ term after angular reduction costs at most $O(\lambda^6(1+\log(1/\lambda)))$).

At the negative pole $b_0=e^{-D}+\sinh D(1-\sqrt{1-r^2}\cos\theta)$. For small $r$ it is bounded below by a constant times $e^{-D}(1+e^{2D}r^2)$. Substitute $r=2e^{-D}v$; for each fixed $v>0$, $r\to0$, $\lambda/r\to0$, and $e^D b_0\to1+v^2$ since $e^{2D}\theta^2=o(1)$. The $\lambda^2r^2$ part of the upper bound for $k$ has integrated weight $O(\lambda^6e^{2D}(1+\log(1/\lambda)))=o(\lambda^4)$. The $r^4$ part is dominated after scaling by $C\lambda^4 v/(1+v^2)^2\,dv$. Truncate first to compact $v$ windows and then send the endpoints to $0,\infty$; this avoids requiring a pointwise integrable majorant for the discarded $o(\lambda^4)$ part. The angular coefficient, physical radial normalization and dilation give
$$
 H/\lambda^4\longrightarrow
 \frac{6\cdot4}{72}\int_0^\infty\frac{v\,dv}{(1+v^2)^2}=\frac16.
$$
All limits apply along arbitrary parameter sequences in the stated compact windows. Thus the coefficient is produced by $r\asymp e^{-D}$ between the core and macroscopic scales, not by the leading isotropic core.

Finally let $D_1,D_2$ maximize respectively the tilted azimuth and the perpendicular azimuth at the same $a$. The difference of their optimal values lies between the two same-rapidity differences evaluated at $D_2$ and $D_1$. Both rapidities have $D_i-D_*=h+o(1)$ by LXII; the uniform formula therefore traps their gap at the same coefficient, without subtracting the much larger individual errors of a radial approximation.

Independent audit: the angular coefficient uses $\mathbb E u_1^4=1/8$ and $\mathbb E u_1^2u_2^2=1/24$ for round $S^3$. On a fixed annular rescaled interval $a<v<b$ at the negative pole the limiting contribution to $H/\lambda^4$ is $[1/(1+a^2)-1/(1+b^2)]/6$. This directly verifies the factors of two from the hemisphere probability and the dilation and identifies a positive contribution before taking the full annulus. Physical price diagnostics using the approximate axial model root test the asymptotic coefficient, not an exact finite-scale optimizing rapidity.

Source: [Released finite-tilt moment and entropy companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.27). Verification checks the stated reductions and finite parameter examples; the limiting assertions use the analytic arguments.
