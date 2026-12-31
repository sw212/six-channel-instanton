# Charge-two conformal geometry: peak budgets and the two displaced curvature maxima

## The direct azimuth peak gap and its amplification by moment retuning

06V-LXVI. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Use the notation and balanced, polynomial small-core regime of LXII–LXV. Let $P(D,\theta,\phi)$ denote the absolute pointwise curvature peak in the boosted gauge (not the moment $F$). Write $s=D_*$, $d=D-s$, $a=\theta/\lambda$, $h=-\tfrac12\log(1+a^2/2)$ and compare an azimuth $\phi$ against $\perp$ (the orthogonal case). Uniformly for bounded $a,d$ and all azimuths,
$$
 \log\!\frac{P(D,\theta,\phi)}{P(D,\theta,\perp)}
 =\frac5{48}\lambda^8 a^2\cos^2\phi\,[1+o(1)] .
$$
After choosing $D_\phi,D_\perp$ to maximize the **moment** separately at those same two prescribed directions, the shift and peak price are instead
$$
 D_\phi-D_\perp=\frac{\lambda^4a^2 e^{2h}\cos^2\phi}{24}[1+o(1)],\qquad
 \log\!\frac{P(D_\phi,\theta,\phi)}{P(D_\perp,\theta,\perp)}
 =\frac{\lambda^4 a^2 e^{2h}\cos^2\phi}{6}[1+o(1)] .
$$
Quantifiers include sequences of vanishing angular factors, with exact zeros when either factor vanishes. Neither peak difference is the leading moment difference. At fixed rapidity the cost comes from a small displacement of the positive-pole peak, not from the negative-pole intermediate annulus governing the moment in LXV. When rapidity itself reoptimizes, its displacement dominates this smaller direct effect. This concerns only the specified two-core family.

**Global peak localization and the envelope derivative.** Write the round-sphere point near the positive pole as $(t,y)$, $t=(1-I)^{1/2}$, $I=|y|^2$, $J=y_1^2$, where the first coordinate is on the distinguished line. Let $f(I,J)=\log E(t,y)$; the balanced unboosted peak $E_*$ occurs at the poles. In the exact expression of LXIV, the numerator ratio to its pole value is at most $1+CI$ by smoothness, positivity and uniform derivative bounds on the compact physical range as $\lambda\to0$. The normalized denominator is at least $(1+I/(2\lambda^2))^4$. For a polar trial the boost factor divided by $e^D$ is $1-(1-e^{-2D})(1-\cos\theta)/2$. Thus every maximizer satisfies $E/E_*\ge1-C\theta^2$. Comparing the two bounds using $(1+z)^4\ge1+4z$ gives $I\le C\lambda^2\theta^2$. A point in the negative hemisphere with such $I$ has boost factor divided by $e^D$ tending to zero uniformly, hence cannot maximize. Work in the positive chart; the case $\theta=0$ has $y=0$ directly.

The log-peak objective is $f(I,J)+4\log B$ with $B=\cosh D+(t\cos\theta+\sin\theta\,v\cdot y)\sinh D$, $v=(\cos\phi,\sin\phi,0,0)$. Throughout the enclosing ball the Hessian in $y$ equals $(-8/\lambda^2)I_4+o(\lambda^{-2})$ in operator norm: the logarithm of the explicit density denominator supplies this leading term, its rank-one correction costs $O(|y|^2/\lambda^4)$, the remaining numerator and boost Hessians are bounded, and the denominator's distinguished quadratic coefficient differs by $O(\lambda^4)$. This proves uniqueness in the positive chart and smooth local dependence by invertibility. Define $U=4\sinh D/B$, $H_0=U\cos\theta/t-2 f_I$, $H_1=H_0-2 f_J$. The exact stationarity equations are
$$
 H_1 y_1=U\sin\theta\cos\phi,\qquad
 H_0 y_2=U\sin\theta\sin\phi,\qquad y_3=y_4=0.
$$
Uniformly $U\to2$, $\lambda^2H_i\to8$. In particular the optimizer is even closer to the pole: $|y|=O(\lambda^2\theta)$. The anisotropic log derivative is
$$
 f_J=\frac{8(q-1)(q+3)+(2q^2-16q+22)I+2(q-1)^2J}
 {M_q(1-I,J)}
 +\frac{(q-1)^2}{\lambda^2+I-(q-1)^2J/4}
 = (5/3+o(1))\lambda^2 .
$$
Here $q-1\sim\lambda^2$ and $M_q(1,0)\to48$; the two respective coefficients are $2/3$ and $1$. The envelope derivative in the open azimuthal interval, divided by $d(\cos^2\phi)/d\phi$, is exactly
$$
 \partial_{\cos^2\phi}\log P
 =\frac{f_J U^2\sin^2\theta}{H_0H_1}.
$$
The expression stays continuous at the endpoint orientations. It proves the first formula, including relative error for arbitrarily small nonzero azimuthal or tilt contrast, by integration. A subtraction of the individual peak asymptotics would not deliver this estimate.

**Transfer from angular moment splitting to the radial score.** Let $G(d)=F(s+d,\theta,\phi)-F(s+d,\theta,\perp)$ and $w=\lambda^4 a^2\cos^2\phi$. At $w>0$, LXV gives uniform convergence $G/(\epsilon^2 s w)\to e^{2d}/24$ on compact windows. The convergence holds in one radial derivative. To prove this, retain LXIV's conditional circle derivative representation integrated from $\phi$ to $\pi/2$: the density difference bracket and the geometric factors have one sign and do not depend on $D$. For the paired kernel on a latitude, its derivative in $z=|u\cdot v|$ is $b_0^{-\epsilon}\epsilon(1+\epsilon)\beta^2 z$ times a positive analytic function of $(\beta z)^2$ whose first two derivatives there are uniformly bounded when $\sup\beta<1/2$. Since $|b_0'/b_0|\le1$, $b_0''=b_0$, and $|(\partial_D^j\beta)/\beta|\le C$ for $j=1,2$ on the window, each radial derivative through order two of the full kernel $z$-derivative is bounded by a constant times its positive undifferentiated value. The two sign-definite integrations give $|G''|\le CG$. Apply centered first differences to $G/(\epsilon^2 s w)$ on a slightly larger compact interval, first taking the scale limit, then the mesh to zero. This gives uniform convergence of the first derivative even as $w$ varies towards zero.

At both $D_\phi,D_\perp$ one has $D-s=h+o(1)$ by LXII. There the second derivative of minus the perpendicular moment divided by $\epsilon^2 s$ is $2+o(1)$, uniformly also in the interval between the two optima. Subtract their two stationary equations and use the mean value theorem on the perpendicular score: $D_\phi-D_\perp=G'(D_\phi-s)/[(2+o(1))\epsilon^2s]$, proving the stated retune difference including its positive sign. The radial log-peak derivative is $4(\sinh D+x\cosh D)/B=4+o(1)$ at the localized positive-pole optimizer, by the same envelope theorem. Integrate it over the retune interval and add the direct $O(\lambda^8 a^2\cos^2\phi)$ peak cost. This proves the second peak formula. No all-boost Pareto optimum or phase realization follows.

Independent audit: At an interior azimuth differentiate only the explicit tilt term: substituting the two stationary coordinates into $U\sin\theta(-\sin\phi\,y_1+\cos\phi\,y_2)$ cancels $-2\sin\phi\cos\phi$ exactly. This gives the continuous endpoint extension of the stated derivative. For tiny tilt the relative leading factor follows by integrating this positive derivative, not by subtracting two comparable heights.

Source: [Released global tilt and azimuth companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.28). Numerical checks are diagnostics; the stated asymptotics use the proofs.

## At fixed peak, alignment dominates; at equal optimal orthogonal moment it lowers the peak at order two

06V-LXVII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

In the balanced polynomial regime let $s=D_*$, fix a bounded nonzero core tilt $a=\theta/\lambda$, and allow both its transverse azimuth and the rapidity to vary. Write $t=\cos^2\phi$, $h=-\tfrac12\log(1+a^2/2)$, $P$ for the absolute curvature peak and $F$ for the normalized moment. Among gauges with bounded scaled regret there is no peak-versus-moment tradeoff in the choice of azimuth when rapidity can also change: **at the same exact physical peak, alignment strictly increases the moment** for every nonaligned direction, at every sufficiently small scale (uniformly in a fixed compact radial window). The aligned competing rapidity is microscopically smaller. Specifically for $d=D-s$ bounded and $0\le t_1<t_2\le1$, let $\widetilde D$ realize the same peak at $t_2$ as $D$ at $t_1$, in its optimizing neighborhood. Uniformly there,
$$
 \widetilde D-D=-\frac5{192}\lambda^8 a^2(t_2-t_1)[1+o(1)],\qquad
 \frac{F(\widetilde D,t_2)-F(D,t_1)}{\epsilon^2s}
 =\frac{e^{2d}}{24}\lambda^4 a^2(t_2-t_1)[1+o(1)] .
$$
The direction $a=0$ has no azimuthal distinction and is not included in the strict inequality.

Here is a sharp way to see the size of the advantage. Let $D_\perp$ be the *actual* optimum rapidity for the orthogonal azimuth at this exact tilt and core scale, with attained moment $F_{\perp,*}$ and peak $P_{\perp,*}$. At exactly its attained moment or better, an aligned gauge achieves a strictly **smaller** peak. The minimum over all rapidities and azimuths is
$$
 \log(P_{\min}/P_{\perp,*})=
 -\frac4{\sqrt{24}}\,e^h\,a\lambda^2[1+o(1)] .
$$
The minimizing rapidity is $D_\perp-e^h a\lambda^2/\sqrt{24}\,[1+o(1)]$. This is a negative order-$\lambda^2$ change at equal attained moment, whereas LXVI's positive order-$\lambda^4$ change instead compared two gauges each independently maximizing its own moment. Neither comparison follows by taking just the leading finite-offset asymptotics of the uncentered individual moments.

**Exact fixed-peak monotonicity.** The sign-definite circular derivative argument in LXV permits retaining the azimuthal derivative instead of integrating it from the perpendicular case. At each interior $\phi$ its kernel $z$-derivative differs from the quadratic one's by a relative $O(\sup\beta^2)$, uniformly; the companion physical density bracket has one sign at each angular integration point. The quadratic kernel has exactly affine dependence on $t$ after angular integration, and its slope is the $H$ of LXV times $\epsilon(1+\epsilon)\sin^2\theta\sinh^2D/2$. Consequently
$$
 F_t/(\epsilon^2s)=\lambda^4a^2e^{2d}[1+o(1)]/24 ,
 \quad (\log P)_t=(5/48)\lambda^8a^2[1+o(1)] .
$$
The second identity, uniform up to both endpoint orientations, is the exact-envelope derivative in LXVI. The radial derivative $(\log P)_D=4+o(1)$ is strictly positive on a larger compact window. The implicit function theorem therefore continues a unique constant-peak rapidity over the entire interval of $t$ (its total radial displacement is $O(\lambda^8a^2)$). Its score along that curve is $F_t-F_D(\log P)_t/(\log P)_D$. By LXII, $F_D/(\epsilon^2s)=O(1)$ there; the correction is two powers of $\lambda^2$ smaller than the leading azimuthal term. Integration gives the displayed uniform estimates and strict dominance, even for very small nonzero $t_2-t_1$.

**Full transition about the true perpendicular optimum.** More generally fix $a>0$ and prescribe
$$
 F\ge F_{\perp,*}+\kappa\epsilon^2s\lambda^4a^2,
 \qquad c=e^{2h}/24.
$$
For $\kappa<c$ fixed, feasible scaled parameters $\rho=(D-D_\perp)/(\lambda^2a)$ and $t\in[0,1]$ converge as compact sets to $\rho^2\le ct-\kappa$. The smallest achievable log-peak relative to $P_{\perp,*}$ is $-4\lambda^2 a\sqrt{c-\kappa}+o(\lambda^2a)$, and its exact optimizing azimuth is aligned. For $\kappa>c$ fixed no gauge at that prescribed tilt meets the moment target for small $\lambda$. This leading-order argument alone makes no finite-scale feasibility claim at the tangent budget $\kappa=c$; LXVIII determines it.

Indeed, every feasible gauge has bounded scaled regret by the target and hence bounded $D-s$ by LXII. On this chart the gain from changing azimuth is at most $C\epsilon^2s\lambda^4 a^2$, whereas by integrating the strictly positive curvature of the perpendicular regret, departing $D_\perp$ costs at least $c_1\epsilon^2s(D-D_\perp)^2$ with $c_1>0$. Thus $\rho$ is bounded without a compactness assumption at the finer scale. Using the exact stationary perpendicular score and curvature $2+o(1)$, Taylor in $D$ on bounded $\rho$ and add LXV's uniform same-rapidity contrast. One obtains
$$
 [F(D,t)-F_{\perp,*}]/(\epsilon^2s\lambda^4a^2)=ct-\rho^2+o(1)
$$
uniformly on compact $(\rho,t)$; $D_\perp-s=h+o(1)$. For $\kappa<c$, every point on the limiting boundary (including at $t=0,1$) is a limit of points of strict feasibility within $[0,1]$; the global chart bound and uniform convergence give Hausdorff convergence. Maximizing the peak decrease means minimizing $\rho$ in this limit because $(\log P)_D=4+o(1)$ and the fixed-rapidity azimuth cost is $O(\lambda^8a^2)$. This gives $\rho=-\sqrt{c-\kappa}$ uniquely at $t=1$. In fact every finite-scale minimizer is exactly aligned: if $t<1$, fixed-peak continuation to $t=1$ strictly increases the moment, then a further tiny decrease in rapidity preserves the moment inequality but strictly lowers peak. Existence follows by localization and closure. On the aligned lower side the threshold solution is unique for small $\lambda$ since the moment is strictly radially concave on the compact chart and has interior values strictly above the threshold. At $\kappa=0$ the boundary optimum attains equality in the moment, giving the stated equal-moment result. These are constrained conformal optima at specified polar tilt, not a comparison with rescaling the physical core family or a construction of charge-two phases.

Independent audit: On the constrained peak curve $D_t=-(\log P)_t/(\log P)_D$ has size $O(\lambda^8a^2)$ uniformly. Thus the radial contamination in the moment derivative has this same order in scaled units, versus the positive $\lambda^4a^2$ leading term. At the exact optimized orthogonal moment the large *negative* peak shift is a lower-root effect, not the positive price at two stationary rapidities. The independent physical check solves for the two peak coordinates and the equalizing rapidity simultaneously.

Source: [Released global tilt and azimuth companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.28). Numerical checks are diagnostics; the stated asymptotics use the proofs.

## The tangent peak budget is infeasible, and the boundary layer has an inverse-rapidity price

06V-LXVIII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Fix the nonzero core tilt $a$ and polynomial exponent of LXVII. Put $s=D_*$, $h=-\tfrac12\log(1+a^2/2)<0$, $c=e^{2h}/24$ and $d_W$ the bounded Lambert score root of LXIII. Relative to the exact optimized perpendicular moment, the largest attainable angular improvement, divided by $\epsilon^2 s\lambda^4 a^2$, is
$$
 K_{\rm top}=\frac{e^{2d_W}}{24}+o(s^{-N})
 =c(1+d_W/s)+o(s^{-N})\qquad\text{for each fixed }N.
$$
This is an all-inverse-rapidity approximation, not an exact finite-scale equality. In particular LXVII's previously undecided tangent budget $\kappa=c$ is **infeasible** for all sufficiently small $\lambda$: the true top lies below it by $c|h|/s+O(s^{-2})$. Even the threshold $\kappa=c(1+h/s)$ is eventually infeasible, by a further deficit $c|h|/(2s^2)+O(s^{-3})$. This uses the fixed nonzero tilt; at zero tilt there is no angular gap to normalize.

**The missing quantitative annulus estimate.** We detail why the relative moment comparison in LXV is accurate to $o(s^{-N})$ before retuning. All constants herein may depend on fixed $0<\alpha<2$ and compact radial/tilt bounds. Put $L=\log(1/\lambda)$ and take $0<\gamma<\min(\alpha,2-\alpha)/20$. On bounded windows $D=s+d$, $e^{-D}\asymp\lambda^{\alpha/2}/\sqrt L$ and $\lambda e^D\asymp\lambda^{1-\alpha/2}\sqrt L$. In the intermediate radial coordinate $v=r e^D/2$, restrict first to $\lambda^\gamma\le v\le\lambda^{-\gamma}$, so both $r^2$ and $(\lambda/r)^2$ are $O(\lambda^{2\gamma})$ there for small scales. LXV's explicit $A_r,B_r,C_r$ and smooth positive numerator give
$$
 k(r)/r^4=1/72+O(r^2+(\lambda/r)^2+(\lambda/r)^4+|1-p|).
$$
Indeed the coefficient $A_r/r^4$ differs from $1/6$ by $O(r^2+\lambda^2/r^2)$, $B_r/r^4=O(\lambda^4)$, $C_r/r^4=O((\lambda/r)^4)$, and the Taylor remainder in $\Phi^p$ is quadratic in these unscaled coefficients. Here $k$ is the signed angular contrast *after* integrating on $S^3$.

The common mass-normalization constant $6+o(1)$ in LXV is $6+O(\lambda^\gamma)$: on a core hemisphere with $r=\lambda y$, $y\le\lambda^{-\gamma}$, the smooth numerator ratio, angular factor and Jacobian equal $1+O(\lambda^\gamma)$; the change in the stretched denominator power is $1+O(\epsilon L)$ uniformly throughout the sphere. For $\lambda^{-\gamma}<y$ and $r\le1/2$ the remaining integrated tail is bounded by $C\int_{\lambda^{-\gamma}}^\infty y^{-5}dy$; the region $r\ge1/2$, including the integrable equatorial Jacobian, costs $O(\lambda^4)$. On the intermediate $v$ window the exact negative-pole base satisfies $e^D b_0=(1+v^2)[1+O(\lambda^\gamma)]$, by expanding $1-\sqrt{1-r^2}\cos\theta$, with the angle error bounded by $O(e^{2D}\theta^2)$. Also $b_0^{-\epsilon}=1+O(\epsilon L)$. Thus the main rescaled density there differs from $(1/3)v/(1+v^2)^2$ by a uniform relative $O(\lambda^\gamma)$, in units of $H/\lambda^4$.

Outside that $v$ window with $r\le1/2$ the $r^4$ component of the upper bound for $k$ costs at most $C\int_{v<\lambda^\gamma\ \mathrm{or}\ v>\lambda^{-\gamma}}v(1+v^2)^{-2}dv=O(\lambda^{2\gamma})$. The other, $\lambda^2r^2$, component costs $O(\lambda^2 e^{2D}(1+L))$ globally. On the positive hemisphere and the rest of the negative hemisphere the normalized price is $O(e^{-2D})$. All these errors are $O(\lambda^\gamma)$. Hence $H/\lambda^4=1/6+O(\lambda^\gamma)$. The relative angular kernel error $O(\sup\beta^2)$ in LXV and the exact score substitution $\lambda^2e^{2s}/\epsilon=2s+O(\lambda^{\min(\alpha,2-\alpha)}(1+L)^4)$ of LXIII are at least as accurate after slightly decreasing $\gamma$ if necessary. In full, uniformly in bounded $d$,
$$
 \frac{F(s+d,t)-F(s+d,0)}{\epsilon^2s\lambda^4a^2}
 =\frac{t e^{2d}}{24}[1+O(\lambda^\gamma)],\qquad t=\cos^2\phi.
$$
The coefficient $1/3$ in the intermediate density integrates to $1/6$; no full-hemisphere factor is missing.

By LXIV the best azimuth at any fixed $D$ is aligned. Sandwich its optimized improvement over perpendicular by the two same-rapidity angular differences at their respective actual optima. Both radial offsets differ from $d_W$ by $o(s^{-N})$ for each $N$, independently of azimuth by LXIII. This proves the top-budget formula; its second equality is exactly the reduced Lambert score equation. The expansion $d_W=h+h/(2s)+O(s^{-2})$ and $h<0$ give both strict infeasibility statements.

**Resolved first layer.** For a raised target $\kappa=c(1+u/s)$ with $u<h$ fixed, every feasible gauge satisfies $1-t=O(1/s)$ and $D-D_\perp=O(\lambda^2a/\sqrt{s})$. In coordinates $v=s(1-t)\ge0$ and $\xi=\sqrt s(D-D_\perp)/(\lambda^2 a)$ the feasible compact sets converge to
$$
 \xi^2+c v\le c(h-u).
$$
Thus the minimum log peak relative to the perpendicular optimum is $-4\lambda^2a\sqrt{c(h-u)/s}+o(\lambda^2a/\sqrt s)$; exact alignment again minimizes. For $u>h$ no gauge is feasible, nor at $u=h$ as shown above. To justify the finer localization, LXVII first bounds $\rho=(D-D_\perp)/(\lambda^2a)$. Uniformly there, the angular score formula just obtained has $e^{2d}/24=c(1+h/s)+O(s^{-2})$, since $D_\perp-s=d_W+o(s^{-N})$ and any bounded $\rho$ correction is sub-polynomial in $1/s$. The perpendicular second derivative has normalized loss bounded below by a positive constant, so feasibility forces $\rho^2+1-t=O(1/s)$. On this smaller window its normalized curvature is $2+o(1)$, yielding the displayed limiting inequality by Taylor expansion at the true perpendicular stationary point. Strict feasible points approximate the entire boundary for $u<h$; compactness and LXVII's fixed-peak angular dominance give the stated minimum. This does not decide realizability at a budget tuned to the entire Lambert approximation beyond all inverse powers, nor construct charge-two phases.

Independent audit: The discarded tails of the limiting intermediate density outside $[\delta,1/\delta]$ integrate to $\delta^2/[3(1+\delta^2)]$ exactly. For fixed interior $\alpha$, choosing the indicated $\gamma$ keeps both endpoint tail bounds and the Taylor errors polynomially small; this uniform power control, not just pointwise convergence, permits all fixed inverse-rapidity orders. Writing the exact reduced score as $2(d-h)=\log(1+d/s)$ gives $d=h+h/(2s)+O(s^{-2})$, so both asserted infeasibilities have the negative sign. No bound here resolves a target matched to the entire Lambert expansion.

Source: [Released global tilt and azimuth companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.28). Numerical checks are diagnostics; the stated asymptotics use the proofs.

## Two curvature peaks and their unequal conformal displacements

06V-LXIX. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

In the balanced charge-two family of LXIV let $0<\alpha<2$ be fixed, $p=1-\lambda^{2-\alpha}$, $D=D_*+O(1)$, $0\le\theta\le C\lambda$. Orient the favored pole as positive. In round coordinates $y=(T,z)$ let $T=\pm\sqrt{1-|z|^2}$ and $n=(\cos\theta,\sin\theta\,u)$ with $u$ unit. Write $B(y)=\cosh D+(n\cdot y)\sinh D$, $J$ for the common unboosted pole density, and $\beta=\lambda^2 e^{2D}\to0$; also $D\to\infty$. On the conformal **image of each original balanced hemisphere** the observed density has a unique interior maximum. In the original balanced coordinates the two maximizers have
$$
 z_+=\frac{\lambda^2\theta}{4}(u+o(1)),\qquad
 z_-=\frac{\beta\theta}{4}(u+o(1)).
$$
The maxima coincide with the poles at zero tilt. Relative to the untilted peak heights their sizes satisfy
$$
 \frac{P_+}{J e^{4D}}=1-\theta^2+o(\theta^2),\qquad
 \frac{P_-}{J e^{-4D}}=1+e^{2D}\theta^2+o(e^{2D}\theta^2).
$$
In particular the weak/strong ratio is $e^{-8D}(1+o(1))$. This does not count nonglobal stationary points inside a hemisphere.

**Localization.** In the chart $z=\lambda v$, LXIV gives $E/J=m_q(z)[1+(|z|^2-(q-1)^2 z_1^2/4)/\lambda^2]^{-4}$, where $m_q=M_q(T^2,z_1^2)/M_q(1,0)$, $q=2\sqrt{1+\lambda^2}-1$, $m_q(0)=1$. Its smooth numerator is uniformly bounded and even. Thus on fixed $v$ balls $E/J\to(1+|v|^2)^{-4}$ in two derivatives. In balanced coordinates the physical density is $E B^4$. The strong boost divided by $e^D$ is at most one. On the weak hemisphere,
$$
 B/e^{-D}\le1+C e^{2D}(|z|^2+\theta^2)
$$
from $1-\sqrt{1-|z|^2}\le|z|^2$ and $\theta|z|\le(\theta^2+|z|^2)/2$. Consequently its normalized density is bounded by $C[(1+C\beta(1+|v|^2))/(1+c|v|^2)]^4$ throughout the hemisphere. Taking the scale limit then sending the ball radius to infinity excludes escaping maxima in both hemispheres. On each compact $v$ ball the normalized boosts converge to one in two derivatives, with deviations $O(\lambda^2)$ on the strong side and $O(\beta)$ on the weak. Both maximizers tend to $v=0$, where the limiting log Hessian is $-8I$. A fixed neighborhood is strictly log-concave at all sufficiently small scales; this proves the uniqueness assertions.

**Recentering and height.** At each exact pole $p_\pm$ let $B_\pm=\cosh D\pm\cos\theta\sinh D$. The gradient in $v$ is $g_\pm=4\lambda\sinh D\sin\theta\,u/B_\pm$. Integrating the Hessian between the pole and the maximum gives $v_\pm=(I+o(1))g_\pm/8$. Taylor expansion about that *exact pole* gives the further observable
$$
 \log\frac{P_\pm}{J B_\pm^4}=\frac{|g_\pm|^2}{16}[1+o(1)].
$$
Thus these positive log-height gains are $\lambda^2\theta^2/4$ and $\lambda^2e^{4D}\theta^2/4$ to relative precision for nonzero tilt, and exactly zero when untilted. The uniform relative error follows from the Hessian estimate, not division by a subtractively estimated peak difference. They are respectively $o(\theta^2)$ and $o(e^{2D}\theta^2)$. Taking fourth powers of $B_+/e^D=1-(1-e^{-2D})(1-\cos\theta)/2$ and $B_-/e^{-D}=1+(e^{2D}-1)(1-\cos\theta)/2$ completes the peak expansions.

**Which distance is observed?** In the convention $\rho(\psi(y))=E(y)B(y)^4$, the map from balanced to observed points is
$$
 \psi(y)=\frac{y+[(\cosh D-1)n\cdot y+\sinh D]n}{B(y)}.
$$
Indeed the Lorentz boost acts on the null vector $(1,y)$ as $B(y)(1,\psi(y))$. Preservation of its bilinear form gives
$$
 |\psi(y)-\psi(p)|^2=\frac{|y-p|^2}{B(y) B(p)}.
$$
This verifies the sign and conformal scale $1/B$, and the inverse-fourth-power density transformation used above. At either maximizer $B(y)/B(p)\to1$. The observed chord distances to the corresponding **transformed original poles** are therefore $e^{-D}\lambda^2\theta/4$ and $e^{D}\beta\theta/4$ to relative precision. Geodesic distances agree to this order because each tends to zero: the weak displacement is $O(\beta^{3/2})$. For nonzero tilt the observed weak-to-strong displacement ratio is $e^{4D}(1+o(1))$, versus $e^{2D}(1+o(1))$ in balanced coordinates. No phase-row realization or new charge-one theorem follows.

Independent audit: The Lorentz chord factors were checked by independently transforming both sphere points in a mixed transverse azimuth before subtracting them. The proof controls maxima in the images of the original hemispheres; it neither assumes that they are geodesic hemispheres after boosting nor classifies saddles.

Source: [Released global tilt and azimuth companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.28). Numerical checks are diagnostics; the stated asymptotics use the proofs.
