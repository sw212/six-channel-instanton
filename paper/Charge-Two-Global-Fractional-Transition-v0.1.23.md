# Charge-two curvature: optimized moment crossover, global squared-core symmetry breaking, and finite threshold detuning

Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research companion; not human peer reviewed.

The balanced charge-two instanton has a uniform half-power moment expansion. In a different regime near power one, the locally observed symmetry transition governs the global maximizing frame, and the finite-scale switch has an explicit logarithmic and constant correction. These results do not construct a charge-two phase matrix or revise the charge-one theorem.

## A single optimized law through the critical half power

06V-XLIX. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Use the normalization of 06V-XLVI–XLVII for the balanced charge-two curvature. Put $k=\lambda/2$, $d=4p-2$, $L=\log(1/k)$ and define
$$
 C(k,d)=\int_0^1\frac{y^3\,dy}{(k^2+y^2)^{2+d}},\qquad
 B(p)=-3+12\int_0^1(G_p(y)-1)(y^{-5}+y^{3-8p})\,dy.
$$
Here $G_p(y)$ is the angular average of $g(y,u)^p$, where $g=1+(8u^2-2)y^4/3+y^8$ and $u$ is one coordinate of a uniform point on $S^3$. The normalization is $S_p=(V3^p)^{-1}\sup_\phi\int |\phi^*F_\lambda|^{2p}dv$, where $V$ is the round four-sphere volume. Uniformly for $p$ in any compact subinterval of $(0,3/4)$, the *optimized* moment has the additive expansion
$$
 S_p(k)=1+k^4[12 C(k,4p-2)+B(p)]+o(k^4).
$$
The upper cutoff is a sufficient range for this proof; it is not stated to be a necessary breakdown point. In particular the formula handles all joint approaches $p\longrightarrow1/2$ without a bound on their relative speed. It also identifies the next fixed-power coefficient for $1/2<p<3/4$, beyond the earlier first correction:
$$
 S_p(k)=1+\frac{6 k^{4-2d}}{d(1+d)}+k^4[B(p)-6/d]+o_p(k^4).
$$

**Proof from physical hemispheres.** Use the corrected zoom $h=k\exp(-k^2)$ of XLVII. The scaled near-hemisphere deficit there converges *uniformly* on each compact positive range of $p<1$ to $3(1-p)+12\int_0^1y^{-5}\langle D_p(g)\rangle dy$. The uniform quadratic Taylor bound for the Jensen difference times the physical weight is bounded by a constant times $y^3$ (including the exact exterior volume). Compactness and dominated convergence along arbitrary convergent sequences of $p$ suffice. Thus the negative of this limit equals $-3+12\int_0^1(G_p-1)y^{-5}dy$, using $\langle g-1\rangle=y^8$.

For the far hemisphere keep the exact singular integral $C(h,d)$, not an extrapolated power law. In its complementary integrand the inequality $|f^p-1|\le |f-1|\le C(h^2+y^2)^2$ implies a bound by $C y^3(1+y^{-2d_+})$, where $d_+=\max(0,4p_{\rm max}-2)<1$. Thus this part converges uniformly to $\int_0^1y^{3-8p}(G_p-1)dy$. Dropping the extra transition weight $(1+h^2y^2)^{-4(1-p)}$ from the constant integrand costs at most $C h^2 C(h,d)=o(1)$. For the latter estimate split at $y=h$ to get $C(h,d)\le C_J(1+L)h^{-2d_+}$ for $p$ in the specified compact interval $J$. This proves the centered expansion with $h$ instead of $k$. Replacing $h^4 C(h,d)$ by $k^4 C(k,d)$ changes it by $o(k^4)$ since the relative change in the prefactor and pointwise denominator is $1+O_J(k^2)$.

**Optimization, uniformly in power.** The nearest corrected boost distance of every optimizer is $o(1)$ uniformly on $J$: XLIII's total-variation estimate and power inequality are uniform there, $U_p(L)\to0$ uniformly by $U_p=U_{1-p}$ and the spherical integral (or compactness and monotonicity in rapidity), and $1-U_p(\delta)$ has positive minimum on $J$ for each fixed $\delta>0$. The corrected near-hemisphere $L^1$ error is $O(k^4(1+L))$. The far contribution is $O_J(k^4(1+L)k^{-2d_+})$ and changes by a relative $O_J(D)$ under residual boost $D=o(1)$. XLVII's comparison therefore bounds the possible gain by
$$
 -c_J D^2 + O_J(D k^{4-2d_+}(1+L)).
$$
This is $O_J(k^{8-4d_+}(1+L)^2)=o(k^4)$ because $d_+<1$. In the exact centered coefficient the limiting $B(p)$ is continuous by dominated convergence. This proves the claim with the advertised uniform additive remainder, not just relative error in the largest term.

**Reading the crossover.** The substitution $t=k^2+y^2$ gives
$$
 2C=\int_{k^2}^{1+k^2}(t^{-1-d}-k^2t^{-2-d})\,dt ,
$$
with logarithmic limits at $d=0,-1$. For $d>0$ fixed this gives the displayed two-term supercritical law. If $\eta=8(p-1/2)L=2dL$ stays bounded, with $\Phi(\eta)=(e^\eta-1)/\eta$ continuously extended at zero, expansion of the same elementary integral gives
$$
 S_p(k)=1+k^4\{12L\Phi(\eta)+A_*+6(1-e^\eta)\}+o(k^4)
$$
uniformly for bounded $\eta$. Here $A_*=B(1/2)-6$ is XLVII's critical constant. This is a crossover for the *optimized* observation, distinct from the previous balanced-chart moment law. It neither asserts the exact finite maximizing frame nor supplies a higher-charge phase realization.

Source: [previous balanced charge-two fractional moments and local Hessian](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.22).


## Global symmetry breaking at the squared-core fractional-moment scale

06V-L. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

This theorem builds on 06V-XLVIII's full-density local bifurcation for the balanced charge-two instanton. Let $p=1-c\lambda^2$, $\epsilon=4c\lambda^2$, with $c$ in any compact positive interval. Write $F(b)=I_p(b)/I_p(0)$, with inverse boost vector $b=n\sinh D$, $|n|=1$. Rotations are quotiented throughout. The limiting gain of the *globally optimized* moment is
$$
 \sup_b F(b)=1+\lambda^4\max_{s\in\mathbb R}4c(2c s^2-\sinh^2 s)+o(\lambda^4)
$$
uniformly on each such interval. In fact for fixed $c<1/2$ and small $\lambda$ the balanced chart is the unique global maximizer. For fixed $c>1/2$ exactly two global maximizing boosts lie on the real pole axis, with rapidities tending to the two nonzero solutions of $\sinh(2s)=4cs$. No conclusion about a charge-two phase realization follows.

**Uniformly bounded maximizing rapidity.** Let $d\mu_p=E^p dv/\int E^p dv$. The exact hemisphere comparison of XLVIII gives $d\mu_p/dv\le C\lambda^{-4}$ uniformly for the specified exponents. Indeed $\max E^p\le C\lambda^{-4p}$ and integrating the two core balls gives $\int E^p dv\ge c_0\lambda^{4-4p}$. In particular, uniformly in every direction $n$, with $x=n\cdot y$,
$$
 \mu_p\{1+x<t\}\le \min(1,C\lambda^{-4}t^2),\qquad
 \mathbb E_p(1+x)^{-1}\le C'\lambda^{-2}.
$$
The cap estimate follows from four-dimensional round volume; integrate the tail of the reciprocal, splitting at $\lambda^{-2}$. Since $B=\cosh D+x\sinh D\ge(e^D/2)(1+x)$, for $D>2\log(1/\lambda)+C_0$ we get $\mathbb E_p B^{-1}<1$. Jensen for exponent $\epsilon\in(0,1)$ now gives $F(b)=\mathbb E_p B^{-\epsilon}<1$. This excludes arbitrarily large rapidities without a fixed prefactor loss at powers near one.

On the remaining interval $0\le D\le 2\log(1/\lambda)+C_0$, central symmetry of $\mu_p$ gives the exact pair integrand
$$
 (1+(1-x^2)\sinh^2D)^{-\epsilon/2}\cosh(\epsilon\operatorname{artanh}(x\tanh D)).
$$
The cap bound at both poles gives $\mu_p\{1-x^2\ge a\lambda^2\}\ge1/2$ for one sufficiently small constant $a>0$, uniformly in $n$. The hyperbolic cosine is at most $\cosh(\epsilon D)$. Because $\epsilon D=o(1)$ and $\epsilon\log(1+a\lambda^2\sinh^2D)=o(1)$ uniformly in this interval, it follows that
$$
 F(b)\le1+C_1\epsilon^2D^2-c_1\epsilon\log(1+a\lambda^2\sinh^2D).
$$
For $a\lambda^2\sinh^2D\le1$ the logarithm is at least $(a/2)\lambda^2\sinh^2D$, which dominates $C_1\epsilon D^2/c_1$ for all sufficiently large $D$, uniformly since $\epsilon/\lambda^2$ is bounded. In the opposite case the logarithm is at least $\log 2$, whereas $\epsilon D^2=o(1)$. Therefore $F<1$ for all $D>D_0$ with a single constant $D_0$ independent of small $\lambda$. Since $F(0)=1$, the global supremum is attained inside this compact region.

**Why the axis is exact, not only asymptotic.** Decompose $b=v e_T+w$, $w\perp e_T$. On the compact boost set, $\epsilon^{-1}(F-1)$ converges in $C^2(b)$ to
$$
 -\tfrac12\log(1+|w|^2).
$$
Indeed the exponential Taylor remainder and derivatives are uniformly $O(\epsilon^2)$, the probability measure converges weakly to the fair polar pair, and the logs of $\sqrt{1+|b|^2}\pm v$ sum to $\log(1+|w|^2)$. Uniform convergence for the derivatives follows by equicontinuity on the compact product of sphere and boost set. Consequently any maximizer has $w=o(1)$; moreover in a fixed small tube about the axis the transverse Hessian is negative definite uniformly after dividing by $\epsilon$. Transverse sign reflections give $\nabla_w F(v,0)=0$. Hence every maximizer is exactly axial. All axial claims now follow on a compact interval from the $C^4$ profile in XLVIII. At fixed $c\ne1/2$ each limiting global extremum is isolated and nondegenerate; local strict concavity and reflection give the stated exact count and locations.

**Global transition even for detuned $c\to1/2$.** There are $\eta>0$ and $\lambda_0>0$ for which, whenever $|c-1/2|<\eta$ and $0<\lambda<\lambda_0$, the sign of $p-p_*(\lambda)$ gives the global transition: one balanced maximizer if $p\ge p_*$, and two symmetric axial maxima if $p<p_*$. Indeed choose a small fixed $r>0$ on which the limiting fourth derivative at $c=1/2$ is strictly negative. The strict unique limiting maximum at zero leaves a positive gap outside $[-r,r]$ on the compact interval. Both properties and negativity of the first derivative at $r$ persist in a sufficiently small fixed $c$ interval and then in the finite-scale profiles. For $s\in(0,r)$ the negative fourth derivative and evenness force $F'''(s)<0$ and therefore $F'(s)/s$ strictly decreases. It starts at the axial Hessian, positive precisely below $p_*$, and ends negative. This proves the exact global multiplicity, including the quartically stable case at equality. The claim is restricted to the stated squared-core scaling, not the intermediate region between it and the $1/\log(1/\lambda)$ boundary layer.

Source: [previous balanced charge-two fractional moments and local Hessian](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.22).


## The logarithmic correction to the charge-two local symmetry-breaking threshold

06V-LI. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

In the balanced equal-scale family, let $\lambda=\sqrt{(q-1)(q+3)}/2$, $L=\log(1/\lambda)$, and let $p_*$ be the axial stability root from XLVIII. Its expansion is
$$
 p_*=1-\lambda^2/2+\tfrac32\lambda^4 L
 -(\tfrac72-\tfrac32\log 2)\lambda^4+o(\lambda^4).
$$
This computes the root of the local Hessian. Its significance for global maxima in the squared-core regime requires the independent global argument in L. It is not a charge-two phase realization.

**Normalization against the exact density.** Put $r^2=1-T^2$, $u=w/r$, $X=1-r^2$, $Y=r^2u^2$. The numerator polynomial of the original balanced density is
$$
 M=(q-1)^2Y^2+(-2q^2+16q-22)XY+(10q^2-2)Y
$$

$$
 {}+4X^2+(2q^2+16q+22)X+(q+1)^2 .
$$
Divide by $M(q,1,0)=3(q+3)^2$ and call the resulting function $m_q$. Thus $m_q(0,u)=1$ for all $q$ in radial coordinates. The coefficients of the resulting degree-two polynomial in $r^2$ vary smoothly with $q$ and are bounded uniformly in $u$. This gives $m_q-m_1=O(|q-1|r^2)=O(\lambda^2 r^2)$; the normalization matters. At $q=1$,
$$
 m_1=1-r^2+(1+2u^2)r^4/12.
$$
The full denominator is proportional to $[\lambda^2+r^2(1-(q-1)^2u^2/4)]^4$; replacing it by $(\lambda^2+r^2)^4$ causes a relative $O(\lambda^4)$ error. On a hemisphere the volume element is proportional to $r^3 dr\,du_{S^3}/\sqrt{1-r^2}$, and the second sheet has the same law. The angular mean of $u^2$ equals $1/4$, so after these replacements the radial multiplier including the Jacobian is $f=(1-r^2+r^4/8)/\sqrt{1-r^2}$.

**Integrable errors and the finite part.** Denote the resulting unnormalized integrals for mass and its $r^2$ moment at $p=1$ by $D,N$, retaining the same normalization for the full density. On $0\le r\le1/2$ the error in $D$ is bounded by integrating $C r^3(\lambda^2 r^2+\lambda^4)/(\lambda^2+r^2)^4$, which is $O(1)$. For $N$ the extra $r^2$ implies $O(\lambda^2(1+L))$. On the rest of the interval both errors are $O(\lambda^2)$ after integration against the integrable Jacobian. Now write $f=1-r^2/2+h(r)$, where $h=O(r^4)$ at zero. Direct integration gives
$$
 D=\lambda^{-4}/12-\lambda^{-2}/12+O(1+L).
$$
For $N$, the two unweighted radial integrals with powers five and seven in the numerator have expansions $\lambda^{-2}/6-1/2+o(1)$ and $L-11/12+o(1)$, respectively, by setting $v=r^2+\lambda^2$. The residual integral converges by domination to $\int_0^1h(r)r^{-3}dr$: it is integrable at zero and the equator. Substituting $t=\sqrt{1-r^2}$ reduces the latter integral to the integral of $1/8-t/[2(1+t)^2]$ over $[0,1]$, giving $3/8-(\log 2)/2$. Consequently
$$
 N=\lambda^{-2}/6-L/2+1/3-(\log 2)/2+o(1).
$$
Therefore $\mu_1=N/D=2\lambda^2-6\lambda^4 L+(6-6\log2)\lambda^4+o(\lambda^4)$.

**Varying the exponent before taking the root.** Write $\mu_p=\mathbb E_p r^2$, with measure proportional to $E^p dv$. A constant may be subtracted from $\log E$ in $\partial_p\mu_p=\operatorname{Cov}_p(r^2,\log E)$. In the hemisphere coordinate $R$ of XLVIII, $r=\lambda R/(1+\lambda^2R^2/4)$, $R\le2/\lambda$. After stripping the polar normalization the multiplier inside the logarithm lies between positive constants times $(1+R^2)^{-4}$, and converges to that function at each fixed $R$. The rescaled mass and weighted first radial moment, including their first derivatives in $p$, are dominated for fixed $p_0>3/4$ and $p\in[p_0,1]$ by a constant times $R^3(1+R^2)^{1-4p_0}[1+\log(1+R^2)]$. This proves convergence in the quotient and its derivative along $p\to1$. The ratio of limiting beta integrals at $p$ is $2/(4p-3)$; hence $\lambda^{-2}\partial_p\mu_p\to-8$ along every such sequence.

With $\delta_*=1-p_*\sim\lambda^2/2$ from XLVIII, the mean value theorem yields $\mu_{p_*}=\mu_1+4\lambda^4+o(\lambda^4)$. The exact axial equation is $\delta_*=\mu_{p_*}/[4(1-\mu_{p_*})]$. Its quadratic term contributes a further $\lambda^4$ to $\delta_*$. Combining all terms proves the formula, including the finite constant.

Source: [previous balanced charge-two fractional moments and local Hessian](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.22).
