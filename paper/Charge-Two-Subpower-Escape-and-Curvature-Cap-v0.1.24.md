# Charge-two fractional moments: escaping boosts and the cost of a peak cap

## Escaping axial optimizers in the subpower intermediate window

06V-LII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Assume the balanced spherical charge-two curvature and normalization of 06V-L. In the same balanced charge-two family suppose $c=c(\lambda)\to\infty$, $\log c=o(L)$, $L=\log(1/\lambda)$, and $p=1-c\lambda^2$. Set $F=I_p/I_p(0)$ and let $s_c>0$ solve $\sinh(2s_c)=4cs_c$. Then, modulo rotations, for small cores there are exactly two global maximizing boosts, on the pole axis at signed rapidities $\pm(s_c+o(1))$, with
$$
 \sup F=1+\lambda^4\,4c[2cs_c^2-\sinh^2s_c]+o(\lambda^4).
$$
In particular the positive rapidity is $(\log c+\log\log c+\log4)/2+o(1)$ and the gain is asymptotic to $2\lambda^4c^2(\log c)^2$. The remainder in the first assertion is additive, not merely relative. This does not reach polynomially growing $c$, let alone the inverse-logarithmic power-one boundary layer.

**Localization with growing $c$.** The cap and reciprocal bounds in 06V-L remain uniform because $1-p=c\lambda^2\to0$; the core lower mass and peak upper density still give the normalized supremum $O(\lambda^{-4})$. As there, exclude all $D>2L+C$, where $D$ is the unsigned rapidity. With $\epsilon=4c\lambda^2$, on the remaining interval the loss/gain estimate is still $F\le1+C_1\epsilon^2D^2-c_1\epsilon\log(1+a\lambda^2\sinh^2D)$. Indeed $\epsilon(L+1)^2\to0$. The region $a\lambda^2\sinh^2D>1$ is excluded at once. In its complement exclude $D\ge 2\log(2+c)$ because $\sinh^2 D/(cD^2)\to\infty$ uniformly there. Thus maxima satisfy $D\le D_c=2\log(2+c)$. All fixed powers of $e^{D_c},c,L$ are $\lambda^{-o(1)}$.

**Controlled polar moments.** Uniformly along this regime $\mu_p=2\lambda^2+O(\lambda^4(1+L+c))$ by LI's $p=1$ estimate and the uniform $O(\lambda^2)$ derivative in XLVIII. The fourth moment of $r$ is $O(\lambda^4(1+L))$: its core integral is bounded by $C\lambda^4\int_0^{2/\lambda}R^7(1+R^2)^{-4p}dR$, where the possible detuning growth is at most $\exp[O(c\lambda^2 L)]=1+o(1)$.

**Transverse elimination.** On the boost ball $D\le D_c+1$, $\epsilon^{-1}(F-1)$ differs in $C^2(b)$ from $-\tfrac12\log(1+|w|^2)$ by $o(1)$, where $b=v e_T+w$. To quantify convergence couple each $y$ to $\operatorname{sgn}(T)e_T$, a fair pair by reflection; the expected distance is $O(\lambda)$ by $\mu_p=O(\lambda^2)$. The logarithm of $B=\sqrt{1+|b|^2}+b\cdot y$ and its first two $b$ derivatives have Lipschitz constants in $y$ at most $C\exp(CD_c)$ since $B\ge e^{-(D_c+1)}$. Taylor expansion of the exponential and two derivatives contributes at most $C\epsilon\exp(CD_c)$ after division by $\epsilon$. Both errors tend to zero. Any maximizer therefore has $w=o(1)$. In a fixed small tube about $w=0$ the transverse Hessian of the limit is uniformly negative, independently of $v$. Reflection makes the transverse gradient zero on the axis, giving exact axiality.

**Absolute axial model error.** On $|s|\le D_c+1$, put $Z=\log(\cosh s+T\sinh s)$. The even part has mean $\tfrac12\mathbb E_p\log(1+r^2\sinh^2s)$. Replacing the logarithm by $r^2\sinh^2s$ costs $O(e^{C D_c}\mathbb E_p r^4)$, including two $s$ derivatives (differentiate the nonnegative-argument Taylor remainder). Also $\mathbb E_p Z^2=s^2+O(e^{CD_c}\mu_p)$ in $C^2$, since $1-|T|\le r^2$ and the derivatives of $Z^2$ are Lipschitz in $T$ with this bound. Taylor expansion of $e^{-\epsilon Z}$ incurs $O(\epsilon^3 e^{C D_c})$ in the same norm. Consequently
$$
 \left\|\lambda^{-4}(F-1)-H_c\right\|_{C^2([-D_c-1,D_c+1])}
 \le \lambda^{2-o(1)},\qquad H_c(s)=4c(2cs^2-\sinh^2s).
$$
This uses the previous estimates on $\mu_p$ and its fourth moment, and $\epsilon=4c\lambda^2$. The constants in the exponent $e^{C D_c}$ are absolute for the fixed derivative order, so no uniformity at polynomial growth is implicit.

**Maxima.** $H_c$ increases on $(0,s_c)$ and decreases on $(s_c,\infty)$. Its second derivative $4c(4c-2\cosh(2s))$ is at most $-k c^2s_c$ throughout $[s_c-1,s_c+1]$ for fixed $k>0$ once $c$ is large, since $\cosh(2s_c)\sim4cs_c$. Consequently outside this interval on the positive axis its gap below the maximum diverges. The uniform $C^2$ error gives one strict global maximum inside the interval and its signed mirror, with the asserted location and gain. Taking logs of $e^{2s_c}\sim 8cs_c$ gives the displayed rapidity asymptotic.

The fourth-order error is an absolute error in the optimized moment ratio. The finite quadratures test the axial asymptotic, not global optimality. This is a curvature result and does not construct a charge-two phase realization.

Source: [previous charge-two fractional transition](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.23).


## A curvature cap truncates the symmetry-breaking rapidity

06V-LIII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

In the balanced charge-two family of 06V-XXXIV and 06V-L, let $J_*=\max E$ be the exactly minimized peak round energy density. Fix $K\ge1$ and $c>0$, put $p=1-c\lambda^2$, and restrict the conformal representatives to peak density at most $KJ_*$. Let $s_c=0$ for $c\le1/2$, and otherwise let $s_c>0$ be the unique positive solution of $\sinh(2s_c)=4cs_c$. Set $s_K=\min(s_c,\log(K)/4)$. Then
$$
 \max_{\mathrm{peak}\le KJ_*}I_p/I_p(0)
 =1+4c\lambda^4(2cs_K^2-\sinh^2 s_K)+o(\lambda^4).
$$
Every optimizer is exactly axial for sufficiently small cores (modulo isometries), and its unsigned rapidity converges to $s_K$. This is a leading optimal value, not a finite-scale formula for the unconstrained maximizing boost. For $1<K<e^{4s_c}$ the optimizing rapidity equals the cap boundary exactly for sufficiently small cores: the strict limiting slope at that endpoint persists in a fixed neighborhood by the axial derivative expansion.

**Peak geometry.** Use the balanced real stereographic pole direction $P\in S^4$, not the latitude coordinate. The inverse boost $b=vP+w$, $w\perp P$, multiplies the peak fourth-root integrand by $\sqrt{1+|b|^2}+b\cdot y$. Since the balanced energy has value $J_*$ at both antipodes $\pm P$, the peak fourth-root ratio is at least $\sqrt{1+v^2+|w|^2}+|v|$. At $w=0$ equality is attained since both the multiplier and the density share a maximizing pole. Thus axial rapidity $s$ costs *exactly* $e^{4|s|}$ in peak density, projection to the axis preserves feasibility, and the feasible set lies in the compact ball $\sqrt{1+|b|^2}\le K^{1/4}$.

**Optimization on the cap.** Uniformly on this compact set, $(I_p/I_p(0)-1)/(4c\lambda^2)$ converges with two derivatives to $-\log(1+|w|^2)/2$ by 06V-L. Balance is feasible, so every constrained maximizer has $w=o(1)$. The transverse Hessian is uniformly negative definite throughout a fixed small tube; symmetry gives zero first transverse derivative on the axis. Consequently the axial projection strictly improves the objective if $w\ne0$ and remains feasible. The axial interval is exactly $|s|\le\log(K)/4$. Maximizing the limiting fourth-order profile $4c(2c s^2-\sinh^2s)$ there gives the result by its derivative and compactness. When $K=1$, balance is the sole feasible boost exactly. All statements refer to energy density, not the curvature norm itself. The necessary phase-gradient/singular-gap benchmark $(\mathrm{peak}/12)^{1/4}$ rises along this axis by $e^{|s|}$; nothing proves the benchmark can be attained or that a charge-two phase realization exists.

Source: [previous charge-two fractional transition](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.23).
