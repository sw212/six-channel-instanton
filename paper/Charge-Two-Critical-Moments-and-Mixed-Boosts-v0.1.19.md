# Charge-two instanton curvature: critical moments, general boosts and merger response

Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research companion; not human peer reviewed.

This companion works with the same explicit balanced charge-two family as [the previous curvature proofs](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.18). It does not construct a charge-two phase matrix, nor does it change the charge-one theorem.

## The charge-two half-moment crossover and its log-radius law

06V-XXXVIII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

This is a statement about the round energy density, not a phase realization or a conformal minimization claim at fractional moments.

For the balanced density $E$ put $\lambda^2=(q-1)(q+3)/4$, $J=12(q+1)^2/\lambda^4$, $k=4p$, $\theta=2k-4=8p-4$ and $L=\log(1/\lambda)$. As $\lambda\downarrow0$, uniformly for $|\theta|\le1/2$,
$$
 \frac{\int_{S^4}E^p\,dv}{4\pi^2 J^p\lambda^{8p}}
 = \frac{\lambda^{-\theta}-1}{\theta}
   -\frac{\lambda^{-\theta}}{2(k-1)}+b(p)+O(\lambda).
$$
The first quotient equals $L$ when $\theta=0$. The regular outer coefficient is
$$
 b(p)=\int_0^1 r^{-1-\theta}\left[\frac{\mathbb E_u\{1-r^2+(1+2u^2)r^4/12\}^p}{\sqrt{1-r^2}}-1\right]dr,
$$
where the expectation applies to the $p$th power and $u$ is one coordinate of a uniform point on $S^3$. Thus on **every** joint path $\lambda\downarrow0$, $p\to1/2$, the normalized moment above is asymptotic to $L\,\mathrm{exprel}(\theta L)$, with $\mathrm{exprel}(x)=(e^x-1)/x$. The formula retains the finite-part correction at the critical exponent:
$$
 \frac{\int E^{1/2}\,dv}{4\pi^2 J^{1/2}\lambda^4}
 =L+C_{1/2}+O(\lambda),\qquad
 -\tfrac12<C_{1/2}=b(1/2)-\tfrac12<-\tfrac12+\tfrac1{\sqrt8}<0.
$$

**Reduction and uniform estimate.** Use the two pole sheets from 06V-XXXVI and let $r=|(v,w)|$, $u=w/r$. With $X=1-r^2$, $Y=r^2u^2$, the exact normalized numerator is $m_q=M(X,Y)/(3(q+3)^2)$. Here
$$
 M=(q-1)^2Y^2+(-2q^2+16q-22)XY+(10q^2-2)Y+4X^2+(2q^2+16q+22)X+(q+1)^2.
$$
At $q=1$ it becomes $m_1=1-r^2+(1+2u^2)r^4/12$. This is positive uniformly to the chart edge: its minimum is at least $1/12$. The numerator is normalized to one at $r=0$ for every $q$, so smoothness of the coefficients gives $|m_q-m_1|\le C(q-1)r^2$. Since $q-1=O(\lambda^2)$ and $p$ lies in a fixed compact subset of $(0,\infty)$, $|m_q^p-m_1^p|\le C\lambda^2r^2$. The denominator before raising to power $-k$ is $\lambda^2+r^2-(q-1)^2r^2u^2/4$. Compared with $\lambda^2+r^2$ the relative error is $O(\lambda^4)$ uniformly.

Write $a_p(r)=\mathbb E_u[m_1^p]/\sqrt{1-r^2}$ and $K=(1+\lambda^2/r^2)^{-k}$. The normalized integral in the statement is therefore
$$
 \int_0^1r^{-1-\theta}a_p(r)K\,dr + O(\lambda).
$$
Indeed the numerator error is $O(\lambda^2)$ after integration since $r^{1-\theta}/\sqrt{1-r^2}$ is uniformly integrable. The relative denominator error contributes $O(\lambda^4 \lambda^{-1/2}(1+L))=O(\lambda)$ by splitting at $\lambda$ and $1/2$: the volume weight at $r<\lambda$ provides the missing positive power. Near zero $a_p(r)-1=O(r^2)$ uniformly. In its difference term replacing $K$ by 1 costs $O(\lambda^{3/2}(1+L))$ or less: use $1-K\le C\min(1,\lambda^2/r^2)$ for $r\le1/2$ and the integrable edge bound beyond $1/2$. This proves the displayed reduction to the flat radial core plus $b(p)$ with a uniform $O(\lambda)$ remainder.

For the flat core subtract $\int_\lambda^1r^{-1-\theta}dr$ and rescale $r=\lambda t$. Extending the resulting integral to infinity costs $O(\lambda^2)$ uniformly because the difference kernel on $t>1$ is $O(t^{-2})$. The constant is
$$
 \int_0^\infty t^{-1-\theta}\left[(1+t^{-2})^{-k}-\mathbf1_{t\ge1}\right]dt
 =-\frac1{2(k-1)}.
$$
For $k>2$ this is the difference between $1/[2(k-1)(k-2)]$, by the substitution $x=t^2$, and $1/[2(k-2)]$. Both sides are real analytic for $7/4<k<9/4$ and continuous at its endpoints by uniform domination on compact neighborhoods: at zero the positive integrand is $O(t^3)$ (the exponent cancels identically); at infinity the tail is $O(t^{-3-\theta})$ even after multiplication by logarithmic differentiation factors. This proves the uniform expansion. The combined corrections are $O(1+\lambda^{-\theta})$; their ratio to the leading term is $O(L^{-1}+|\theta|)$, as follows directly by considering $|\theta|L$ below or above one.

At $p=1/2$, the integrand of $b(p)$ is the average of
$r^{-1}[\sqrt{1+\kappa r^4/(1-r^2)}-1]$, $\kappa=(1+2u^2)/12$. It is strictly positive. The bracket is strictly below $\sqrt\kappa\,r^2/\sqrt{1-r^2}$. Integrating and using $\mathbb E u^2=1/4$ and Jensen gives $0<b(1/2)<\sqrt{\mathbb E\kappa}=1/\sqrt8$. This fixes the sign of the finite correction, independently of its numerical evaluation.
### Which radii actually contribute?

The scalar asymptotic also identifies the joint probability law. Sample a point with probability proportional to $E^p\,dv$. Let $S=\mathrm{sign}(T)$, $U=\log(1/r)/L$, and $\omega=(v,w)/r\in S^3$. The two pole signs are exactly equiprobable and independent of $(U,\omega)$. For **every** joint path with $p\to1/2$, not just a bounded transition window, the law of $(S,U,\omega)$ differs in total variation by $O(L^{-1}+|\theta|)$ from the product of a fair sign, uniform round angle on $S^3$, and the density
$$
 f_{\theta L}(u)=\frac{e^{\theta Lu}}{\int_0^1 e^{\theta Lv}dv}\,\mathbf1_{[0,1]}(u).
$$
In particular at $p=1/2$ every fixed interval of logarithmic radii gets asymptotically its length in probability. If $p=1/2+\tau/L$ with $\tau$ bounded then
$$
 \int E^p\,dv=4\pi^2\sqrt{48}\,\lambda^2 L\left[\frac{\sinh(4\tau)}{4\tau}+O(L^{-1})\right]
$$
uniformly, with the quotient equal to one at zero. If $\theta L\to+\infty$, $\theta\log(r/\lambda)$ converges in total variation to a unit exponential variable; if $\theta L\to-\infty$, the corresponding variable is $|\theta|\log(1/r)$. In both cases the asymptotic pole sign and angle remain independent.

For the proof, strip off the common factor $4\pi^2 J^p\lambda^{8p}$ and compare the exact radial-angular measure with $\mathbf1_{[\lambda,1]}r^{-1-\theta}dr$ times uniform angle and fair sign. Its **absolute**, angularly uniform integrated discrepancy is $O(1+\lambda^{-\theta})$, not just a bound on its signed integral. On $r<\lambda$, $K\le(r/\lambda)^{2k}$ and $2k-\theta=4$ give a total $O(\lambda^{-\theta})$. On $[\lambda,1/2]$ use $|1-K|\le C(\lambda/r)^2$, and the pointwise normalized angular numerator and Jacobian equal $1+O(r^2)$, uniformly for the exact density; the anisotropic denominator incurs relative $O(\lambda^4)$. On $[1/2,1]$ use the integrable edge majorant $C/\sqrt{1-r^2}$. These estimates are uniform for $|\theta|\le1/2$, $\lambda$ sufficiently small. Dividing by $L\,\mathrm{exprel}(\theta L)$ and normalizing both measures yields the stated rate. Changing variables gives the tilted density, and its distances after the two final rescalings from the unit exponential law are exactly $e^{-|\theta|L}$. The raw-moment formula uses $J\lambda^4=12(q+1)^2$ and $\lambda^{4p}=\lambda^2 e^{-4\tau}$. These are balanced-gauge statements, not claims of conformal minimization for $p<1$.


Source: [balanced charge-two curvature and fixed-exponent moment laws](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.18).


## Curvature maxima under arbitrary conformal boosts of the equal-scale charge-two instanton

06V-XXXIX. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Balanced target coordinates $(T,v,w)\in S^4$ have real coordinate $T$, imaginary vector $v\in\mathbb R^3$ and latitude $w$. Write a finite boost as $(b_T,b_v,b_w)$ of norm $<1$, and $q=(3-s)/(1+s)$. A round rotation of the target simply rotates the answer. The reference polynomials, with $X=T^2$ and $Y=w^2$, are
$$
 D=(q+1)^2-(q-1)^2Y-4X.
$$

$$
 M=(q-1)^2Y^2+(-2q^2+16q-22)XY+(10q^2-2)Y+4X^2+(2q^2+16q+22)X+(q+1)^2.
$$
Up to constant factors the boosted fourth root is $(1+b_T T+b_v\cdot v+b_w w)M^{1/4}/D$ with the same polynomials as 06V-XXXIV. The conclusion is a characterization in balanced coordinates, not a phase realization.

**Classification for $1<q<3$.** All maximizers have $v$ along $b_v$ if $b_v\ne0$; if $b_v=0$, then $v=0$. Except for the possible sign of $T$, their coordinates are unique. If $b_T\ne0$ there is exactly **one** maximizer, with $T$ nonzero and of the sign of $b_T$. If $b_T=0$ there are exactly **two** maximizers with opposite $T$, unless they have merged at $T=0$. No such merger is possible under *any* finite boost with $b_T=0$ for $q\le\sqrt6$. For $q>\sqrt6$, some boosts produce mergers, but not all: for example, a sufficiently large axial boost does and a pure imaginary-coordinate boost does not.

Here is an exact necessary-and-sufficient test for merger, including arbitrary mixtures of latitude and imaginary directions. Reflect the latitude to make $b_w\ge0$, put $b=(|b_w|,|b_v|)$, and denote a unit boundary point of the positive quarter-disk by $n=(w,z)$. With $G$ below set $g(n)=\nabla\log G(n)$. The full finite-velocity merger set in the $b$ plane is
$$
 b=\frac{g(n)+\tau n}{1-n\cdot g(n)-\tau},\qquad
 \tau\ge0,\quad 1-n\cdot g(n)-\tau>0,\quad |b|<1 .
$$
The two signs meet at that unique disk point $n$. A point on the boundary is attainable by *some* finite boost iff $|g(n)|+n\cdot g(n)<1$. The formula uses only derivatives of explicit rational polynomials and a circle parameter; it does not require classifying local extrema of a function on $S^4$.

**Convex reduction.** Use $y=(w,z)$, $z$ the signed coordinate on a fixed imaginary axis oriented with the boost, and the full disk $|y|\le1$. Reflections will make both components nonnegative. Eliminating $T$ by its better sign, the numerator is
$$
 L(y)=1+b\cdot y+|b_T|\sqrt{1-|y|^2}.
$$
The denominator is $G(y)=D(y)/M(y)^{1/4}$ with $X=1-w^2-z^2,\ Y=w^2$. Put $d=q+3$, $a=3-q$, $D_0=(q-1)(q+3)$. Then $D=D_0+a(q+1)w^2+4z^2$. A key representation is $M=3\det(dI-Q(y))$, where
$$
 Q(y)=
 \begin{pmatrix}a w^2+b_1 z^2 & h w z\\h w z&a w^2+b_2 z^2\end{pmatrix},\qquad
 b_1+b_2=2(q+5)/3,\ b_1b_2=4/3,\ h^2=4aq/3 .
$$
The real roots $b_1,b_2$ are positive since $(q+5)^2>12$. The $w^2z^2$ coefficient of $\det Q$ is $2a(5-q)/3\ge0$, so $Q(y)$ is positive semidefinite at **every** vector in $\mathbb R^2$, not just on the disk. Its quadratic dependence implies matrix convexity by polarization. Thus $S(y)=dI-Q(y)$ is matrix concave. It is positive definite on the closed disk: at the origin it is positive and its determinant is $M/3>0$ throughout, so no eigenvalue crosses zero. Positivity of $M$ also follows directly in its original variables, as its mixed $XY$ coefficient is at least $-8$ and its linear $Y$ coefficient at least $8$, with $0\le X\le1$.

On positive definite two-by-two matrices, $\sqrt{\det S}=\inf_{\det H=1,H>0}\tfrac12\mathrm{tr}(HS)$ by the arithmetic-geometric mean inequality (equality at $H=\sqrt{\det S}\,S^{-1}$). Hence it is increasing in matrix order and concave. Taking another square root shows $u(y)=M(y)^{1/4}>0$ is concave. With $Q_D=\mathrm{diag}(a(q+1),4)$, the function
$$
 (y,u)\mapsto (D_0+y^tQ_D y)/u
$$
is strictly convex jointly for $u>0$ and decreasing in $u$: its Hessian form is $2\|\delta y-y\,\delta u/u\|_{Q_D}^2/u+2D_0(\delta u)^2/u^3$. Composing with the concave positive $u(y)$ gives strict convexity of $G$ for $q<3$. It is smooth and even in each coordinate, hence strictly increases in each absolute coordinate away from zero at fixed other coordinate. This also proves when $b_v=0$ that an optimizer has $z=0$, removing any spurious orientation-degeneracy from axial symmetry.

The positive ratio $L/G$ has a unique disk maximizer: if two distinct points had maximal value $c>0$, strict concavity of $L-cG$ would give a larger value between them. When $b_T\ne0$, the numerator gains order $\sqrt{\epsilon}$ on moving a boundary point radially inward by $\epsilon$, while $D,M$ and the linear part vary only by $O(\epsilon)$. Thus the maximum is interior and the sign of $T$ is fixed. If $b_T=0$ a positive-interior value of $1-|y|^2$ permits both signs; a boundary point permits only zero. The maximizer may be found by convex optimization of $cG-L$ (vary $c$ until its minimum equals zero). At $q=3$, $G$ depends on $z$ alone and is strictly convex there. For fixed $z$ align $(T,w)$ with $(b_T,b_w)$ whenever this vector is nonzero: the one-variable numerator is $1+|b_v|z+\sqrt{b_T^2+b_w^2}\sqrt{1-z^2}$. Its ratio has a unique maximizer with $z<1$ and the orientation is unique. If $b_T=b_w=0$, precisely the full circle of $(T,w)$ over the unique $z<1$ survives, including the original circle at zero boost (the transverse law checks the endpoint derivative).

**Boundary and global threshold.** At $b_T=0$, differentiability and the supporting-hyperplane condition for the convex disk give $\nabla L-c\nabla G=\lambda n$, $\lambda\ge0$, at $|n|=1$, with $c=L(n)/G(n)$. By concavity of $L-cG$ this is also sufficient. Divide by $L(n)$, write $\tau=\lambda/L(n)$, and solve the resulting linear equation for $b$ to obtain the stated parametrization. Each coordinate of $g$ has the sign of the respective coordinate of $n$, so $n\cdot g>0$. At fixed $n$, the prescribed speed increases with $\tau$ as long as the denominator is positive; thus velocities $<1$ occur precisely under the stated strict inequality.

To see why the axial direction gives the threshold for *any* merger, write $Y=w^2$, $Z=z^2$ on the boundary. The radial logarithmic derivative of $D$ is $2d_y/(D_0+d_y)$, $d_y=a(q+1)Y+4Z\ge a(q+1)$, strictly for $Z>0$. If $\lambda_1,\lambda_2$ are the eigenvalues of $Q(n)$, then the radial logarithmic derivative of $M^{-1/4}$ equals $\tfrac12\sum_j\lambda_j/(d-\lambda_j)$. The average eigenvalue is $aY+(q+5)Z/3\ge a$ and $x/(d-x)$ is convex increasing on $[0,d)$. Hence
$$
 n\cdot g(n)\ge\frac{2a(q+1)}{D_0+a(q+1)}+\frac a{d-a}
 =\frac{(3-q)(q+2)}{2q}=h_q
$$
with equality only at $Z=0$. At merger $n\cdot g(n)\le n\cdot b/(1+n\cdot b)<1/2$, so $q>\sqrt6$ is necessary. Conversely, at the axial boundary $g=h_q n$ and the admissibility test is $2h_q<1$, equivalent to $q>\sqrt6$. This proves the global threshold on the complete four-dimensional boost subspace $b_T=0$, while $b_T\ne0$ selects a single sign rather than merging a symmetric pair.

Source: [balanced charge-two curvature and fixed-exponent moment laws](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.18).


## The cubic response of a charge-two curvature peak at merger

06V-XL. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Assume $1<q<3$ and write the boosted fourth root in balanced target coordinates as $(1+b\cdot y+\epsilon T)/G(y)$, where $\epsilon=b_T$, $y=(w,z)$, $|y|^2+T^2=1$. The imaginary coordinates are aligned as in the mixed-boost theorem. The ratio suppresses the kinematic factor common to all points at a given boost. The positive smooth inverse density $G=D/M^{1/4}$ has positive definite Hessian: in the determinant/perspective proof, its Hessian is the strictly positive joint Hessian restricted to $(v,du(v))$, plus the nonnegative correction $f_u u''(v,v)$.

Let $n$ be any quarter-circle point for which $g=\nabla\log G(n)$ satisfies $|g|+n\cdot g<1$. For small **signed** $\tau$ put
$$
 b_\tau=\frac{g+\tau n}{1-n\cdot g-\tau},\quad L_\tau=1+b_\tau\cdot n,\quad
 c_\tau=L_\tau/G(n),\quad H=\nabla^2G(n),\quad K=n^tH^{-1}n .
$$
At $\tau=0$ the symmetric peaks have just merged; for $\tau>0$ the meridian point $n$ satisfies the strict outward-gradient condition. Consider $\epsilon>0$, $\epsilon\downarrow0$, with $\tau/\epsilon^{2/3}\to\xi\in\mathbb R$. The maximizing real component is positive and obeys
$$
 T/\epsilon^{1/3}\ \longrightarrow\ t_\xi,\qquad
 \frac{c_0}{2K}t_\xi^3+L_0\xi\,t_\xi=1,\quad t_\xi>0 .
$$
The unique positive root also gives the full shift within the disk and the peak gain:
$$
 (y-n)/\epsilon^{2/3}\to-\frac{t_\xi^2}{2K}H^{-1}n,
$$

$$
 \frac{\max[(1+b_\tau\cdot y+\epsilon T)/G(y)]-c_\tau}{\epsilon^{4/3}}
 \to\frac{t_\xi-L_0\xi t_\xi^2/2-c_0 t_\xi^4/(8K)}{G(n)}.
$$
In particular the exactly critical displacement is $(2K\epsilon/c_0)^{1/3}$ to leading order, not linear, and the gain coefficient is $3(2K/c_0)^{1/3}/(4G(n))$. These are not results restricted to the axial direction. For $\epsilon<0$ reflect the real coordinate.

**Proof.** At $\epsilon=\tau=0$ the global disk maximizer is unique and equals $n$ by the mixed-boost root condition. Compactness gives convergence to it for any vanishing pair of parameters. Write $\delta=y-n$. The exact sphere constraint is $n\cdot\delta=-(T^2+|\delta|^2)/2$. The baseline competitor $y=n,T=0$ gives $c_\tau$, and
$$
 1+b_\tau\cdot y+\epsilon T-c_\tau G(y)
 =\epsilon T+L_\tau\tau\,n\cdot\delta-\tfrac12c_\tau\delta^t H\delta+O(|\delta|^3).
$$
The sign of $\epsilon$ selects $T\ge0$. At the optimum the left side is nonnegative, so for bounded $\tau/\epsilon^{2/3}$ strong positive curvature gives $|\delta|^2\le C(\epsilon T+\epsilon^{2/3}T^2)$. Also $|\delta|\ge T^2/2$; it follows that $T=O(\epsilon^{1/3})$ and $\delta=O(\epsilon^{2/3})$. On the rescaled compact sets, divide the expansion by $\epsilon^{4/3}G(y)$. Any limit pair $(t,V)$ has $t\ge0$, $n\cdot V=-t^2/2$ and limiting gain
$$
 [t+L_0\xi\,n\cdot V-\tfrac12c_0 V^t H V]/G(n).
$$
Every such finite pair is attained to leading order: set $T=\epsilon^{1/3}t$ and $y=\sqrt{1-T^2}(n+\epsilon^{2/3}V_\perp)/|n+\epsilon^{2/3}V_\perp|$, with $V_\perp=V-(n\cdot V)n$. Signed coordinates are harmless; for an axial endpoint of the quarter-circle the optimizing tangential component vanishes by reflection. For fixed $t$, quadratic minimization yields $V=-t^2H^{-1}n/(2K)$. The resulting quartic has strictly positive derivative at zero, negative derivative at infinity, and exactly one positive critical point: when $\xi<0$ its cubic has a negative initial slope but a positive right side and only one positive crossing after its minimum. This proves all the limits.

**Above threshold.** At a fixed admissible $\tau>0$, $T/\epsilon\to1/(L_\tau\tau)$ and the gain divided by $\epsilon^2$ tends to $1/[2G(n)L_\tau\tau]$. Indeed the exact constraint and strict outward gradient give $T,|\delta|=O(\epsilon)$ in the same expansion. Rescaling by $\epsilon$ bounds the gain above by $(t-L_\tau\tau\,t^2/2)/G(n)$, equality attainable to leading order along $y=n\sqrt{1-T^2}$. This distinction concerns the reduced ratio: if one reinstates the Lorentz prefactor $(1-|b_\tau|^2-\epsilon^2)^{-1/2}$ its own order-$\epsilon^2$ variation must be added in this last gain statement. At the critical $4/3$ scale that variation is lower order. No conclusion about phase realization or the stochastic effect of a generic noise model is implied.

Source: [balanced charge-two curvature and fixed-exponent moment laws](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.18).
