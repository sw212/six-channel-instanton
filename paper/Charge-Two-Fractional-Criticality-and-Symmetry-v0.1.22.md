# Charge-two instantons: optimized half-power and subcritical moments, and local symmetry breaking near the conserved power

Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research companion; not human peer reviewed.

For the balanced two-core instanton, we compute the optimized critical and subcritical corrections and identify the local bifurcation of the balanced chart in a narrower layer near power one. All statements refer to the specified charge-two curvature; no higher-charge phase realization or change to the charge-one theorem follows.

## The critical first excess of the optimized half moment

06V-XLVI. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

For the balanced equal-scale charge-two family of 06V-XLII–XLV, write $k=\lambda/2$, $L_k=\log(1/k)$, $V=8\pi^2/3$. At the fixed critical exponent $p=1/2$,
$$
 \sup_\phi\frac{1}{V\sqrt3}\int_{S^4}|\phi^*F_\lambda|\,dv
    =1+12 k^4 L_k+O(k^4).
$$
This is the **optimized** half moment. It is not the fixed balanced-gauge half moment or the moving-$p$ boundary law at $p=1$. The coefficient comes from exactly half the logarithmic tail of the distant template: using its full spherical moment here would give a coefficient twice as large.

**The near hemisphere.** Use the uncorrected centered stereographic zoom $H:y=kZ$. Write $d\nu=dv/V$, and $f$ for the pullback of the energy density of the nearer target hemisphere divided by $3$, extended by zero. Then $\int f\,d\nu=1$ exactly. The expansion of 06V-XLIV on $0\le R=|Z|\le1/k$ says
$$
 |f-1|\le C\bigl(k^2+k^4(1+R^2)^2\bigr).
$$
Beyond $1/k$ the round volume is $O(k^4)$. Squaring the displayed bound and integrating against $12R^3(1+R^2)^{-4}dR$ gives $\int(f-1)^2d\nu=O(k^4)$, since $k^8\int_0^{1/k}R^3dR=O(k^4)$. Thus
$$
 0\le1-\int\sqrt f\,d\nu=\frac12\int(1-\sqrt f)^2d\nu=O(k^4).
$$
In *every* gauge the near contribution is at most one by concavity and its fixed energy; these estimates do not assume the near density is uniformly close to a constant at the equator.

**The opposite hemisphere.** Use the inverted zoom coordinate $Z'$ centered at the other pole, with $R=|Z'|\le1/k$. Denote its local normalized density by $f_-$. Reflection and 06V-XLIII give $|f_--1|\le Ck^2(1+R^2)$ on that domain. The map from the far-centered chart to the near-centered source is inversion with factor $k^{-2}$, whose round length factor is $k^2(1+R^2)/(1+k^4R^2)$. Changing variables for the half moment leaves the square of this length factor. Thus the contribution of this hemisphere in the near-centered gauge is
$$
 12 k^4\int_0^{1/k}\frac{ R^3\,\overline{\sqrt{f_-}}(R)}
          {(1+R^2)^2(1+k^4 R^2)^2}\,dR .
$$
The overbar averages the angular $S^3$. Replacing it by one in the integral costs $O(1)$ before the $12k^4$: $|\sqrt{f_-}-1|\le |f_--1|$ and $k^2\int_0^{1/k}R^3/(1+R^2)dR=O(1)$. Replacing the second denominator by one also costs $O(1)$ since its relative error is $O(k^2)$ on this interval. Finally $\int_0^{1/k}R^3/(1+R^2)^2dR=L_k+O(1)$. Summing the disjoint hemispheres gives the matching centered lower bound.

**Arbitrary optimizers.** For fixed scale there is a maximizing gauge, as in 06V-XLIV. Let $d$ be its rapidity relative to the nearer uncorrected core chart, modulo isometries. By 06V-XLIII and the centered lower bound, $d=O((\lambda+U_{1/2}(L_k))^{1/2})=O(k^{1/2}+k\sqrt{L_k})$; hence $dL_k=o(1)$. Compared with the centered gauge, the moment on each separately transported hemisphere changes by a multiplicative factor between $e^{-2d}$ and $e^{2d}$: after change of variables the inverse Jacobian is raised to the power $1-p=1/2$. Bound the near hemisphere by one exactly, and bound the far hemisphere by $e^{2d}(12k^4L_k+O(k^4))$. This gives the claimed $O(k^4)$ remainder in the supremum. The proof uses positive disjoint hemisphere measures rather than globally adding two ideal densities. It does not identify the next constant or a finite optimizer.

A related subcritical consequence, not a first-coefficient theorem: for every fixed $0<p<1/2$, the normalized supremum is $1+O_p(k^4)$. For the near hemisphere $0\le1+p(f-1)-f^p\le C_p(f-1)^2$ on $f\ge0$ by continuity and Taylor expansion at one, so its centered deficit is $O_p(k^4)$. For the far hemisphere the same change of variables gives a constant multiple of
$$
 k^{8(1-p)}\int_0^{1/k} R^3(1+R^2)^{-4p}\,dR=O_p(k^4)
$$
since $f_-$ is uniformly bounded and $3-8p>-1$. Use Jensen and bounded near-optimizer rapidity for the reverse inequality. The sign and exact coefficient of the subcritical order are not established here.

Source: [balanced charge-two family, exact density and previous conformal profiles](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.21).


## The subcritical optimized coefficient and the finite critical constant

06V-XLVII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Consider the equal-scale balanced charge-two curvature family and the normalization of 06V-XLIII–XLV. With $k=\lambda/2$, put $S_p(k)=\sup_\phi(V3^p)^{-1}\int |\phi^*F_\lambda|^{2p}dv$, and write $\langle\cdot\rangle$ for the average over a uniform point of $S^3$ with first coordinate $u$. For $y\ge0$ set
$$
 g(y,u)=1+\frac{8u^2-2}{3}y^4+y^8,\qquad G_p(y)=\langle g(y,u)^p\rangle.
$$
At each fixed $0<p<1/2$ the first nonzero optimized correction is
$$
 S_p(k)=1+A(p)k^4+o_p(k^4),\qquad A(p)=12\int_0^\infty\frac{G_p(y)-1}{y^5}\,dy>0.
$$
At the critical exponent,
$$
 S_{1/2}(k)=1+12k^4\log(1/k)+A_* k^4+o(k^4),
$$

$$
 A_*=-9+12\int_0^1(G_{1/2}(y)-1)(y^{-5}+y^{-1})\,dy .
$$
These are expansions at the stated fixed powers, with no uniform claim in $p$.

**Corrected centering and the layer.** Use $k'=k\exp(-\lambda^2/4)$, the dilation corrected in 06V-XLIV, and denote $k'$ by $h$ in the proof. In the source chart of a core zoom, $R$ is stereographic radius, $y=hR$ is the target radius and $0\le y\le1$ is that core's balanced hemisphere. Write $f$ for its transported density divided by 3 and extended by zero. Its normalized mass is exactly one. On the hemisphere the pointwise expansion of 06V-XLIV, followed by the change from $k$ to $h$, gives
$$
 |f-1|\le C(h^2+y^2)^2.
$$
Indeed the uncorrected density is the Jacobian of the residual dilation plus $O(k^4(1+R^2)^2)$; removing that dilation preserves uniformly comparable radii and conformal factors. Its exact formula also gives $f(y/h,u)\to g(y,u)$ for each fixed $0<y\le1$. Explicitly the factor tends to $(1+y^2)^4m_1$, where with $r=2y/(1+y^2)$ the balanced density polynomial obeys $m_1=1-r^2+r^4(1+2u^2)/12$. Expanding gives the displayed $g$. The laws for the two hemispheres agree by reflection; no restriction to axial competing gauges is made.

**Near contribution using exact mass.** Put $D_p(t)=1+p(t-1)-t^p$. It lies between zero and $C_p(t-1)^2$ for $t\ge0$. Therefore the centered near contribution is $1-\int D_p(f)d\nu$, $d\nu=dv/V$. On $0<y<1$ its deficit divided by $h^4$ integrates $12y^3\langle D_p(f)\rangle/(h^2+y^2)^4$, bounded by $C_p y^3$ uniformly and converging pointwise. The exterior $f=0$ has relative volume $3h^4+o(h^4)$. The limiting deficit coefficient is consequently
$$
 3(1-p)+12\int_0^1 y^{-5}\langle D_p(g(y,u))\rangle\,dy .
$$
This use of exact mass is important: replacing $f$ immediately by the layer limit in its first-order Taylor term need not be justified.

**Opposite hemisphere.** Work in that hemisphere's own corrected chart with its normalized local density $f_-$. Its transition to the centered observation is the spherical inversion of scale $h^{-2}$, of round length factor $h^2(1+R^2)/(1+h^4R^2)$. Raising this to the power $4(1-p)$ for the moment gives the entire opposite contribution divided by $h^4$ as
$$
 12\int_0^1\frac{y^3\langle f_-^p\rangle}{(h^2+y^2)^{4p}(1+h^2 y^2)^{4(1-p)}}dy .
$$
For $p<1/2$ this is dominated by $C_p y^{3-8p}$ and tends to $12\int_0^1 y^{3-8p}G_p(y)dy$. Since $\langle g-1\rangle=y^8$, subtracting the preceding near deficit yields
$$
 12\int_0^1 y^{-5}(G_p(y)-1)dy+12\int_0^1 y^{3-8p}G_p(y)dy-3.
$$
The identity $g(y,u)=y^8 g(1/y,u)$ combines the integrals into $A(p)$. Near zero the averaged difference is $O_p(y^8)$ by Taylor expansion and $\langle u^2\rangle=1/4$, so the improper integral converges.

At $p=1/2$ the final factor $(1+h^2y^2)^{-2}$ can be replaced by one at cost $O(h^2\log(1/h))$ in the scaled contribution. Split $f_-^{1/2}=1+(f_-^{1/2}-1)$. The constant integrates against $y^3/(h^2+y^2)^2$ to $\log(1/h)-1/2+o(1)$. The remainder is dominated by $C y^3$, by $|\sqrt{f_-}-1|\le|f_--1|\le C(h^2+y^2)^2$, and contributes $\int_0^1 y^{-1}(G_{1/2}(y)-1)dy+o(1)$. Combining with the same near deficit gives $A_*$. Replacing $h$ by $k$ affects neither finite coefficient.

**Optimization does not change these coefficients.** At the corrected center the near density satisfies $\int|f-1|d\nu=O(k^4(1+\log(1/k)))$ by XLIV. For $t\ge0$ and $0<p<1$, $|t^p-1|\le |t-1|$. Let $d$ be the residual rapidity relative to the nearer corrected chart. By XLIII, any maximizing gauge has $d=o(1)$. After changing back to that chart, the moment gain on the near hemisphere over its centered value is
$$
 U_p(d)-1+O_p\big(d k^4(1+\log(1/k))\big):
$$
the comparison weight is the inverse conformal Jacobian to the power $1-p$, differs from one uniformly by $O_p(d)$, and its normalized integral is $U_{1-p}(d)=U_p(d)$. The entire far moment is $O_p(k^4(1+\log(1/k)))$ and changes by a relative $O_p(d)$ under the same deformation. Because $1-U_p(d)\ge c_p d^2$, maximizing gains at most $O_p(k^8(1+\log(1/k))^2)=o_p(k^4)$ over this center, as required. The displacement itself is at most $O_p(k^4(1+\log(1/k)))$. None of this identifies an exact finite-scale maximizing map.

**Strict positivity in the subcritical range.** Write $z=y^4$ and $m=(4u^2-1)/3\in[-1/3,1]$, of mean zero. By concavity in $m$, the graph of $\log(1+2mz+z^2)$ lies above its chord between the two endpoints. Hence
$$
 4\langle\log g\rangle\ge 3\log(1-2z/3+z^2)+2\log(1+z)>0\quad(z>0).
$$
The right side is zero at $z=0$, and its derivative has positive numerator $8z^2+8z/3$ over the positive product of the denominators. Jensen applied to the exponential gives $G_p(y)>1$ for all $p,y>0$. This is a strict positivity theorem for $A(p)$, not a continuation of the supercritical coefficient below one half.

Source: [balanced charge-two family, exact density and previous conformal profiles](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.21).


## Where the balanced charge-two fractional moment breaks axial symmetry

06V-XLVIII. Stefan Welsh, with OpenAI ChatGPT. 31 December 2026. Independently AI-audited research draft; not human peer reviewed.

Fix the balanced equal-scale family of 06V-XLIII–XLV, with $E=|F_\lambda|^2$ in the round chart and $\lambda^2=(q-1)(q+3)/4$. Let $y\in S^4\subset\mathbb R^5$, write $T$ for its real polar coordinate and $\rho^2=1-T^2$. In inverse boost coordinates $b$, modulo rotations the conformal moment is
$$
 I_p(b)=\int_{S^4} E^p (\sqrt{1+|b|^2}+b\cdot y)^{\gamma}\,dv,\qquad \gamma=4p-4 .
$$
This follows by changing variables in the integral of the pulled-back energy density to power $p$: the inverse length factor is the reciprocal of the displayed base, and its Jacobian enters to power $1-p$. Define $\mathbb E_p$ using the probability measure $E^p dv/\int E^p dv$. The original density is a function of $T^2$ and one squared transverse coordinate, so individual coordinate sign changes preserve it. Thus the gradient at zero vanishes and differentiating twice gives the diagonal normalized Hessian
$$
 \frac{D^2 I_p(0)}{I_p(0)}=\gamma[I+(\gamma-1)\mathbb E_p(yy^{\mathsf T})].
$$

**The full density and its weighted second moments.** On either hemisphere use $k=\lambda/2$, stereographic target radius $kR\le1$ and angular coordinate $u$ on $S^3$. Here $\rho=\lambda R/(1+k^2R^2)$. From the original balanced density (06V-XLII), up to a positive scalar depending only on $\lambda$,
$$
 E\ \propto\ \lambda^4 m_q\,[\lambda^2+\rho^2(1-(q-1)^2u^2/4)]^{-4}.
$$
The scalar stays bounded above and below. The smooth polynomial $m_q$ stays uniformly positive on the full closed hemisphere: $m_1=1-\rho^2+\rho^4(1+2u^2)/12\ge1/12$. The angular/radial volume factor is proportional to $k^4 R^3/(1+k^2R^2)^4$. Dividing out the common factors, the normalized integrand is comparable to $R^3(1+R^2)^{-4p}$. Its pointwise limit at $p\to1$, up to a constant, is $R^3/(1+R^2)^4$. For a fixed $p_0>3/4$, multiplication by $R^2(1+\log(1+R^2))$ is integrable uniformly on $p_0\le p\le1$. The logarithm covers a $p$ derivative: centering the covariance subtracts the constant $-4\log\lambda$ in $\log E$. Since $\rho^2/\lambda^2\le R^2$, dominated convergence in this rescaled coordinate gives, for $p\to1$ and $\lambda\to0$,
$$
 \mathbb E_p\rho^2=(2+o(1))\lambda^2,\qquad \mathbb E_p\rho^4=o(\lambda^2).
$$
The factor 2 is the ratio of radial beta integrals with numerators $R^5$ and $R^3$. For the second estimate the extra factor $\rho^2$ vanishes pointwise. Uniformly for $p_0\le p\le1$, both $\mathbb E_p\rho^2$ and $|\partial_p\mathbb E_p\rho^2|$ are $O(\lambda^2)$.

**The critical exponent.** Put $p=1-c\lambda^2$, with fixed $c>0$. The axial Hessian equals $8c(2c-1)\lambda^4+o(\lambda^4)$; each of its four transverse entries equals $-4c\lambda^2+o(\lambda^2)$. The axial bracket $1+(\gamma-1)\mathbb E_p T^2$ has derivative $4+O(\lambda^2)$ on $[p_0,1]$. Hence for small $\lambda$ it has a unique zero $p_*=1-\lambda^2/2+o(\lambda^2)$ there. Below but close to $p_*$ the balanced point is a saddle; above but below the conserved endpoint 1 it is a strict local maximum. These are statements modulo rotations.

**Limiting gain and the exact-root quartic.** Write $b=e_T\sinh s$ for a real-axis boost of rapidity $s$ and $Z=\log(\cosh s+T\sinh s)$. On each bounded $s$ interval reflection yields
$$
 \mathbb E_p Z=\tfrac12\mathbb E_p\log(1+\rho^2\sinh^2 s)
     =\lambda^2\sinh^2 s+o(\lambda^2),\qquad \mathbb E_p Z^2=s^2+o(1).
$$
These are also $C^4$ estimates in $s$: the remainder after the linear term of the first logarithm and its first four derivatives are bounded by a constant times $\rho^4$. The second follows from convergence of $T$ to a fair pair at $\pm1$ and bounded continuous derivatives, uniformly on compact intervals. The exponential remainder and its derivatives are $O(|\gamma|^3)$. Thus, uniformly on such intervals in $C^4$ and for $c$ in compact positive ranges,
$$
 \lambda^{-4}\left[\frac{I_{1-c\lambda^2}(e_T\sinh s)}{I_{1-c\lambda^2}(0)}-1\right]
 =4c(2c s^2-\sinh^2 s)+o(1).
$$
For $c\le1/2$ its limiting profile has a unique maximum at zero; for $c>1/2$ it has two maxima at the nonzero roots of $\sinh(2s)=4cs$, by strict increase of $\sinh(2s)/s$ for $s>0$. This does not exclude escaping boosts.

At the **exact finite-scale root** $p_*$, the coefficient of $s^4$ is $-(2/3)\lambda^4+o(\lambda^4)$; therefore the balanced chart is a strict local maximum despite its null axial Hessian. Indeed transverse derivatives vanish along the axis by reflection, and the transverse Hessian remains negative in a neighbourhood for fixed small $\lambda$. For such a fixed $\lambda$ the axial function is even and analytic in $s$ and smooth in $p$. Write its expansion $1+a(p)s^2+d(p)s^4+O(s^6)$. At $p_*$, $a=0$, $a'<0$ by the bracket derivative and $\gamma<0$, and $d<0$. The implicit equation for a nonzero critical point is $a+2d s^2+O(s^4)=0$. It gives exactly two nearby strict local maxima for $p$ just below $p_*$, and none off zero locally for $p$ just above it. The transverse Hessian and symmetry ensure there are no other nearby off-axis critical points. This is local symmetry breaking, not a global optimizer theorem at this scale, and does not construct a higher-charge phase matrix.

Source: [balanced charge-two family, exact density and previous conformal profiles](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.21).
