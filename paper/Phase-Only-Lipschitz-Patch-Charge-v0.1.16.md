# Smooth comparison charge on prescribed Lipschitz graph contacts

**06V-XXXI.** In fixed complex axes on $S^4$, let the comparison form be $\operatorname{diag}(H,f,0,0,-N)$ with $H,N$ positive continuous and $f$ a prescribed smooth nonnegative function. If the zero set of $f$ contains a graph $n=u(w)$ over a two-dimensional open disk in smooth local coordinates $(w,n)\in\mathbb R^2\times\mathbb R^2$, with $u$ Lipschitz, then for each integer $d$ there is a smooth complex two-plane subbundle of the trivial five-plane, nonpositive for this same form, of second Chern number $d$.

The graph may have corners dense in the disk; other zeros of $f$ are allowed. The result for a specially adapted $f$ in [the rough contact example](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.15) did not imply the assertion for a prescribed $f$. This is not a characterization of all contact sets, nor an instanton construction. In particular it does not assume every bi-Lipschitz image has a graph subpatch.

**Separate smooth normal constraints.** Consider all subdisks on which $k$ smooth real functions vanish on the graph and have independent vertical differentials there. Choose the largest possible $k\in\{0,1,2\}$ and a subdisk attaining it. After shrinking, take those functions as coordinates $v\in\mathbb R^k$, completed by retaining $w$ and a fixed linear projection $z$ of the old $n$ onto $\mathbb R^{2-k}$. The inverse function theorem gives smooth coordinates. On this subdisk the graph now has $v=0$, $z=U(w)$, with $U$ Lipschitz.

For $k<2$, every smooth $h(w,z)$ vanishing on this graph in the slice $v=0$ has every pure $z$ derivative zero on the graph. In fact a nonzero first $z$ derivative at one point stays nonzero on a graph subdisk by continuity. Extending $h$ constantly in $v$ yields an additional independent vertical constraint on that subdisk, contradicting the original maximum. Apply the same first-derivative argument to each derivative already shown to vanish. The induction works on the same patch, since any counterexample would work on a smaller open subdisk. Taylor expansion on vertical segments now bounds $0\le f_0(w,z):=f(w,z,0)\le C_j|z-U(w)|^j$ for every $j$, uniformly on smaller compact coordinate windows.

On a smaller window $\sqrt f$ is locally Lipschitz. Indeed bounded second derivatives and nonnegativity give $|\partial_v f|\le C\sqrt f$: Taylor test on a short segment against the gradient, using bounded gradient if $f$ is bounded away from zero. Integrating the bound for $\sqrt{f+\epsilon}$ and taking $\epsilon\downarrow0$ proves the assertion in the needed vertical directions. In particular
$$
f(w,z,v)\le C(f_0(w,z)+|v|^2).
$$
If $k=2$ this already supplies a smooth normal $v$ of local degree one with $f\le C|v|^2$, and the next step is unnecessary.

**A smooth field with a prescribed winding and sufficient amplitude.** Write $R=z-U(w)$, and $e=R/|R|$ off the graph in the slice. On smaller interior windows, distance $s$ to the graph satisfies $s\le|R|\le C s$: the second inequality follows by testing a nearest point and using Lipschitz continuity. Extend $U$ Lipschitz beyond the base subdisk if necessary to work with a closed graph; only the interior estimates are used. Extend $f_0$ smoothly and nonnegatively with a cutoff that equals one near the chosen window.

Decompose the complement by Whitney cubes. Subdivide each into a fixed large dyadic number of pieces per coordinate so that, for each slightly enlarged piece $Q^*$ with center $y_Q$, the variation of $R$ over $Q^*$ is at most $|R(y_Q)|/8$. This follows because $R$ is Lipschitz and the unsubdivided cube diameter is comparable to distance from the graph. The unit vectors then obey $e(y_Q)\cdot e(y)\ge3/4$ on $Q^*$. A smooth partition $\psi_Q$ subordinate to these enlargements has bounded overlap and derivative bounds $|D^j\psi_Q|\le C_j s^{-j}$. For example normalize rescaled nonnegative bumps that are one on each closed piece and supported in its enlargement; intersecting enlarged pieces have comparable side lengths. The fixed subdivision factor enters only the constants.

Define, with $b=0$ on the graph,
$$
a_Q=\sup_{Q^*}\sqrt{f_0}+\exp[-1/s(y_Q)],\qquad
b(y)=\sum_Q \psi_Q(y)a_Q e(y_Q).
$$
All amplitudes are strictly positive. Near the interior patch they are $O_M(s^M)$ for every $M$, since Taylor flatness holds uniformly on a larger compact window. Thus off the graph $|D^j b|\le C_{M,j}s^M$ for every $M,j$. Extension by zero is smooth and flat: for a graph point $y_0$, use $s(y)\le |y-y_0|$ to get vanishing difference quotients, inductively for each extended derivative. Yet
$$
 b\cdot e\ge \tfrac34\sum_Q\psi_Q a_Q\ge\tfrac34\sqrt{f_0},
 \qquad b\cdot e>0\quad(R\ne0).
$$
These estimates apply to both a real sign ($k=1$) and a two-coordinate normal ($k=0$). Set $\beta=(b,v)\in\mathbb R^2$, skipping $b$ when $k=2$. Then $f\le C'|\beta|^2$ and $\beta$ vanishes exactly on the graph in this window. The segment homotopy from $b$ to $R$ never vanishes off the slice graph, by the strict dot product. In particular $(w,\beta)$ has local degree of absolute value one at the preimage of $(0,0)$: the homotopic map $(w,z-U(w),v)$ is a homeomorphic shear of degree one in the chosen coordinate ordering. No derivative of $u$ is taken in this computation.

**Implant the comparison generator.** Use the smooth pullback construction of [the surface contact companion](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.14), with radial collapse
$$T(q)=(q\sin\chi(|q|)/|q|,\cos\chi(|q|)),$$
positively linear angle near zero and constant south pole for $|q|\ge1$. In a small cylinder take $q=(w/r,\beta/\delta)$. Choose $r$ so the graph over $|w|\le r$ lies strictly inside the normal boundary; there $|\beta|$ has a positive minimum on that boundary. Small $\delta$ makes $T(q)$ constant on an outer collar, allowing a smooth extension to all of $S^4$. Its unique north preimage has local degree of absolute value one by the homotopy above. On the upper cap the collapse has second coordinate $|z'|\ge c|\beta|/\delta$ with a fixed $c>0$. The signed multiplicity maps of [the sphere generator](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.12) preserve hemispheres and do not decrease $|z'|$. The strong positive axis is absent from the generator. On the upper cap the weak positive component has magnitude at most one and the negative component compensates with coefficient at least $|z'|$ on the same frame vector; shrinking $\delta$ gives $f\le(\inf N)|z'|^2$. On the lower cap the weak positive axis is absent. The resulting comparison planes are smooth and have any prescribed signed charge by degree multiplication (take the constant null plane for zero).

**Verification and scope.** The finite tests check directional compensation, winding and changes of normal coordinates; the proof, not the examples, covers noncomputable graph data and all derivative orders. Only the comparison plane, not the degree homotopy, must be smooth. AI-audited working result, not human peer reviewed.
