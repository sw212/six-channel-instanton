# Six channels realize the charge-one instanton

**Stefan Welsh · Research collection v0.1.31 · 2 January 2027**

[Read the paper](paper/Six-Channel-Instanton-v0.1.2.pdf) · [LaTeX source](paper/Six-Channel-Instanton-v0.1.2.tex) · [Check the computations](verification/README.md) · [Citation](CITATION.cff)

What is the smallest square matrix of phases whose two-dimensional kernel carries the charge-one SU(2) anti-self-dual instanton on the four-sphere?

**The proposed answer is six.** This draft presents a computer-assisted existence proof and a lower bound. Independent human review is pending. Corrections and attempts to falsify the argument are welcome.

## The precise claim

There exists a smooth matrix field $C:S^4\to M_6(\mathbb C)$ such that

```math
|C_{ij}(q)|=1,\qquad
\mathrm{rank}_{\mathbb C} C(q)=4,\qquad
\inf_{q\in S^4} \sigma_4(C(q))>0.
```

For $K=\ker C$, the orthogonal projection connection $P_K d$ is gauge-equivalent to the charge-one BPST connection. The revised lower-bound argument excludes every continuous **rectangular** $M\times N$ unit-modulus matrix with $N\leq5$, rank $N-2$, and nonzero $c_2(K)$, irrespective of the connection. In addition $M\geq N$ is necessary even without the unit-modulus constraint. Thus $6\times6$ is minimal in both dimensions.

## Revision v0.1.31: the Fourier conditioning contact

[Companion PDF](paper/Fourier-Conditioning-Contact-v0.1.31.pdf) · [LaTeX](paper/Fourier-Conditioning-Contact-v0.1.31.tex) · [Markdown](paper/Fourier-Conditioning-Contact-v0.1.31.md) · [Checks](verification/fourier_conditioning_contact/README.md).

The canonical six-by-six Fourier pointwise equality orbit cannot be a locally optimally conditioned BPST contact: its kernel-coordinate derivative has real rank at most two, and saturation forces real-skew curvature. The explicit local positive directional squared-condition slope is quantified. This does not classify the full equality locus, settle global attainment, or change the prior charge-one existence proof. Earlier immutable manuscripts unchanged.

## Revision v0.1.30: the critical weak-hemisphere boost

[Companion PDF](paper/Charge-Two-Critical-Weak-Hemisphere-v0.1.30.pdf) · [LaTeX](paper/Charge-Two-Critical-Weak-Hemisphere-v0.1.30.tex) · [Markdown](paper/Charge-Two-Critical-Weak-Hemisphere-v0.1.30.md) · [Checks](verification/charge_two_critical_weak_hemisphere.py).

The prescribed balanced charge-two family has a critical weak-hemisphere boost: the weak-pole core competes with the old equator, including exact axial crossing and higher-order tilted selection. This is not a global peak transition or higher-charge phase realization. Earlier manuscripts unchanged.

## Revision v0.1.29: peak tradeoffs and hemisphere maxima
           
[Companion PDF](paper/Charge-Two-Peak-Tradeoffs-and-Hemisphere-Maxima-v0.1.29.pdf) · [LaTeX](paper/Charge-Two-Peak-Tradeoffs-and-Hemisphere-Maxima-v0.1.29.tex) · [Markdown](paper/Charge-Two-Peak-Tradeoffs-and-Hemisphere-Maxima-v0.1.29.md) · [Checks](verification/charge_two_peak_tradeoffs_and_hemisphere_maxima.py).

Direct and retuned peak splitting, equal-moment peak tradeoffs and sharp limiting tangent budgets, and the two hemisphere maxima in the stated polynomial regime. These are properties of the known ASD connection, not a higher-charge phase realization. Earlier manuscripts unchanged.

## Revision v0.1.28: global localization and azimuth optimization
           
[Companion PDF](paper/Charge-Two-Global-Localization-and-Azimuth-Optimization-v0.1.28.pdf) · [LaTeX](paper/Charge-Two-Global-Localization-and-Azimuth-Optimization-v0.1.28.tex) · [Markdown](paper/Charge-Two-Global-Localization-and-Azimuth-Optimization-v0.1.28.md) · [Checks](verification/charge_two_global_localization_and_azimuth_optimization.py).

Global near-optimal conformal boost localization, all inverse-rapidity orders of the finite-tilt law, and azimuth ordering and splitting in the stated regimes. These are properties of the known ASD connection, not a higher-charge phase realization. Earlier manuscripts unchanged.

## Revision v0.1.27: entropy and finite-tilt optimization
           
[Companion PDF](paper/Charge-Two-Entropy-and-Finite-Tilt-Optimization-v0.1.27.pdf) · [LaTeX](paper/Charge-Two-Entropy-and-Finite-Tilt-Optimization-v0.1.27.tex) · [Markdown](paper/Charge-Two-Entropy-and-Finite-Tilt-Optimization-v0.1.27.md) · [Checks](verification/charge_two_entropy_and_finite_tilt_optimization.py).

Uniform optimization through the normalized entropy endpoint and finite-angle regret with bounded rapidity retuning. These are properties of the known ASD connection, not a higher-charge phase realization. Earlier manuscripts unchanged.

## Revision v0.1.26: hot and uniform fractional optimization
           
[Companion PDF](paper/Charge-Two-Hot-and-Uniform-Fractional-Optimization-v0.1.26.pdf) · [LaTeX](paper/Charge-Two-Hot-and-Uniform-Fractional-Optimization-v0.1.26.tex) · [Markdown](paper/Charge-Two-Hot-and-Uniform-Fractional-Optimization-v0.1.26.md) · [Checks](verification/charge_two_hot_and_uniform_fractional_optimization.py).

Hot detuning, fixed-power optimizer location and uniform compact-power scalar reduction, with separate conditioning estimates. These are properties of the known ASD connection, not a higher-charge phase realization. Earlier manuscripts unchanged.

## Revision v0.1.25: polynomial and inverse-log escape
           
[Companion PDF](paper/Charge-Two-Polynomial-and-Inverse-Log-Escape-v0.1.25.pdf) · [LaTeX](paper/Charge-Two-Polynomial-and-Inverse-Log-Escape-v0.1.25.tex) · [Markdown](paper/Charge-Two-Polynomial-and-Inverse-Log-Escape-v0.1.25.md) · [Checks](verification/charge_two_polynomial_and_inverse_log_escape.py).

Polynomial detuning and inverse-logarithmic detuning for the optimized charge-two fractional-moment functional, with rigorous axial localization and distinct accuracy regimes. These are properties of the known ASD connection, not a higher-charge phase realization. Earlier manuscripts unchanged.

## Revision v0.1.24: subpower escape and curvature cap
           
[Companion PDF](paper/Charge-Two-Subpower-Escape-and-Curvature-Cap-v0.1.24.pdf) · [LaTeX](paper/Charge-Two-Subpower-Escape-and-Curvature-Cap-v0.1.24.tex) · [Markdown](paper/Charge-Two-Subpower-Escape-and-Curvature-Cap-v0.1.24.md) · [Checks](verification/charge_two_subpower_escape_and_curvature_cap.py).

Subpower supercritical axial escape with an additive fourth-order estimate, and the constrained leading fractional-moment optimum under a peak-energy-density cap. These are properties of the known ASD connection, not a higher-charge phase realization. Earlier manuscripts unchanged.

## Revision v0.1.23: global fractional transition
           
[Companion PDF](paper/Charge-Two-Global-Fractional-Transition-v0.1.23.pdf) · [LaTeX](paper/Charge-Two-Global-Fractional-Transition-v0.1.23.tex) · [Markdown](paper/Charge-Two-Global-Fractional-Transition-v0.1.23.md) · [Checks](verification/charge_two_global_fractional_transition.py).

Uniform optimized moving half-power moment profile, global axial symmetry breaking near p=1, and the finite-core logarithmic correction to the balanced threshold. These are properties of the known ASD connection, not a higher-charge phase realization. Earlier manuscripts unchanged.

## Revision v0.1.22: fractional criticality and symmetry breaking
           
[Companion PDF](paper/Charge-Two-Fractional-Criticality-and-Symmetry-v0.1.22.pdf) · [LaTeX](paper/Charge-Two-Fractional-Criticality-and-Symmetry-v0.1.22.tex) · [Markdown](paper/Charge-Two-Fractional-Criticality-and-Symmetry-v0.1.22.md) · [Checks](verification/charge_two_fractional_criticality_and_symmetry.py).

Optimized half- and subcritical fractional curvature moments, and the finer local axial symmetry-breaking threshold near p=1. These are properties of the known ASD connection, not a higher-charge phase realization. Earlier manuscripts unchanged.

## Revision v0.1.21: conformal fractional profiles
           
[Companion PDF](paper/Charge-Two-Conformal-Fractional-Profiles-v0.1.21.pdf) · [LaTeX](paper/Charge-Two-Conformal-Fractional-Profiles-v0.1.21.tex) · [Markdown](paper/Charge-Two-Conformal-Fractional-Profiles-v0.1.21.md) · [Checks](verification/charge_two_conformal_fractional_profiles.py).

Uniform all-gauge fractional curvature moment profiles, sharp optimized finite-scale correction for fixed 1/2<p<1, and crossover near p=1. These are properties of the known ASD connection, not a higher-charge phase realization. Earlier manuscripts unchanged.

## Revision v0.1.20: merger sectors and fractional moments
           
[Companion PDF](paper/Charge-Two-Merger-Sectors-and-Fractional-Moments-v0.1.20.pdf) · [LaTeX](paper/Charge-Two-Merger-Sectors-and-Fractional-Moments-v0.1.20.tex) · [Markdown](paper/Charge-Two-Merger-Sectors-and-Fractional-Moments-v0.1.20.md) · [Checks](verification/charge_two_merger_sectors_and_fractional_moments.py).

Exact angular aperture of attainable merged maxima, and sharp fixed-subunit-power conformal moment asymptotics with density rigidity. These are properties of the known ASD connection, not a higher-charge phase realization. Earlier manuscripts unchanged.

## Revision v0.1.19: critical moments and mixed boosts
           
[Companion PDF](paper/Charge-Two-Critical-Moments-and-Mixed-Boosts-v0.1.19.pdf) · [LaTeX](paper/Charge-Two-Critical-Moments-and-Mixed-Boosts-v0.1.19.tex) · [Markdown](paper/Charge-Two-Critical-Moments-and-Mixed-Boosts-v0.1.19.md) · [Checks](verification/charge_two_critical_moments_and_mixed_boosts.py).

Uniform critical moment crossover and general mixed-direction peak geometry in balanced target coordinates. These are properties of the known ASD connection, not a higher-charge phase realization. Earlier manuscripts unchanged.

## Revision v0.1.18: curvature moments and directional peak migration
           
[Companion PDF](paper/Charge-Two-Curvature-Moments-and-Peak-Migration-v0.1.18.pdf) · [LaTeX](paper/Charge-Two-Curvature-Moments-and-Peak-Migration-v0.1.18.tex) · [Markdown](paper/Charge-Two-Curvature-Moments-and-Peak-Migration-v0.1.18.md) · [Checks](verification/charge_two_curvature_moments_and_migration.py).

Exact charge-two curvature moment crossover and bubbling integrability threshold; axial peak merger and transverse nonmerger in balanced target coordinates. These are properties of the known ASD connection, not a higher-charge phase realization. Earlier manuscripts unchanged.

## Revision v0.1.17: exact charge-two conformal peak and phase-contact regularity
           
[Companion PDF](paper/Charge-Two-Peak-and-Phase-Contact-Regularity-v0.1.17.pdf) · [LaTeX](paper/Charge-Two-Peak-and-Phase-Contact-Regularity-v0.1.17.tex) · [Markdown](paper/Charge-Two-Peak-and-Phase-Contact-Regularity-v0.1.17.md) · [Checks](verification/charge_two_peak_and_phase_contact.py).

The exact finite-scale charge-two conformal energy-density peak and optimal gauge are determined; independent comparison-bundle contact-regularity results concern phase-only observations. The contact comparison-bundle results are not higher-charge ASD constructions. Earlier manuscripts unchanged.

## Revision v0.1.16: smooth comparison charge on prescribed Lipschitz contact patches
           
[Companion PDF](paper/Phase-Only-Lipschitz-Patch-Charge-v0.1.16.pdf) · [LaTeX](paper/Phase-Only-Lipschitz-Patch-Charge-v0.1.16.tex) · [Markdown](paper/Phase-Only-Lipschitz-Patch-Charge-v0.1.16.md) · [Checks](verification/phase_lipschitz_patch_charge.py).

Every smooth nonnegative weak eigenvalue vanishing on a Lipschitz graph patch permits smooth comparison planes of every signed charge, in the fixed-axis model. This is a comparison-bundle result, not an ASD construction. Earlier manuscripts unchanged.

## Revision v0.1.15: wild contact dimension and rough contact charge
           
[Companion PDF](paper/Phase-Only-Wild-Contact-Charge-v0.1.15.pdf) · [LaTeX](paper/Phase-Only-Wild-Contact-Charge-v0.1.15.tex) · [Markdown](paper/Phase-Only-Wild-Contact-Charge-v0.1.15.md) · [Checks](verification/phase_wild_contact_charge.py).

Compact contacts of covering dimension at most one cannot carry nonzero comparison charge; an actual smooth phase observation with a rough contact disk realizes every signed comparison charge. This is a comparison-bundle result, not an ASD construction. Earlier manuscripts unchanged.

## Revision v0.1.14: surface contact charge and regularity
           
[Companion PDF](paper/Phase-Only-Surface-Contact-Charge-v0.1.14.pdf) · [LaTeX](paper/Phase-Only-Surface-Contact-Charge-v0.1.14.tex) · [Markdown](paper/Phase-Only-Surface-Contact-Charge-v0.1.14.md) · [Checks](verification/phase_surface_contact_charge.py).

A signed local charge formula and a surface-patch regularity criterion identify when nonzero comparison charges can occur for fixed-axis phase fields with smooth oriented surface contact. This is a comparison-bundle result, not an ASD construction. Earlier manuscripts unchanged.

## Revision v0.1.13: thin contact obstruction
           
[Companion PDF](paper/Phase-Only-Thin-Contact-Obstruction-v0.1.13.pdf) · [LaTeX](paper/Phase-Only-Thin-Contact-Obstruction-v0.1.13.tex) · [Markdown](paper/Phase-Only-Thin-Contact-Obstruction-v0.1.13.md) · [Checks](verification/phase_thin_contact_obstruction.py).

For a fixed-axis index-one signature, a contact set contained in finitely many closed smooth embedded submanifolds of dimension at most one forces every continuous optimal comparison bundle to have zero second Chern class. The two-sphere construction of v0.1.12 attains every charge in this model. This is a comparison-bundle result, not an ASD construction. Earlier manuscripts unchanged.

## Revision v0.1.12: index-one two-sphere contacts
           
[Companion PDF](paper/Phase-Only-Index-One-Contacts-v0.1.12.pdf) · [LaTeX](paper/Phase-Only-Index-One-Contacts-v0.1.12.tex) · [Markdown](paper/Phase-Only-Index-One-Contacts-v0.1.12.md) · [Checks](verification/phase_index_one_contacts.py).

An explicit smooth phase Gram with one strictly negative direction relative to the optimal threshold permits every signed comparison charge even though its equal-threshold contact set is a two-sphere with empty interior. The positive-semidefinite contact criterion does not extend to the indefinite case in general. This is a comparison-bundle result, not an ASD construction. Earlier manuscripts unchanged.

## Revision v0.1.11: positive-semidefinite contact criterion
           
[Companion PDF](paper/Phase-Only-PSD-Contacts-v0.1.11.pdf) · [LaTeX](paper/Phase-Only-PSD-Contacts-v0.1.11.tex) · [Markdown](paper/Phase-Only-PSD-Contacts-v0.1.11.md) · [Checks](verification/phase_psd_contacts.py).

For the five-column charged comparison problem under a continuous extremal flag and no strictly slack Gram direction, a non-bottom charge attains the minimax optimum if and only if the contact set has nonempty interior. Every nonempty closed contact set occurs in a smooth full-rank square phase construction. No indefinite or ASD classification is claimed. Earlier manuscripts unchanged.

## Revision v0.1.10: sharp phase-only row thresholds
           
[Companion PDF](paper/Phase-Only-Row-Thresholds-v0.1.10.pdf) · [LaTeX](paper/Phase-Only-Row-Thresholds-v0.1.10.tex) · [Markdown](paper/Phase-Only-Row-Thresholds-v0.1.10.md) · [Checks](verification/phase_row_thresholds.py).

For the charged five-column residual problem under the extremal-flag hypothesis, the minimum row counts for nonattainment are four at positive equal thresholds, two at zero, and five under full column rank. These are exact examples and lower bounds; not a new ASD realization. Earlier manuscripts unchanged.

## Revision v0.1.9: phase-only minimax attainment

[Companion PDF](paper/Phase-Only-Minimax-Attainment-v0.1.9.pdf) · [LaTeX](paper/Phase-Only-Minimax-Attainment-v0.1.9.tex) · [Markdown](paper/Phase-Only-Minimax-Attainment-v0.1.9.md) · [Checks](verification/phase_attainment.py).

The variable five-column residual minimax has attainment away from equality of the two thresholds. An explicit rectangular unit-entry phase matrix gives nonattainment at equality for nonzero reference charge. This is a residual theorem, not a new ASD or small-row phase construction. Earlier manuscripts unchanged.

## Revision v0.1.8: variable residual minimax and conformal peak

[Companion PDF](paper/Variable-Minimax-and-Conformal-Peak-v0.1.8.pdf) · [LaTeX](paper/Variable-Minimax-and-Conformal-Peak-v0.1.8.tex) · [Markdown](paper/Variable-Minimax-and-Conformal-Peak-v0.1.8.md) · [Minimax checks](verification/variable_minimax.py) · [Conformal checks](verification/conformal_peak.py).

Part I determines the variable five-column residual infimum under a continuous extreme spectral flag, with explicit attainment and nonattainment examples. Part II shows that optimizing over arbitrary ambient conformal parametrizations cannot remove the leading two-core ASD curvature blowup; it gives exact asymptotic peak information and a one-dimensional strictly convex boost minimization. Conditional on phase realization, the gradient/gap bound persists. No higher-charge phase construction. Earlier manuscripts are unchanged.

## Revision v0.1.7: charged-plane incidence and two-bubble phase gradients

[Companion PDF](paper/Five-Column-Incidence-and-Two-Bubble-Gradient-v0.1.7.pdf) · [LaTeX](paper/Five-Column-Incidence-and-Two-Bubble-Gradient-v0.1.7.tex) · [Markdown](paper/Five-Column-Incidence-and-Two-Bubble-Gradient-v0.1.7.md) · [Incidence checks](verification/five_column_incidence.py) · [Core checks](verification/two_bubble_gradient.py).

Part I determines the exact constant five-column residual minimax for every nonzero reference charge, and gives the signed charged-plane contact count and a spectral-cutoff criterion. Part II gives conditional separate energy and gradient budgets at both fixed charge-two 't Hooft cores if the actual ASD connection is realized by phase matrices: at each centre, ℓ L/g ≥ √2 √(1+ℓ²/4). These are not a higher-charge phase construction. All earlier manuscripts and the charge-one theorem are unchanged.

## Revision v0.1.6: two-vector compression and gauge-invariant derivative budgets

[Companion PDF](paper/Five-Column-Compression-and-Plaquette-Budget-v0.1.6.pdf) · [LaTeX](paper/Five-Column-Compression-and-Plaquette-Budget-v0.1.6.tex) · [Markdown](paper/Five-Column-Compression-and-Plaquette-Budget-v0.1.6.md) · [Compression checks](verification/five_column_compression.py) · [Derivative and plaquette checks](verification/phase_derivative_budget.py).

Part I strengthens the gap-free residual exclusion via exact two-vector row-average compression. Part II bounds the topological charge by a gauge-invariant centered four-volume of phase gradients divided by the singular gap to the fourth power. In particular |k| ≤ 4 sup(L°/g)^4. The fourth-root growth order is attainable topologically via smooth degree pullbacks, not asserted for higher-charge ASD connections. Neither part claims a globally sharp constant, and column rephasing need not preserve the induced connection. Independent AI audits and numerical diagnostics passed; earlier manuscripts unchanged.

## Revision v0.1.5: gap-free reference residual obstruction

[Companion PDF](paper/Gap-Free-Five-Column-Rejection-v0.1.5.pdf) · [LaTeX](paper/Gap-Free-Five-Column-Rejection-v0.1.5.tex) · [Markdown](paper/Gap-Free-Five-Column-Rejection-v0.1.5.md) · [Verification](verification/five_column_gap_free.py).

For any continuous rank-two reference projector Q with nonzero second Chern class, not necessarily a singular subspace, the residual sup ||CQ|| obeys the five-column leakage lower bound without a singular-gap assumption. An improved rank-one comparator strengthens the bound further: writing m=inf σ₃, the residual is at least m²/√(20(M−1)(M−2m²/5)+m⁴/5). Local certified mesh rejection uses the sum of squared nonleading singular values, even when a global spectral gap is absent. This is a sufficient rejection criterion, not a feasibility certificate or global sharpness claim. Independent AI audit and local diagnostics passed. Earlier charge-one and companion manuscripts unchanged.

## Revision v0.1.4: quantitative five-column robustness

[Companion PDF](paper/Five-Column-Phase-Robustness-v0.1.4.pdf) · [LaTeX](paper/Five-Column-Phase-Robustness-v0.1.4.tex) · [Markdown](paper/Five-Column-Phase-Robustness-v0.1.4.md) · [Leakage checks](verification/five_column_leakage.py) · [Mesh checks](verification/five_column_mesh.py).

For continuous unit-phase matrices with five columns, M≥3 rows and a globally gapped bottom-two right singular bundle with nonzero second Chern class, putting m = inf σ₃, the supremum of σ₄ is bounded below by m²/√(20M(M−1)+m⁴/5), hence by 3m²/(√185 M). In the small-leakage regime there must be at least three distinct near-rank-one contact points. [Sharpening checks](verification/five_column_sharpening.py). A finite-mesh criterion certifies the bundle class via residuals against a specified nontrivial reference projector and verified covering, Lipschitz and sample-error margins, without numerical Chern integration.

The companion is an independently AI-audited analytical extension of minimality. The numerical checks are local diagnostics, not global fits. No global sharpness or higher-charge six-channel construction is claimed. Existing manuscripts and their certificates are unchanged.

## Revision v0.1.3: higher-charge companion

[Curvature rank and conformal moduli of charge-two instantons (PDF)](paper/Charge-Two-Instanton-Geometry-v0.1.3.pdf) · [LaTeX](paper/Charge-Two-Instanton-Geometry-v0.1.3.tex) · [Markdown](paper/Charge-Two-Instanton-Geometry-v0.1.3.md) · [Finite checks](verification/charge_two.py) · [Reference output](verification/charge-two-reference.log).

The companion develops the topological six-channel width bound at all nonzero charges, ASD pullback rigidity and concentrating almost-ASD sequences. It gives a curvature-rank obstruction and, for every smooth charge-two SU(2) ASD instanton on the round sphere, an exact rank-one sphere, excess Euler bundle, restricted holonomy and a gauge-conformal label using Witten's two-vortex reduction. The unframed ambient class is determined by the restriction's invariant $r$; the normalized vortex pair is $\pm a$ with $a^2/(1+a^4)=2r/(3-4r^2)$.

These are connection-level tests, **not an exact six-channel realization for charge two**. The charge-one v0.1.2 manuscript and its original verification remain unchanged. The new companion's independent finite checks are reproduced with `python3 verification/charge_two.py` (NumPy and SymPy). The global arguments rely on the cited classical results and analytic proofs; independent human peer review is pending.

## Revision v0.1.2: a lower bound on worst-point conditioning

For any continuous unit-modulus matrix field in the preceding class, put $r=N-2$ and omit the two kernel directions when forming the condition number. Somewhere on the sphere,

```math
\frac{\sigma_1(C)}{\sigma_r(C)} \geq \sqrt{\frac{N-1}{N-3}}.
```

For six columns this is $\sqrt{5/3}$. A projected coordinate section of the kernel must vanish somewhere; there the corresponding bright coordinate has Rayleigh quotient $M$. The other bright eigenvalues must account for the remaining trace. Part III gives the resulting operator and Frobenius norm bounds and a six-by-six Fourier example attaining all three pointwise. Whether a **global charge-one family** attains the bound remains open. [Exact arithmetic check](verification/conditioning.py) · [Reference output](verification/conditioning.log).

## Revision v0.1.1

Part III strengthens the original minimality argument using a purely topological Euler-class obstruction. It also proves that tight phase rows are impossible at any size when the kernel has nonzero second Chern class, and clarifies the moving horizontal isometry $V=DFU$ that preserves the actual BPST connection. The existence construction and all original verification code are unchanged. The stronger lower-bound argument was supplied by Stefan Welsh for review in a subsequent discussion.

The original [immutable v0.1.0 release](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.0) remains intact. The revised manuscript accompanies the [v0.1.1 release](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.1). See [revision history](CHANGELOG.md).

## What to check

The calculation starts with two Fourier vectors and four nearby phase rows. A moving isometry preserves the Hopf connection. After local modifications, six points remain where the exterior construction loses rank.

The key step replaces each of these points with three simple coordinate zeros of indices $+1,-1,+1$. Two labelled rows can change their relative branch while satisfying the same scalar control equation. The rank estimate must hold even where these rows agree.

| Question | Where to look |
| --- | --- |
| Do the parameter regions cover every exterior case? | Part I, §§1–3 and the interval checks |
| Can the saddle changes preserve the original labels? | Part I, §4 |
| Does rank persist through coincident phase samples and branch changes? | Part II, §§4–6 |
| Do all six local changes give one smooth horizontal embedding? | Part II, §7 |
| Is the induced connection correct? | Part II, §8 and Part III |
| Is six minimal without any connection hypothesis, and why must the rows be non-tight? | Part III |

The construction allows choices of small parameters and smooth cutoffs. The positive singular-value bound depends on those choices. The universal bound above does not give the actual condition number of the constructed family. No pointwise evaluator of the full smooth family is supplied.

## Reproduce the finite checks

From the repository root on Linux, with Python 3.12, a C++17 compiler and the dependencies in the [verification instructions](verification/README.md), run

```bash
bash verification/check.sh
python3 verification/conditioning.py
```

The reference run covers 18 charts, with 1,781,316 box visits and 890,667 accepted leaves. The code also checks six coordinate mass inequalities, three singularity transports and two algebraic fold seeds. [Reference output](verification/verification.log) is included. The global smoothness, rank and connection arguments require separate mathematical review.

## Contributions and status

Stefan Welsh specified the question, directed the investigation and set the verification criteria. OpenAI ChatGPT and Codex agents developed the proposed construction and arguments, wrote and ran the verification code, and drafted the manuscript. The internal checks included separate AI-agent reviews. This draft has not undergone independent human peer review.

To report a gap, please identify the version, section and equation or code line, and include a counterexample or reproduction steps if available.

## Citation

Welsh, Stefan. *Six channels realize the charge-one instanton*. Research draft v0.1.2, 29 December 2026. Cite the higher-charge companion separately: Welsh, Stefan. *Curvature rank and conformal moduli of charge-two instantons*. Research draft v0.1.3, 30 December 2026. [Immutable release](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.3). For the conditioning bound cite [v0.1.2](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.2); the topological minimality proof first appeared in [v0.1.1](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.1). For the robustness companion cite Welsh, Stefan. *Quantitative robustness of the five-column phase obstruction*. Research draft v0.1.4, 30 December 2026. [Immutable release](https://github.com/sw212/six-channel-instanton/releases/tag/v0.1.4). For the initial public proof and immutable verification archive, cite [v0.1.0](https://github.com/sw212/six-channel-instanton/tree/v0.1.0).
