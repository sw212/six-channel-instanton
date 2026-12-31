# Reproducing the finite checks

Run these commands from the **repository root**. The reference environment was Linux x86-64, GCC 14.2.0, Python 3.12.16, NumPy 2.3.5, mpmath 1.3.0 and SymPy 1.14.0. Use Bash, awk, GNU core utilities and g++ with C++17 support. The numerical tests assume IEEE binary64 with the default round-to-nearest mode. Leave assertions enabled and avoid fast-math.

## Run

```bash
sha256sum --check SHA256SUMS
python3.12 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r verification/requirements.txt
bash verification/check.sh
python3 verification/conditioning.py
```

Both checks run offline. The shell script builds the C++ program in a temporary directory, checks the chart and visit totals, then runs the three Python checks. A successful run exits with status zero after printing both seed checks. The C++ summary appears **before** the Python checks. The summary alone is insufficient to establish a successful replay.

## What each program checks

| Source | Calculation | Manuscript |
| --- | --- | --- |
| [cover.cpp](cover.cpp) | Covers both anchor orders in all three normal charts in each of three parameter regions. Asserts exact dyadic subdivision. | Part I, §§1 and 5 |
| [coordcheck.py](coordcheck.py) | Tests the signs of the Bernstein coefficients of six coordinate mass inequalities using exact arithmetic. | Part I, §1 |
| [verify_transports.py](verify_transports.py) | Uses interval bounds for the three roots, transport Jacobians, Hessian changes and mass windows. Numerical preconditioners are checked in interval arithmetic. | Part I, §2 |
| [cap_seeds.py](cap_seeds.py) | Checks both retained fold seeds in exact algebraic arithmetic. | Part II, §2 |

The [reference log](verification.log) contains the output of the complete command. Each C++ pass line gives the chart number, status, total visits, mass exclusions, curvature exclusions, saddle acceptances and root-box inclusions. The audit line gives maximum depth and minimum subdivision radius. Some final printed decimals can vary by platform.

| Region | Visits | Accepted leaves |
| --- | ---: | ---: |
| Lower plateau | 221,606 | 110,806 |
| Transition | 1,327,080 | 663,543 |
| Upper plateau | 232,630 | 116,318 |
| Total | 1,781,316 | 890,667 |

Each of the 18 binary trees counts visits to internal nodes as well as leaves. The 94 root-box inclusions lie in three enclosures. They do not represent 94 distinct roots.

## Pointwise conditioning example (v0.1.2)

[conditioning.py](conditioning.py) constructs the six-by-six matrix in Part III over the fifth cyclotomic field. It checks the coordinate contact and the full spectrum using six independent exact eigenvectors. The squared condition number is $5/3$, the relative operator deviation is $1/3$, and the squared Frobenius deviation is 12. It uses only the Python standard library. [Reference output](conditioning.log). This is a calculation at one matrix, not an evaluation of the global BPST construction.

## Scope of verification

The scripts verify the finite calculations conditional on the mathematical reduction and the stated arithmetic assumptions. The reduction, rank estimates, smooth gluing, anti-self-duality, charge and minimality arguments are in the [paper](../paper/Six-Channel-Instanton-v0.1.2.pdf). The code does not perform formal proof checking.

## Rebuild the paper

Use pdfLaTeX with the packages listed in the [source](../paper/Six-Channel-Instanton-v0.1.2.tex). A full TeX Live installation is sufficient. The following commands build into a temporary directory and leave the distributed PDF untouched.

```bash
output=$(mktemp -d)
for pass in 1 2; do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$output" paper/Six-Channel-Instanton-v0.1.2.tex
done
printf 'Rebuilt paper in %s\n' "$output"
```

Headers, footers, references and bookmarks are included in the TeX source. Timestamps, PDF identifiers and TeX versions can change the binary output. The checksums refer to the distributed files.

## v0.1.4 five-column robustness companion

Run from the repository root with Python 3 and NumPy:
```bash
python3 verification/five_column_leakage.py
python3 verification/five_column_mesh.py
python3 verification/five_column_sharpening.py
```
Match `five-column-leakage-reference.log` , `five-column-mesh-reference.log` and `five-column-sharpening-reference.log`. These checks are finite local diagnostics; the analytical proof supplies global conclusions. The preceding verification entry points are unchanged.

## v0.1.5 gap-free reference residual

Run `python3 verification/five_column_gap_free.py` (NumPy). Compare `five-column-gap-free-reference.log`. These are local diagnostics, not a globally simulated nontrivial reference.

## v0.1.6 compression and derivative companions

Run `python3 verification/five_column_compression.py` and `python3 verification/phase_derivative_budget.py` (NumPy). Match the respective hyphenated reference logs. These finite checks do not certify the global topology of a numerical instanton.

## v0.1.7 incidence and two-bubble companions

Run `python3 verification/five_column_incidence.py` and `python3 verification/two_bubble_gradient.py` (NumPy, SymPy). Compare with corresponding reference logs. These finite diagnostics check the formulas and do not certify a higher-charge phase realization.

## v0.1.8 variable minimax and conformal peak companions

Run `python3 verification/variable_minimax.py` and `python3 verification/conformal_peak.py` (NumPy, SymPy). Compare with corresponding reference logs. No higher-charge phase realization is certified by finite diagnostics.

## v0.1.9 phase-only minimax attainment companion

Run `python3 verification/phase_attainment.py` and match the reference log. Finite checks do not constitute a higher-charge ASD realization.

## v0.1.10 phase-only row threshold companion

Run `python3 verification/phase_row_thresholds.py` and match the reference log. The result concerns comparison bundles, not a higher-charge ASD realization.

## v0.1.11 phase-only PSD contact criterion companion

Run `python3 verification/phase_psd_contacts.py` and match the reference log. The result concerns comparison bundles, not a higher-charge ASD realization.

## v0.1.12 phase-only index-one contact companion

Run `python3 verification/phase_index_one_contacts.py` and match the reference log. The result concerns comparison bundles, not a higher-charge ASD realization.

## v0.1.13 phase-only thin contact companion

Run `python3 verification/phase_thin_contact_obstruction.py` and match the reference log. The result concerns comparison bundles, not a higher-charge ASD realization.

## v0.1.14 phase-only surface contact companion

Run `python3 verification/phase_surface_contact_charge.py` and match the reference log. The result concerns comparison bundles, not a higher-charge ASD realization.

## v0.1.15 phase-only wild contact companion

Run `python3 verification/phase_wild_contact_charge.py` and match the reference log. The result concerns comparison bundles, not a higher-charge ASD realization.

## v0.1.16 phase-only Lipschitz contact patch companion

Run `python3 verification/phase_lipschitz_patch_charge.py` and match the reference log. The result concerns comparison bundles, not a higher-charge ASD realization.

## v0.1.17 charge-two peak and phase-contact companion

Run `python3 verification/charge_two_peak_and_phase_contact.py` and match the reference log. The conformal optimum is for the ASD connection; phase contact results concern comparison bundles, not a higher-charge phase realization.

## v0.1.18 charge-two curvature moments and migration companion

Run `python3 verification/charge_two_curvature_moments_and_migration.py` and match the reference log. The curvature results are for the established ASD connection, not a higher-charge phase realization.
Install the pinned packages in `verification/charge-two-curvature-moments-requirements.txt` for the numerical integral diagnostics.

## v0.1.19 charge-two critical moments and mixed boosts companion

Run `python3 verification/charge_two_critical_moments_and_mixed_boosts.py` and match the reference log. The curvature results are for the established ASD connection, not a higher-charge phase realization.
Install the pinned packages in `verification/charge-two-critical-moments-requirements.txt` for the numerical integral diagnostics.

## v0.1.20 charge-two merger sectors and fractional moments companion

Run `python3 verification/charge_two_merger_sectors_and_fractional_moments.py` and match the reference log. The curvature results are for the established ASD connection, not a higher-charge phase realization.
Install the pinned packages in `verification/charge-two-fractional-moments-requirements.txt` for the numerical integral diagnostics.

## v0.1.21 charge-two conformal fractional profiles companion

Run `python3 verification/charge_two_conformal_fractional_profiles.py` and match the reference log. The curvature results are for the established ASD connection, not a higher-charge phase realization.
Install the pinned packages in `verification/charge-two-conformal-profiles-requirements.txt` for the numerical integral diagnostics.

## v0.1.22 charge-two fractional criticality and symmetry breaking companion

Run `python3 verification/charge_two_fractional_criticality_and_symmetry.py` and match the reference log. The curvature results are for the established ASD connection, not a higher-charge phase realization.
Install the pinned packages in `verification/charge-two-criticality-requirements.txt` for the numerical integral diagnostics.

## v0.1.23 charge-two global fractional transition companion

Run `python3 verification/charge_two_global_fractional_transition.py` and match the reference log. The curvature results are for the established ASD connection, not a higher-charge phase realization.
Install the pinned packages in `verification/charge-two-global-fractional-requirements.txt` for the numerical integral diagnostics.

## v0.1.24 charge-two subpower escape and curvature cap companion

Run `python3 verification/charge_two_subpower_escape_and_curvature_cap.py` and match the reference log. The curvature results are for the established ASD connection, not a higher-charge phase realization.
Install the pinned packages in `verification/charge-two-global-fractional-requirements.txt` for the numerical integral diagnostics.

## v0.1.25 charge-two polynomial and inverse-log escape companion

Run `python3 verification/charge_two_polynomial_and_inverse_log_escape.py` and match the reference log. The curvature results are for the established ASD connection, not a higher-charge phase realization.
Install the pinned packages in `verification/charge-two-global-fractional-requirements.txt` for the numerical integral diagnostics.

## v0.1.26 charge-two hot and uniform fractional optimization companion

Run `python3 verification/charge_two_hot_and_uniform_fractional_optimization.py` and match the reference log. The curvature results are for the established ASD connection, not a higher-charge phase realization.
Install the pinned packages in `verification/charge-two-global-fractional-requirements.txt` for the numerical integral diagnostics.

## v0.1.27 charge-two entropy and finite-tilt optimization companion

Run `python3 verification/charge_two_entropy_and_finite_tilt_optimization.py` and match the reference log. The curvature results are for the established ASD connection, not a higher-charge phase realization.
Install the pinned packages in `verification/charge-two-global-fractional-requirements.txt` for the numerical integral diagnostics.

## v0.1.28 charge-two global localization and azimuth optimization companion

Run `python3 verification/charge_two_global_localization_and_azimuth_optimization.py` and match the reference log. The curvature results are for the established ASD connection, not a higher-charge phase realization.
Install the pinned packages in `verification/charge-two-global-fractional-requirements.txt` for the numerical integral diagnostics.

## v0.1.29 charge-two peak tradeoffs and hemisphere maxima companion

Run `python3 verification/charge_two_peak_tradeoffs_and_hemisphere_maxima.py` and match the reference log. The curvature results are for the established ASD connection, not a higher-charge phase realization.
Install the pinned packages in `verification/charge-two-global-fractional-requirements.txt` for the numerical integral diagnostics.

## v0.1.30 critical weak-hemisphere companion

Run `python3 verification/charge_two_critical_weak_hemisphere.py` and match the reference log. The exact algebraic result and numerical diagnostics concern the specified weak hemisphere of a given charge-two connection; they do not construct phase rows.
