# Codex Round 52 Report

Round 52 implements the corrected pointwise interpretation of `M*DIplus(dq)`
and adds a default-off Newton/GMRES preconditioner candidate family.

## Modified Files

- `src/config/BE2_default_options.m`
- `src/solver/BE2_make_periodic_solver_options.m`
- `src/jvp/BE2_jvp_residual_Q_second_order_periodic.m`
- `src/jvp/BE2_build_pointwise_tensor_blocks_expanded_periodic.m`

## New Files

- `src/jvp/BE2_apply_pointwise_M_block_periodic.m`
- `src/jvp/BE2_apply_pointwise_B_block_periodic.m`
- `src/jvp/BE2_apply_pointwise_tensor_operator_periodic.m`
- `src/jvp/BE2_jvp_M_DIplus_pointwise_audit.m`
- `src/jvp/BE2_jvp_expanded_tensor_block_round52_audit.m`
- `src/closure/BE2_closure_parfor_round52_status.m`
- `src/preconditioner/BE2_preconditioner_candidate_family_round52.m`
- `src/preconditioner/BE2_preconditioner_smoke_matrix_round52.m`
- `src/preconditioner/BE2_preconditioner_diagnostics_round52.m`
- `src/solver/BE2_round52_efficiency_display.m`
- Round 52 docs and tests.

## Closure Status

Round 52 does not run larger closure grids. The Round 51 `32x32` conclusion is
preserved: the best recorded speedup excluding pool startup was about `1.635`
with exact closure agreement. The recommendation remains medium/large grid
opt-in, not default-on.

## M*DIplus Pointwise Meaning

The corrected split is:

```text
w = DIplus(dq)
y_i = M_i * w_i
```

The pointwise validity comes from `M` being spatially block diagonal. It does
not depend on whether `DIplus` used spectral derivatives while forming `w`.

## Expanded Pointwise JVP

The Round 52 audit keeps FFT derivative generation matrix-free and moves the
left tensor multiplication by `M` after the analytic `DIplus` vector is
available. This is a hybrid analytic path, not a replacement of the full JVP.

Measured small-grid audit:

```text
M_DIplus_rel_error = 0
M_DIplus_abs_error = 0
expanded_jvp_rel_error = 0
split_completeness = substantial
uses_global_sparse = false
uses_finite_difference_jvp = false
```

## Preconditioner Candidate Family

The new family includes:

- `none`
- `P0_old`
- `P0s_spectral_only`
- `P0s_diag`
- `P0s_block`
- `P1_upper_rough`
- `P1_lower_rough`
- `P2_projection_velocity`
- `P3_additive_spectral_local`

`P1_upper_rough` and `P1_lower_rough` are design-only. All candidates are
default-off and approximate. GMRES still solves the original analytic Newton
linearized system.

The Round 52 smoke matrix contains one unpreconditioned baseline and eight
candidate rows. On the deterministic `4x4` smoke case, every implemented
preconditioner candidate was classified as `linear_residual_degraded` and
`reject_current_form`; the two triangular candidates remain `design_only`.
This is a useful negative result, not a production recommendation.

## Round 51 P0 Failure Diagnosis

The retained hypotheses are q/v scaling mismatch, missing Q local stiffness,
missing Q-v coupling, possible velocity projection mismatch, unhelpful right
preconditioner wrapping, and the fact that the unpreconditioned small case
already had few iterations.

## Policy Confirmations

- production validated: false
- pressure diagnostic only: true
- default Round 52 pointwise JVP: false
- default Round 52 preconditioner: false
- exact analytic JVP remains the operator
- no larger closure benchmark was requested
- no pressure error is added to the primary q/v norm

## Verification

Round 52 adds tests for pointwise M apply, M*DIplus equivalence, expanded JVP
equivalence, preconditioner metadata, preconditioner smoke matrix, diagnostics,
and no-formula-change defaults.

Executed commands:

```matlab
startup_be2
test_BE2_apply_pointwise_M_block_periodic
test_BE2_jvp_M_DIplus_pointwise_audit
test_BE2_jvp_expanded_tensor_block_round52_audit
test_BE2_preconditioner_candidate_family_round52
test_BE2_preconditioner_diagnostics_round52
test_BE2_preconditioner_smoke_matrix_round52
test_BE2_round52_no_formula_change
BE2_round52_efficiency_display(...)
run_all_tests_be2
```

Result:

```text
Round 52 targeted tests: passed
BE2 full suite: 331 tests passed
```

Generated Round 52 artifacts:

- `reports/round52/M_DIplus_pointwise_equivalence.md`
- `reports/round52/expanded_pointwise_jvp_round52.md`
- `reports/round52/preconditioner_smoke_matrix.csv`
- `reports/round52/preconditioner_smoke_matrix.md`
- `reports/round52/preconditioner_diagnostics.md`
- `reports/round52/round52_efficiency_summary.tex`
