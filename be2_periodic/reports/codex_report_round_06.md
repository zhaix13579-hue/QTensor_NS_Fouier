# Codex Report Round 06

## 1. Modified Files

No pre-existing source, test, documentation, or legacy MATLAB files were
modified in Round 06.  The work was added through new files under
`be2_periodic/`.

## 2. Added Files

- `be2_periodic/docs/COUPLED_RESIDUAL_SPEC.md`
- `be2_periodic/src/state/BE2_pack_unknown_qv.m`
- `be2_periodic/src/state/BE2_unpack_unknown_qv.m`
- `be2_periodic/src/residual/BE2_residual_coupled_second_order_periodic.m`
- `be2_periodic/tests/test_BE2_unknown_qv_pack_unpack.m`
- `be2_periodic/tests/test_BE2_residual_coupled_second_order_smoke.m`
- `be2_periodic/tests/test_BE2_residual_coupled_split_consistency.m`
- `be2_periodic/tests/test_BE2_residual_coupled_zero_velocity_case.m`
- `be2_periodic/tests/test_BE2_residual_terms_no_mutation.m`
- `be2_periodic/reports/codex_report_round_06.md`

## 3. Coupled Unknown Packing Order

The coupled unknown is

```text
U = [q_new, v_tilde_new].
```

At each grid point the component order is fixed as

```text
[q1, q2, q3, q4, q5, v1, v2, v3].
```

The packed vector uses grid-major interleaved order:

```text
Uvec(1:8:end) = q1(:)
Uvec(2:8:end) = q2(:)
Uvec(3:8:end) = q3(:)
Uvec(4:8:end) = q4(:)
Uvec(5:8:end) = q5(:)
Uvec(6:8:end) = v1(:)
Uvec(7:8:end) = v2(:)
Uvec(8:8:end) = v3(:)
```

`test_BE2_unknown_qv_pack_unpack` passed:

- q roundtrip infinity norm: `0`
- v roundtrip infinity norm: `0`
- vector length: `96` for `Nx=4`, `Ny=3`
- component order infinity norm: `0`

## 4. Coupled Residual Formula

The wrapper interface is

```matlab
[R, terms] = BE2_residual_coupled_second_order_periodic( ...
    U_new_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts)
```

The wrapper unpacks `U_new_vec` into `q_new` and `v_tilde_new`, builds

```matlab
ctx = BE2_make_Q_residual_context_periodic(q_cur, q_prev, v_cur, v_prev, ops, params, opts);
```

then calls the existing Round 04 and Round 05 residuals:

```matlab
[RQ, termsQ] = BE2_residual_Q_second_order_periodic(q_new, v_tilde_new, q_cur, ctx, ops, params, opts);
[Rv, termsV] = BE2_residual_momentum_second_order_periodic(v_tilde_new, q_new, p_cur, v_cur, q_cur, ctx, ops, params, opts);
```

and returns

```matlab
R = BE2_pack_unknown_qv(RQ, Rv);
```

The diagnostic struct contains `terms.ctx`, `terms.Q`, `terms.V`,
`terms.RQ_norm`, `terms.Rv_norm`, `terms.R_norm`,
`terms.projection_count`, `terms.max_projection_correction`, and
`terms.radau_nq`.

## 5. Q/Momentum Split Consistency

`test_BE2_residual_coupled_split_consistency` passed:

- Q split relative error: `0`
- momentum split relative error: `0`
- packed split relative error: `0`
- `RQ_norm`: `0.00646760344014401`
- `Rv_norm`: `0.217223975873646`
- `R_norm`: `0.217320237411552`

This confirms that the coupled residual is exactly the packed combination of
the standalone Q residual and standalone momentum residual for the same
inputs.

## 6. Zero-Velocity Coupled Test

`test_BE2_residual_coupled_zero_velocity_case` passed:

- Q zero-velocity local terms infinity norm: `0`
- momentum zero-velocity local terms infinity norm: `0`
- manual packed residual relative error: `0`
- residual norm: `0.003103633176962624`

The tested zero terms include Q advection and kappa coupling, plus momentum
velocity advection, pressure gradient, viscous, and kappaM4 terms.

## 7. No-Mutation Test

`test_BE2_residual_terms_no_mutation` passed:

- input mutation infinity norm: `0`
- `qbar_raw` reconstruction error: `0`
- `qbar_proj - qbar_raw` infinity norm: `0.2599999999999998`
- closure `qbar_proj` consistency error: `0`
- projection count: `16`
- max projection correction: `0.1733333333333332`

This confirms that closure uses projected `qbar_proj`, while `qbar_raw` is
not permanently replaced by the projected field.

The smoke test `test_BE2_residual_coupled_second_order_smoke` also passed:

- `R_norm`: `0.217320237411552`
- `RQ_norm`: `0.00646760344014401`
- `Rv_norm`: `0.217223975873646`
- projection count: `0`
- max projection correction: `3.469446951953614e-18`
- input mutation infinity norm: `0`
- vector length: `512`

## 8. Full Test Result

Executed:

```matlab
startup_be2
run_all_tests_be2
```

Result: all `36` BE2 tests passed.

## 9. Forbidden Audit

- No production files containing `stepper`, `newton`, or `gmres` were added.
- No Picard solver was added.
- No coupled JVP or finite-difference JVP was added.
- No finite-difference production path was introduced.  The only
  finite-difference search hits are pre-existing Round 02 comments stating
  that the chemistry/quadrature JVP files do not use finite differences.
- No files under `matlab/` were modified.
- New Round 06 production files do not call `BE_legendre_derivatives` or
  `BE_legendre_operators`.
- No pressure projection, operator splitting, or Dirichlet/LGL second-order
  implementation was added.

## 10. Uncertainties

No new mathematical uncertainty was introduced in the coupled wrapper.  It is
only a composition layer over the already tested Q and momentum residuals.
The closure tensor convention uncertainty noted in Round 05 remains relevant
for future legacy-reference validation, but Round 06 does not change those
formulas.

## 11. Next Round Suggestions

- Add a residual norm regression case with saved input/output data before
  implementing any nonlinear solver.
- If a future solver needs a compact terms object, keep
  `opts.return_full_context_terms = false` as the memory-control path.
- Implement analytic coupled JVP only after the residual wrapper is treated
  as frozen and benchmarked against a reference case.
