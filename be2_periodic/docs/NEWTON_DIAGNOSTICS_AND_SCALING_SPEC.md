# Round 14 Newton Diagnostics And Scaling

## Scope

Round 14 prepares diagnostics for future production Newton-GMRES and stepper
work.  It does not add a production nonlinear solver, time stepper,
trajectory runner, pressure projection inside Newton, or any Dirichlet/LGL
second-order path.

The fixed shape and packing conventions remain:

```text
q-field: Ny x Nx x 5
v-field: Ny x Nx x 3
U = [q_new, v_tilde_new] packed as [q1,q2,q3,q4,q5,v1,v2,v3]
```

## Newton Smoke Diagnostic Fixtures

`BE2_make_newton_smoke_diagnostic_case(case_name, opts)` supports:

- `smooth_newton_smoke_v1`
- `projection_stress_newton_smoke_v1`

The fixtures save high-level diagnostics only:

- residual norms and reduction ratio;
- accepted alpha history;
- GMRES flags, relres, and iteration counts;
- q eigenvalue and boundary-distance histories;
- convergence status and reason;
- `used_analytic_jvp`;
- a stable fixture id.

They do not save full trajectories.

## q-Margin Diagnostics

`BE2_q_margin_diagnostics(q, opts)` reports the physical eigenvalue range
relative to:

```text
lower_bound = -1/3
upper_bound =  2/3
```

It returns:

- `min_lambda`
- `max_lambda`
- `lower_bound`
- `upper_bound`
- `min_distance_to_lower`
- `min_distance_to_upper`
- `num_violations`
- `is_admissible`
- `is_close_to_boundary`

`opts.q_boundary_warning_margin` defaults to `1e-3`.  A q-field is marked
close to the boundary if either distance is below that warning margin.

## Operator Scaling Diagnostics

`BE2_operator_scaling_diagnostics(op, opts)` samples deterministic q-only,
v-only, and mixed directions through the analytic matrix-free JVP operator.
It records response norms and block response estimates:

- q-to-q
- q-to-v
- v-to-q
- v-to-v

The output is intended for future scaling and preconditioning design.  It
does not construct a preconditioner and does not modify GMRES.

## Guardrails

Round 14 keeps the following unchanged:

- Round 04/05/06 residual formulas;
- Round 07/09 fixtures;
- legacy `matlab/` source;
- q/v shape conventions;
- coupled unknown packing order.
