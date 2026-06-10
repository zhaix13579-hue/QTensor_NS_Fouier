# Round 15 Scaling-Aware GMRES Diagnostics

## Scope

Round 15 adds diagnostics that compare matrix-free GMRES behavior before and
after manual q/v block scaling.  The scaling is diagnostic-only.

It does not change:

- Round 04/05/06 residual formulas;
- Round 10/11 analytic JVP formulas;
- Round 12 GMRES correction wrapper;
- Round 13 Newton smoke solver defaults;
- q/v field shapes or unknown packing order.

## q/v Block Scale Estimate

`BE2_estimate_qv_block_scales(op, opts)` samples deterministic q-only and
v-only directions through the analytic operator.  It estimates:

- q/v unknown scales;
- q/v residual scales;
- q-to-q, q-to-v, v-to-q, and v-to-v response norms;
- validity status.

The estimates are intended for diagnostics and future scaling design only.

## Scaled Diagnostic Operator

`BE2_make_scaled_jvp_operator_diagnostic(op, scales, opts)` builds:

```text
scaled_op.apply(y) = Sr * J * Sx * y
```

where `deltaU = Sx*y`.  The wrapper provides:

- `apply`
- `to_scaled_rhs`
- `from_scaled_solution`
- `scales`
- `size`
- `base_op`

`scaled_op.apply` calls the original analytic `op.apply` on the unscaled
direction.

## GMRES Comparison

`BE2_compare_unscaled_scaled_gmres(op, opts)` solves:

```text
J deltaU = -R
Sr J Sx y = -Sr R
deltaU_scaled = Sx y
```

It records flags, relres, residual histories, explicit original linear
residual ratios, scaling values, and q boundary-margin diagnostics.

The comparison does not install scaling into the Newton smoke solver.

## Guardrails

Round 15 does not add a production stepper, trajectory runner, pressure
projection inside Newton smoke, Dirichlet/LGL second-order path, or any
change to fixed fixtures from earlier rounds.
