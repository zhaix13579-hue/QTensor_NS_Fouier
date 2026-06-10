# Round 45 Hotspot Triage Spec

The fine hotspot report exports rows with:

```text
stage,total_time,fraction,call_count,mean_time,max_time,notes
```

Allowed hotspot rank names are:

```text
analytic_jvp_apply
gmres_operator_calls
residual_evaluation
closure_pointwise_bfgs
closure_block_assembly
projection
export
diagnostics
unknown_inner_solver
```

Safe recommendations must preserve mathematical semantics. The report must not recommend replacing closure BFGS or LineSearch, loosening tolerances, skipping projection, dropping admissibility checks, or changing residual/JVP formulas.
