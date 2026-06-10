# Closure Parfor Implementation Policy

The closure prototype is implemented by
`BE2_closure_solve_from_q_parfor_prototype`. Serial and parfor backends both
call the existing single-point closure path:

```text
BE2_closure_single_Qmat
-> M4tensor_Q
-> BE2_closure_bfgs_linesearch_solver
-> BE2_closure_line_search_wolfe
```

The parfor path is opt-in only. It does not start a pool automatically. If the
Parallel Computing Toolbox or an existing pool is unavailable, the prototype
falls back to the serial backend and reports a legal reason.

Equivalence is audited by `BE2_closure_parfor_equivalence_audit`. Primary block
differences must be at roundoff scale and closure failure counts must match.
