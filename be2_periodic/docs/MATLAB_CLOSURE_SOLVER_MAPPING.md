# MATLAB Closure Solver Mapping

Reference projects inspected:

```text
/Users/haixin/Desktop/二阶代码/MATLAB/BE_periodic_fft_project_fast
/Users/haixin/Desktop/二阶代码/MATLAB/BE_dirichlet_legendre_project_fast
```

Relevant reference files in both projects:

```text
bfgs.m
LineSearch.m
quasi_entropy4.m
Quasi_entropy2.m
Quasi_entropy2_Flag.m
Quasi_entropy2_dec1.m
Quasi_entropy2_dec2.m
Quasi_entropy2_dec2_block5.m
M4tensor_Q.m
BE_closure_basis_matrices.m
```

Observed mapping:

```text
periodic MATLAB closure path:
  M4tensor_Q -> bfgs -> LineSearch -> quasi_entropy4

Dirichlet MATLAB closure path:
  M4tensor_Q -> bfgs -> LineSearch -> quasi_entropy4

BE2 implementation:
  BE2_closure_from_qbar_periodic -> BE2_closure_single_Qmat -> M4tensor_Q
  -> bfgs -> LineSearch -> quasi_entropy4

Round 36 diagnostic wrapper:
  BE2_closure_solve_from_q -> BE2_closure_bfgs_linesearch_solver
  -> BE2_closure_line_search_wolfe -> quasi_entropy4
  -> BE2_closure_build_blocks_from_solution
```

The checked `bfgs.m`, `LineSearch.m`, and `quasi_entropy4.m` files are identical
between the periodic and Dirichlet reference roots.

The closure variables are constructed in the Q eigenframe:

```text
s = 3 lambda_1 / 2
b = (lambda_2 - lambda_3) / 2
theta_i = lambda_i + 1/3
MinTheta = min(theta)
a0 = [theta_1 + theta_3 - MinTheta;
      theta_2 + theta_3 - MinTheta;
      2 theta_3 - MinTheta]
```

The BE2 production path continues to solve the quasi-entropy problem through
the MATLAB `M4tensor_Q -> bfgs -> LineSearch -> quasi_entropy4` chain.  The
Round 36 wrapper exposes diagnostics without changing production blocks.  PDE
kernel comparison tests may still use dumped closure blocks to isolate formula
errors, but production and experiment closure runs must solve the quasi-entropy
problem rather than bypass it.
