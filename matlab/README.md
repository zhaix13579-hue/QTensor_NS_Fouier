# BE Dirichlet Legendre project

This project solves the same Beris--Edwards Q-tensor system with non-periodic Dirichlet data on a square domain using Legendre--Gauss--Lobatto collocation.

## Entry point

Run in MATLAB from this directory:

```matlab
run_dirichlet_legendre
```

The main script is `Qtensor_flow2D_main_legendre.m`.

## How to prescribe Dirichlet boundary data

Boundary data are centralized in `BE_default_dirichlet_bc.m`.  The object `bc` contains two function handles:

```matlab
bc.q = @(X,Y,t) ... % n-by-n-by-5 array for q1,...,q5
bc.v = @(X,Y,t) ... % n-by-n-by-3 array for v1,v2,v3
```

The code evaluates these handles on all LGL nodes but enforces them only on the boundary rows.  Interior values of the returned arrays are ignored for boundary enforcement.

Available built-in choices:

```matlab
bc = BE_default_dirichlet_bc('smooth_demo');       % stable/debugging choice
bc = BE_default_dirichlet_bc('uniform');           % constant uniaxial Q
bc = BE_default_dirichlet_bc('strong_tangent');    % planar anchoring on square boundary
bc = BE_default_dirichlet_bc('strong_normal');     % homeotropic anchoring
bc = BE_default_dirichlet_bc('plus_half_defect');  % +1/2 topological defect boundary
bc = BE_default_dirichlet_bc('minus_half_defect'); % -1/2 topological defect boundary
```

For a first reliable Dirichlet experiment, use `smooth_demo` or `uniform`.  For defect formation, use `plus_half_defect`; it prescribes

```text
Q_b = s_b (n_b n_b^T - I/3),  theta_b = 0.5 atan2(y,x),  n_b=(cos theta_b, sin theta_b, 0).
```

Because nematic directors identify `n` and `-n`, this gives continuous Q boundary data with topological charge `+1/2`.

## Mathematical choices

- Boundary condition: strong Dirichlet data for Q and velocity.
- Velocity default: no-slip, `v_b = 0`.
- Spatial discretization: Legendre--Gauss--Lobatto collocation.
- Boundary enforcement: nonlinear residual rows are replaced by `q_i - g_i(t)=0`.
- Pressure correction: Poisson solve with a pressure gauge; after correction, velocity Dirichlet data are reimposed.
- Q-advection uses `v_tilde^{n+1} · grad Q^n`, matching the corrected TeX file.
- The entropy derivative is `+ d Xi_2 / dQ`, matching `Quasi_entropy2_dec1.m`.

## Physical admissibility

The Q eigenvalues must remain in `(-1/3, 2/3)`.  The project reports the Q eigenvalue range after each step.  If the closure routine receives inadmissible eigenvalues, it raises an error.  If this happens, reduce `dt`, lower the scalar order parameter `s` in the boundary data, or use a smoother initial condition.

## Main files

- `Qtensor_flow2D_main_legendre.m`: Dirichlet driver.
- `BE_default_dirichlet_bc.m`: all built-in Dirichlet boundary choices.
- `BE_apply_dirichlet_state.m`, `BE_dirichlet_state.m`: boundary enforcement.
- `BE_legendre_operators.m`, `BE_legendre_derivatives.m`: LGL operators.
- `Qtensor_flow2D_step_legendre.m`: one time step.
- `nu_plus_legendre.m`, `nu_minus_legendre.m`: chemical potentials.
- `BE_pressure_project_legendre.m`: pressure projection/correction.


## Fast branch

This package includes performance-oriented changes described in `PERFORMANCE_NOTES.md`. The mathematical scheme is unchanged; diagnostics are throttled by default.

## Saving and restart

This version saves the trajectory by default as one MAT file per time step in

```text
trajectory_dirichlet_legendre_steps/
```

Each file `step_******.mat` stores `qv`, `p`, `step`, `t`, and `diag`.  The file
`latest_step.mat` records the newest completed step, so an interrupted run can be
continued safely.

Fresh run settings in `Qtensor_flow2D_main_legendre.m`:

```matlab
restart_from_step_files = false;
restart_step = 'latest';
overwrite_step_files = ~restart_from_step_files;
```

Restart settings:

```matlab
restart_from_step_files = true;
restart_step = 'latest';
overwrite_step_files = ~restart_from_step_files;
```

See `SAVE_EVERY_STEP_NOTES.md` for details.
