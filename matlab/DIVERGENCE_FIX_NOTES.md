# Dirichlet/LGL divergence projection fix

This patch addresses the situation where the code performs a pressure projection but the displayed `max |div(v)|` is still nonzero.

## What changed

1. Added `BE_velocity_divergence_legendre.m`.
   - Reports `max_interior`, `max_all`, `max_boundary`, and weighted L2 diagnostics.
   - For Dirichlet/LGL pressure projection, `max_interior` is the primary diagnostic.

2. Modified `initial_BE_dirichlet_legendre.m`.
   - The old velocity `v1 = A sin(x) cos(y)`, `v2 = -A cos(x) sin(y)` was divergence-free in the continuous interior but did not satisfy no-slip boundary data.
   - The new velocity is generated from a stream function and is no-slip on the square boundary:
     `psi = A (a^2-x^2)^2 (a^2-y^2)^2`, `v1=psi_y`, `v2=-psi_x`.

3. Modified `BE_pressure_project_legendre.m`.
   - The tentative velocity is first clamped to the prescribed velocity boundary before forming the pressure RHS.
   - The usual homogeneous-Neumann pressure correction is kept.
   - After reapplying the velocity boundary, an interior Dirichlet-potential clean-up correction is applied if the interior divergence remains above tolerance.
   - The function now has an optional third output `info` with before/after divergence diagnostics.

4. Modified `Qtensor_flow2D_step_legendre.m`.
   - The step routine now returns an optional `projection_info` as the 8th output.
   - Existing calls with 7 outputs still work.

5. Modified `Qtensor_flow2D_main_legendre.m`.
   - Trajectory is saved in double precision by default for divergence diagnostics.
   - The main loop prints `div_int`, `div_all`, and the number of projection clean-up passes.
   - It saves `diagnostics_dirichlet_legendre.mat`.

6. Modified `interactive_dirichlet_legendre_flow_viewer.m`.
   - The divergence history now plots both interior max and all-grid max.
   - The interior curve is treated as the primary projected-divergence diagnostic.

7. Added `test_legendre_divergence_projection.m`.
   - A small standalone test that artificially perturbs velocity and verifies the projection diagnostics.

## How to use

In MATLAB:

```matlab
cd MATLAB_Lgl_divfix
clear; clc
test_legendre_divergence_projection
```

Then run the main simulation:

```matlab
clear; clc
Qtensor_flow2D_main_legendre
```

During the simulation, focus on

```text
div_int
```

rather than only `div_all`.  In a non-periodic LGL Dirichlet discretization, boundary point divergence can remain much larger than the interior value because boundary velocity is clamped after pressure correction and LGL derivatives are global.
