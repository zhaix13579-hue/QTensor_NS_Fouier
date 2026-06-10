# MATLAB/C++ comparison status

Reference MATLAB project:

```text
../BE_periodic_fft_project_fast
```

This project was exported from the validation workbench only after the periodic route completed the kernel-by-kernel MATLAB/C++ comparison path.

## Verified Periodic Stages

| Stage | Historical comparison driver | Reference dump | Result |
|---|---|---|---|
| Fourier derivatives | `test_derivative_compare` | analytic internal test | roundoff |
| local closure smoke | `test_local_closure_compare` | `local_closure_reference.txt` in workbench only | smoke level, about `1e-7` |
| `nu_plus` / `nu_minus` | `test_nu_compare` | `kernel_periodic_n4_seed1.txt` | roundoff |
| `computeKappaTNProjection` | `test_fluid_kernel_compare` | `fluid_kernel_periodic_n4_seed2.txt` | roundoff |
| `computeDivNMuS` | `test_div_n_mu_s_compare` | `div_n_mu_s_periodic_n8_seed3.txt` | roundoff |
| `computeDivKappaM4` | `test_div_kappa_m4_compare` | `div_kappa_m4_periodic_n8_seed4.txt` | roundoff |
| `b_left` / `b_right` | `test_bvec_compare_periodic` | `bvec_periodic_n8_seed5.txt` | roundoff |
| full residual | `test_residual_compare_periodic` | `residual_periodic_n8_seed6.txt` | roundoff |
| one-step Newton | `test_one_step_compare_periodic` | `one_step_periodic_n4_seed7.txt` | `q_new rel_l2 = 1.47667e-11` |
| `TotalEnergy` | `test_energy_compare_periodic` | `energy_periodic_n8_seed8.txt` | total abs `1.7053e-13` |
| `Jacobi_G` JVP | `test_jacobi_g_compare_periodic` | `jacobi_periodic_n4_seed9.txt` | analytic rel `4.34363e-19` |
| short trajectory | `test_short_trajectory_compare_periodic` | `short_trajectory_periodic_n4_steps5_seed10.txt` | worst `q rel_l2 = 7.73935e-11` |

## Important Interpretation

The C++ Newton path now uses `analytic_jacobi_g_periodic`, a direct analytic Jacobian-vector action matching MATLAB `Jacobi_G(w)`.  Finite-difference JVP is not available in the production solver.  The historical `jacobi_g_periodic` comparison checked C++ analytic JVP directly against the MATLAB dump with `rel_l2 <= 1e-8`; the checked result was `4.34363e-19`.

## Regenerating Reference Dumps

From this directory:

```bash
/Applications/MATLAB_R2025b.app/bin/matlab -batch "addpath('../BE_periodic_fft_project_fast'), addpath('tests/matlab_generators'), dump_kernel_tests_periodic('tests/data')"
```

Use the corresponding `dump_*_periodic.m` generator for each stage.

## Production Run Form

The production executable saves under `release/NS_data_.../` in the current working directory:

```bash
./be_periodic_fft --n 8 --ntime 2 --time 0.0005 --newton-tol 1e-6 --ic smooth_uniaxial --output periodic_smoke
./be_periodic_fft --n 16 --ntime 1 --time 0.0001 --newton-tol 1e-6 --ic smooth_uniaxial --output periodic_n16
```

The output directory contains the stats CSV, `run_metadata.txt`, and `qn_steps/qn_steps_<step>.csv` files.  MATLAB can read each step with `readtable`.
