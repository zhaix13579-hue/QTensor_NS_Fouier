# First-Order Startup From FFT C++ Spec

Round 28 connects the user-provided first-order periodic Fourier/FFT project as
the preferred step-1 startup route for the second-order periodic BE2 smoke
stack.

The reference project was found at:

```text
/home/zhx/Desktop/project_root/fft
```

The relevant reference files are:

```text
fft/src/common/model_kernels.cpp
fft/src/common/model_kernels.hpp
fft/src/main_periodic_fft.cpp
fft/docs/MATLAB_CPP_COMPARISON.md
fft/docs/NUMERICAL_METHODS.md
fft/docs/SOLVER_NOTES.md
fft/tests/matlab_generators/dump_one_step_tests_periodic.m
```

The startup flow is:

```text
(q^0, v^0, p^0)
    -- BE2_step1_startup_periodic -->
(q^1, v^1, p^1)

q_prev = q^0
q_cur  = q^1
v_prev = v^0
v_cur  = v^1
p_cur  = p^1
```

This route is only for the step 0 -> step 1 startup.  It is not a production
trajectory runner and it is not a second-order stepper.

The old helpers `BE2_make_first_order_startup_state` and
`BE2_step1_startup_newton_smoke` remain available as legacy smoke/fallback
diagnostics, but they are not the preferred convergence startup path after
Round 28.
