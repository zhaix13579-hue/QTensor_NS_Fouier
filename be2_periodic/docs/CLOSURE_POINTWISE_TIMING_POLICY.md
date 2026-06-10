# Closure Pointwise Timing Policy

Closure timing is passive. The pointwise BFGS with Wolfe LineSearch remains the existing MATLAB closure path.

Round 45 records:

- coarse closure construction time;
- pointwise BFGS solve time and call count;
- closure block assembly time;
- BFGS iteration/reset/failure diagnostics.

The timing layer must not change the BFGS update, Wolfe LineSearch, quasi-entropy evaluation, tolerances, or admissibility handling.
