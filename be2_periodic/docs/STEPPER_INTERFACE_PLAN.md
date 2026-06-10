# Stepper Interface Plan

This is a planning document only.  Round 07 does not implement a time
stepper, Picard solver, Newton-GMRES, JVP solver, pressure-projection time
advance, or operator splitting routine.

The future second-order periodic step should use the following high-level
sequence:

1. Given `q_prev`, `q_cur`, `v_prev`, `v_cur`, and `p_cur`.
2. Solve the coupled nonlinear residual for the unknown
   `U = [q_new, v_tilde_new]` using the Round 06 packed unknown convention.
3. Call the Round 01 projection helper
   `BE2_project_velocity_second_order` on `v_tilde_new` to obtain:
   - `v_new`
   - `p_new`
4. Advance stored state:
   - `q_prev <- q_cur`
   - `q_cur <- q_new`
   - `v_prev <- v_cur`
   - `v_cur <- v_new`
   - `p_cur <- p_new`

The residual layer intentionally does not perform this projection or state
rollover.  Solver and stepper code should be added in later rounds only after
the residual regression fixtures remain stable.
