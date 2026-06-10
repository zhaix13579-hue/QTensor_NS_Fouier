# Preconditioner Prototype Policy

Round 48 preconditioner code is default-off and smoke-level only.

Allowed:

- design-only reports;
- small-grid right-preconditioned GMRES smoke tests;
- approximate P0 setup/apply timing;
- setup/apply reuse analysis.

Required:

- exact analytic JVP remains the operator being solved;
- pressure projection policy remains diagnostic-only;
- no production solver path is enabled by default.
