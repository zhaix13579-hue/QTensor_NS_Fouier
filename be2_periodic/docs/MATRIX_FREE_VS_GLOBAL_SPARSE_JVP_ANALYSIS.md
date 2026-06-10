# Matrix-Free Vs Global Sparse JVP Analysis

The production JVP is audited as an operator apply path.  GMRES needs products
with the analytic linearization, so a production global sparse Jacobian is not
the default target.

A sparse or block operator approximation may be useful for tiny debug cases or
for preconditioner construction, but it must remain separate from the exact
JVP operator.
