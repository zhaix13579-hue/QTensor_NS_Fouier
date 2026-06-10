# Step-Local And Newton-Local Cache Policy

Step-local caches are valid only while qbar and history fields are unchanged.
Newton-local caches are valid only while the Newton base state is unchanged.

Recommended next implementation order:

- step-local closure block cache;
- Newton-local pointwise tensor coefficient cache;
- closure M4tensor parallel prototype;
- P0 preconditioner prototype;
- batch diagnostics and export controls for long runs.
