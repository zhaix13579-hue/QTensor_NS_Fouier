function paudit = run_BE2_closure_parallel_audit()
%RUN_BE2_CLOSURE_PARALLEL_AUDIT Round 48 closure independence example.
    paudit = BE2_closure_m4tensor_parallel_audit(struct('Nx', 8, 'Ny', 8));
end
