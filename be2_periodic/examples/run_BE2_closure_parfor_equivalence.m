function audit = run_BE2_closure_parfor_equivalence()
%RUN_BE2_CLOSURE_PARFOR_EQUIVALENCE Round 49 closure audit example.
    audit = BE2_closure_parfor_equivalence_audit(struct('Nx', 4, ...
        'Ny', 4, 'closure_parallel_backend', "parfor"));
end
