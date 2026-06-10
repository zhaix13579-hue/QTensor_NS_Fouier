function audit = run_BE2_pointwise_block_jvp_equivalence()
%RUN_BE2_POINTWISE_BLOCK_JVP_EQUIVALENCE Round 49 JVP block audit.
    audit = BE2_jvp_pointwise_block_equivalence_audit(struct('Nx', 4, ...
        'Ny', 4));
end
