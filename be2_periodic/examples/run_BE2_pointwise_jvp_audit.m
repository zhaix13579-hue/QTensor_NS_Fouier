function jaudit = run_BE2_pointwise_jvp_audit()
%RUN_BE2_POINTWISE_JVP_AUDIT Round 48 JVP structure example.
    jaudit = BE2_pointwise_tensor_jvp_audit(struct('include_locations', true));
end
