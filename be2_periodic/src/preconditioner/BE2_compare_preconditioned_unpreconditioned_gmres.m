function comparison = BE2_compare_preconditioned_unpreconditioned_gmres(opts)
%BE2_COMPARE_PRECONDITIONED_UNPRECONDITIONED_GMRES Round 51 P0 comparison.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    presult = BE2_gmres_with_P0_preconditioner_smoke(opts);
    comparison = presult;
    comparison.iteration_delta = presult.gmres_iterations_without_prec - ...
        presult.gmres_iterations_with_prec;
    comparison.runtime_speedup = presult.runtime_without_prec ./ ...
        max(presult.runtime_with_prec, eps);
    comparison.linear_residual_ratio = presult.linear_residual_with_prec ./ ...
        max(presult.linear_residual_without_prec, eps);
    comparison.newton_residual_ratio = ...
        presult.newton_residual_after_step_with_prec ./ ...
        max(presult.newton_residual_after_step_without_prec, eps);
    comparison.P0_promising = presult.success && comparison.iteration_delta > 0;
end
