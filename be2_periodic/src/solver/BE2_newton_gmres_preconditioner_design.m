function pdesign = BE2_newton_gmres_preconditioner_design(opts)
%BE2_NEWTON_GMRES_PRECONDITIONER_DESIGN Round 48 design notes as data.
    if nargin < 1 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    pdesign = struct();
    pdesign.block_structure = ["U = [q1..q5, v1..v3]", ...
        "J = [Jqq Jqv; Jvq Jvv]", ...
        "pressure is handled by projection diagnostics outside U"];
    pdesign.preconditioner_candidates = candidates();
    pdesign.spectral_inversion_available = true;
    pdesign.local_block_jacobi_available = true;
    pdesign.expected_cost = ["P0 setup: one spectral multiplier set plus local blocks", ...
        "P0 apply: FFT Helmholtz-like inverse plus pointwise block Jacobi", ...
        "P1/P2 setup: higher coupling/projection bookkeeping"];
    pdesign.expected_benefit = ["reduce GMRES iterations for stiff spectral blocks", ...
        "reuse setup across matvecs inside one Newton linearization", ...
        "separate exact JVP apply from approximate inverse"];
    pdesign.risks = ["stale Newton-local local blocks", ...
        "overpaying setup cost on tiny grids", ...
        "projection-aware velocity approximation must not replace projection"];
    pdesign.recommended_first_prototype = ...
        "right_preconditioned_GMRES_with_block_diagonal_spectral_local_P0";
    pdesign.setup_apply_reuse_strategy = reuse_strategy();
    pdesign.preconditioner_default_enabled = false;
    pdesign.uses_exact_jvp_as_operator = true;
    pdesign.approximate_preconditioner_only = true;
    pdesign.pressure_diagnostic_only = true;
    pdesign.production_validated = false;
end

function c = candidates()
    c = struct([]);
    c(1).name = "P0_block_diagonal_spectral_local";
    c(1).kind = "block_diagonal";
    c(1).description = ...
        "P_Q plus P_v with Fourier constant part and local block Jacobi";
    c(1).setup_scope = "Newton-local for q blocks; run-constant for spectral multipliers";
    c(1).apply_scope = "each GMRES matvec";
    c(1).risk = "weak coupling approximation";
    c(2).name = "P1_block_triangular";
    c(2).kind = "block_triangular";
    c(2).description = "P0 plus one approximate Q-v or v-Q coupling block";
    c(2).setup_scope = "Newton-local";
    c(2).apply_scope = "each GMRES matvec";
    c(2).risk = "coupling approximation may overpay setup cost";
    c(3).name = "P2_projection_aware_velocity";
    c(3).kind = "physics_based_schur";
    c(3).description = ...
        "projected spectral Stokes or Helmholtz velocity inverse";
    c(3).setup_scope = "run-constant or step-local when coefficients are fixed";
    c(3).apply_scope = "each GMRES matvec";
    c(3).risk = "must preserve diagnostic pressure policy";
end

function s = reuse_strategy()
    s = struct();
    s.run_constant = ["spectral wave numbers", ...
        "derivative multipliers", "projection multipliers"];
    s.step_local = ["qbar closure blocks", ...
        "old-state derivatives", "forcing at the step midpoint"];
    s.newton_local = ["local tensor block coefficients", ...
        "block Jacobi diagonal approximations"];
    s.gmres_matvec = ["direction fields", "FFT temporaries", ...
        "packed output buffer"];
end
