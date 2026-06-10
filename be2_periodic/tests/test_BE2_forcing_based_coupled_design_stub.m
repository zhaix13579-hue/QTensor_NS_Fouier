function diag = test_BE2_forcing_based_coupled_design_stub()
%TEST_BE2_FORCING_BASED_COUPLED_DESIGN_STUB Design-only coupled forcing plan.
    design = BE2_forcing_based_coupled_design_stub();
    if ~strcmp(design.status, 'design_stub_only') || ...
            design.production_runner || design.modifies_residual_formula
        error('test_BE2_forcing_based_coupled_design_stub:BadStatus', ...
            'design stub must be non-production and must not modify formulas.');
    end
    if ~all(ismember({'forcing_Q', 'forcing_v'}, design.required_forcing_fields))
        error('test_BE2_forcing_based_coupled_design_stub:MissingForcing', ...
            'design must name Q and velocity forcing fields.');
    end
    if numel(design.required_steps) < 6 || numel(design.explicit_non_goals) < 3
        error('test_BE2_forcing_based_coupled_design_stub:IncompleteDesign', ...
            'design stub lacks required steps or non-goals.');
    end

    root = fileparts(fileparts(mfilename('fullpath')));
    docs = {'MANUFACTURED_VELOCITY_ACCURACY_SPEC.md', ...
        'PRESSURE_CORRECTION_MANUFACTURED_TEST.md', ...
        'FORCING_BASED_COUPLED_ACCURACY_DESIGN.md'};
    for k = 1:numel(docs)
        if exist(fullfile(root, 'docs', docs{k}), 'file') ~= 2
            error('test_BE2_forcing_based_coupled_design_stub:MissingDoc', ...
                'missing design doc %s.', docs{k});
        end
    end

    diag = struct();
    diag.status = design.status;
    diag.production_runner = design.production_runner;
    diag.modifies_residual_formula = design.modifies_residual_formula;
    diag.required_forcing_field_count = numel(design.required_forcing_fields);
    diag.required_step_count = numel(design.required_steps);
    diag.non_goal_count = numel(design.explicit_non_goals);
end
