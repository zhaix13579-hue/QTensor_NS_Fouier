function results = run_all_tests_be2()
%RUN_ALL_TESTS_BE2 Run all Round 01 BE2 tests.
    startup_be2();
    root = fileparts(mfilename('fullpath'));
    test_dir = fullfile(root, 'tests');
    files = dir(fullfile(test_dir, 'test_BE2_*.m'));
    names = sort({files.name});

    results = struct();
    fprintf('Running %d BE2 tests...\n', numel(names));

    for k = 1:numel(names)
        test_name = names{k}(1:end-2);
        fprintf('Running %s ... ', test_name);
        try
            if nargout(test_name) > 0
                diag = feval(test_name);
            else
                feval(test_name);
                diag = struct();
            end
            results.(test_name) = diag;
            fprintf('PASS\n');
            print_diag(diag, '  ');
        catch err
            fprintf('FAIL\n');
            fprintf('  %s\n', err.message);
            rethrow(err);
        end
    end

    fprintf('All BE2 tests passed.\n');
end

function print_diag(diag, indent)
    if ~isstruct(diag) || isempty(fieldnames(diag))
        return;
    end
    fields = fieldnames(diag);
    for i = 1:numel(fields)
        name = fields{i};
        value = diag.(name);
        if isstruct(value)
            fprintf('%s%s:\n', indent, name);
            print_diag(value, [indent '  ']);
        elseif isnumeric(value) || islogical(value)
            if isscalar(value)
                fprintf('%s%s = %.16g\n', indent, name, double(value));
            elseif isvector(value) && numel(value) <= 12
                fprintf('%s%s = %s\n', indent, name, mat2str(value, 8));
            else
                fprintf('%s%s size = %s\n', indent, name, mat2str(size(value)));
            end
        elseif ischar(value) || isstring(value)
            fprintf('%s%s = %s\n', indent, name, char(value));
        end
    end
end

