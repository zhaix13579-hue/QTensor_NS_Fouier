
    script_dir = fileparts(mfilename('fullpath'));
    root_dir = fileparts(script_dir);
    csv_path = fullfile(root_dir, 'cmake-build-release', 'cpp_eigen', ...
        'time_accuracy', 'time_accuracy_results.csv');


data = readtable(csv_path, 'TextType', 'string');
dt = data.dt;
err_l2 = data.diff_to_next_l2;
err_linf = data.diff_to_next_linf;
dt = log(dt) ./ log(2);
err_l2 = log(err_l2) ./ log(2);
err_linf = log(err_linf) ./ log(2);

figure;
plot(dt(1:(end-1)),err_l2(1:(end-1)),LineWidth=2);
hold on

plot(dt(1:(end-1)),2*dt(1:(end-1)) + 9,'--',LineWidth=2)

legend('Error','Slope = 2')
