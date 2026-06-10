function [params, run_opts, solver_opts, init_opts] = initial_profile_run_defaults(profile)
%INITIAL_PROFILE_RUN_DEFAULTS  每个初值运行脚本共用的参数设置。
%
% 本文件是 initial_profile_runs 文件夹里所有 run_*.m 脚本共用的配置模板。
% 如果你希望所有初值算例都使用同样的网格、时间步、边界条件、停止准则、
% 保存方式或求解器容差，就改这个文件。
%
% 如果某个参数只属于某一个初值，例如缺陷位置、液滴半径、随机扰动强度，
% 就改对应的 run_*.m 文件，不要放到这里。
%
% 输出的四组参数含义：
%   params      : 模型、区域、网格、时间步、边界条件、初值名称。
%   run_opts    : 稳态停止、诊断输出、文件保存、重启策略。
%   solver_opts : Newton/GMRES 求解器参数，以及闭包矩阵构造的并行策略。
%   init_opts   : 所有初值共用的默认初值参数，例如随机种子。

    if nargin < 1 || isempty(profile)
        profile = 'smooth';
    end
    profile = lower(char(profile));

    this_dir = fileparts(mfilename('fullpath'));
    matlab_dir = fileparts(this_dir);
    project_dir = fileparts(matlab_dir);
    addpath(matlab_dir);

    %% --------------------------------------------------------------------
    % 算例基础参数。
    %
    % 这一组参数决定 PDE 算例、计算区域、LGL 网格和时间离散。
    % 材料参数 c02/c21/c22/c24/rhos/eta 默认由 run_dirichlet_legendre_case
    % 统一给出。只有当你希望所有初值脚本都覆盖这些材料参数时，才需要在
    % 这里额外添加对应字段。
    %% --------------------------------------------------------------------
    params = struct();

    % 每个方向的 Legendre-Gauss-Lobatto 节点数。
    % 总网格点数是 n*n，状态向量长度是 8*n*n。
    % n 越大空间分辨率越高，但计算量和内存开销也会明显增加。
    params.n = 31;

    % 正方形物理区域的边长。
    % 实际计算区域是 [-Length/2, Length/2]^2。
    params.Length = 2;

    % 终止物理时间。
    % 默认设为 1，与下面 ntime=100000 对应 dt=1e-5。
    % 对 defect_pair_pp 这类强缺陷初值，dt=1e-3 会让 GMRES 第一
    % 步上千次迭代甚至不收敛；dt=1e-4 是更稳的默认起点。
    % 如果你确认初值很光滑，或者已经从小 dt 预松弛过，可以把 time
    % 改回 10，此时 dt=10/10000=1e-3。
    params.time = 1;

    % 时间步数。
    % 实际时间步长是 dt = time / ntime。
    % 当前默认是 1/100000 = 1e-5。
    params.ntime = 100000;

    % 每个时间步最多允许的 Newton 迭代次数。
    % 如果 Newton 未在这个次数内收敛，通常说明时间步、初值或容差需要检查。
    % 31x31 网格下通常不应该需要几百次 Newton，默认 50 已经很宽。
    params.nmax = 50;

    % Dirichlet 边界条件类型。
    % 常用选项包括：
    %   'smooth_demo', 'uniform', 'strong_tangent', 'strong_normal',
    %   'plus_half_defect', 'minus_half_defect', 'time_dependent_demo'.
    params.bc_kind = 'smooth_demo';

    % 初值类型名称。
    % 每个 run_*.m 脚本会把自己的初值名传进来。
    params.initial_profile = profile;

    %% --------------------------------------------------------------------
    % 运行、停止准则、诊断和文件输出参数。
    %% --------------------------------------------------------------------
    run_opts = BE_default_run_options_legendre();

    % 输出目录。
    % 每一步的 step_XXXXXX.mat、latest_step.mat 和诊断文件都会写到这里。
    % 默认目录带有初值名和时间戳，避免多次点击 Run 时覆盖前一次结果。
    run_opts.step_output_dir = fullfile(project_dir, 'trajectory_initial_profiles', ...
        sprintf('%s_%s', profile, datestr(now, 'yyyymmdd_HHMMSS')));

    % 是否启用稳态自动停止。
    % 启用后，程序会同时检查状态相对变化和能量相对变化。
    % 两个指标都连续 steady_patience 步满足阈值，并且步数已经超过
    % steady_min_steps 后，程序才会认为达到稳态并停止。
    run_opts.enable_steady_stop = true;

    % 状态相对变化阈值：
    % norm(q^{n+1}-q^n) / max(1,norm(q^n))。
    run_opts.steady_q_rel_tol = 1e-8;

    % 能量相对变化阈值：
    % abs(E^{n+1}-E^n) / max(1,abs(E^n))。
    run_opts.steady_energy_rel_tol = 1e-12;

    % 连续多少步满足稳态条件后才停止。
    % 这个参数可以避免偶然一步满足阈值就提前停止。
    run_opts.steady_patience = 20;

    % 最小步数。
    % 在这个步数之前，即使变化很小也不允许稳态停止，用来避开初期暂态。
    run_opts.steady_min_steps = 1000;

    % 终端打印间隔。
    % 1 表示每一步打印，10 表示每 10 步打印一次，0 表示不打印逐步信息。
    % 长时间运行建议不要每步打印，否则命令行输出本身也会拖慢程序。
    run_opts.print_stride = 100;

    % 能量诊断间隔。
    % 10 表示每 10 步计算一次总能量；0 表示运行过程中不计算能量诊断。
    % 这个计算会做 Legendre 导数和能量积分，长时间运行不要每步都算。
    run_opts.energy_stride = 10;

    % 稳态停止是否使用能量相对变化。
    % true 表示稳态停止同时检查状态变化和能量变化；
    % false 表示只用状态相对变化作为便宜的停止准则。
    run_opts.steady_use_energy = true;

    % 稳态停止里的能量采样间隔。
    % 这个参数只控制停止准则中的能量检查，不会影响状态相对变化 q_rel。
    % 设为 10 时，能量不会因为 enable_steady_stop=true 而每一步都计算。
    run_opts.steady_energy_stride = 10;

    % Q 张量特征值诊断间隔。
    % 这里检查的是状态 q 对应的 Q 张量特征值范围，不是闭包矩阵 M/M_inv。
    % 设置为 0 可以跳过这个诊断以节省时间。
    run_opts.eigen_diagnostic_stride = 50;

    % 是否在时间推进过程中计算闭包矩阵 M 和 M_inv 的特征值。
    % 当前推荐保持 false：迭代时不计算 eig(M) 或 eig(M_inv)，节省时间。
    % 如果后处理需要特征值，使用下面保存的 M/M_inv blocks 后处理计算。
    run_opts.compute_closure_eigs = false;

    % 是否保存闭包矩阵 blocks。
    % 默认 false：迭代时不把每一步的 M/M_inv 写进文件，运行速度更接近
    % 正常研究计算。需要后处理 M/M_inv 特征值时，再把这里改为 true。
    % true 表示每个完整保存步的 diag 里都会包含：
    %   diag.M_blocks
    %   diag.M_inv_blocks
    % 它们的尺寸是 5 x 5 x (n*n)。
    % 后处理时可以这样计算闭包矩阵特征值：
    %   stats = BE_closure_block_eigs_legendre(diag.M_blocks, diag.M_inv_blocks)
    run_opts.save_closure_blocks = false;

    % 完整 step 文件保存间隔。
    % 1 表示每一步都保存 step_XXXXXX.mat；100 表示每 100 步保存一次。
    % 更大的数表示降低完整轨迹保存频率。
    % 注意：即使完整 step 文件不是每步保存，只要 save_latest_every_step=true，
    % latest_step.mat 仍可每步更新，用于中断后重启。
    run_opts.save_step_stride = 100;

    % 是否每一步更新 latest_step.mat。
    % 建议保持 true，这样程序中断后可以从最新一步重启。
    % 默认 latest_step.mat 只包含 qv 和 p，不保存 heavy diag。
    run_opts.save_latest_every_step = true;

    % latest_step.mat 的保存模式。
    % 'state_only'   ：保存 latest 元数据、qv、p；默认推荐。
    % 'pointer_only' ：只保存 latest 元数据，需要从最近完整 step 文件重启。
    % 'full'         ：保存 qv、p、diag；只适合短调试，因为 diag 可能很大。
    run_opts.latest_save_mode = 'state_only';

    % 运行结束后是否保存 MATLAB 诊断文件 diagnostics_dirichlet_legendre.mat。
    run_opts.save_diagnostics_mat = true;

    % 运行结束后是否保存 CSV 诊断文件 diagnostics_dirichlet_legendre.csv。
    % CSV 适合快速查看能量、Newton/GMRES 次数、相对变化和散度等标量诊断。
    run_opts.save_diagnostics_csv = true;

    % CSV 诊断保存间隔。
    % 10 表示只写每 10 步和最后一步，避免长时间运行生成过大的 CSV。
    run_opts.diagnostics_csv_stride = 10;

    %% --------------------------------------------------------------------
    % Newton/GMRES 求解器参数。
    %% --------------------------------------------------------------------
    solver_opts = struct();

    % 是否打印每个时间步内部更详细的 Newton/GMRES 信息。
    % 一般保持 false；只有调试求解器收敛问题时再改成 true。
    solver_opts.verbose = false;

    % Newton 相对残差容差。
    % Newton 的停止阈值是：
    % max(newton_abs_tol, newton_rel_tol * max(1, 初始残差范数))。
    solver_opts.newton_rel_tol = 1e-8;

    % Newton 绝对残差容差。
    % 过小的绝对容差会迫使 Newton/GMRES 追求超出双精度有效范围的精度。
    solver_opts.newton_abs_tol = 1e-10;

    % GMRES 相对容差。
    % 每个 Newton 修正方程由 GMRES 求解，这里控制 GMRES 的收敛精度。
    % 1e-12 在 31x31 缺陷初值上很容易触发“容差可能无法实现”，并导致
    % 单次 GMRES 迭代上千步；默认使用 1e-8 作为实用研究运行设置。
    solver_opts.gmres_tol = 1e-8;

    % GMRES restart 长度。
    % [] 表示不重启，也就是 full GMRES，保持原 MATLAB 路径。
    % 只有在内存压力较大或做性能实验时，才建议改成正整数。
    solver_opts.gmres_restart = [];

    % full GMRES 的单次最大迭代数上限。
    % [] 表示最多允许到系统内部上限；正整数可以防止某个 Newton 修正
    % 在病态初值上耗费上千次 Krylov 迭代。若频繁看到 GMRES flag 非零，
    % 优先减小 dt 或放宽初值，而不是无限增大这个值。
    solver_opts.gmres_max_iter = 600;

    % 当 gmres_restart 不是空时，GMRES 允许的最大外循环次数。
    solver_opts.gmres_max_outer = 100;

    % 闭包矩阵构造的并行策略：
    %   'auto'  : 网格足够大且有 Parallel Toolbox 时自动并行；
    %   true    : 尝试强制使用并行；
    %   false   : 强制串行。
    solver_opts.use_parallel_closure = 'auto';

    % auto 并行的网格点阈值。
    % 因为总点数 N = n*n，所以 512 大约对应 n >= 23 时才考虑并行。
    % 小网格启动并行池反而可能更慢。
    solver_opts.parallel_threshold = 512;

    % auto 模式是否自动启动并行池。
    % 默认 false：如果你已经手动开了 parpool，auto 可以使用现有并行池；
    % 如果没有开池，程序不会在第一步偷偷启动并行池。
    solver_opts.auto_start_parallel_pool = false;

    %% --------------------------------------------------------------------
    % 所有初值共用的默认初值参数。
    %
    % 每个 run_*.m 文件可以在自己的 init_opts 里覆盖这些默认值。
    % 例如缺陷脚本会设置 core_radius，液滴脚本会设置 radius 和 interface_width。
    %% --------------------------------------------------------------------
    init_opts = struct();

    % 随机种子。
    % 所有带随机扰动的初值都会使用这个 seed，从而保证结果可复现。
    % 不含随机性的初值会忽略这个参数。
    init_opts.seed = 20260607;
end
