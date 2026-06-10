#include "qtensor_core.hpp"
#include "initial_conditions.hpp"

#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

#ifndef QTENSOR_DEFAULT_ANCHORING
#define QTENSOR_DEFAULT_ANCHORING "parallel"
#endif

#ifndef QTENSOR_DEFAULT_INITIAL_CONDITION
#define QTENSOR_DEFAULT_INITIAL_CONDITION "harmonic_extension"
#endif

#ifndef QTENSOR_DEFAULT_OUTPUT_DIR
#define QTENSOR_DEFAULT_OUTPUT_DIR "cpp_eigen/output"
#endif

#ifndef QTENSOR_DEFAULT_QN_HISTORY_DIR
#define QTENSOR_DEFAULT_QN_HISTORY_DIR "cpp_eigen/output/qn_steps"
#endif

#ifndef QTENSOR_DEFAULT_SAVE_M_EIGENVALUES
#define QTENSOR_DEFAULT_SAVE_M_EIGENVALUES 0
#endif

namespace {

const char* on_off(bool value) {
    return value ? "on" : "off";
}

bool env_has_value(const char* name) {
    const char* raw = std::getenv(name);
    return raw != nullptr && std::string(raw).size() > 0;
}

void apply_target_defaults(qtensor::SolverParams& params) {
    if (!env_has_value("REFERENCE_ANCHORING")) {
        params.anchoring = qtensor::anchoring_type_from_string(QTENSOR_DEFAULT_ANCHORING);
    }
    if (!env_has_value("REFERENCE_INITIAL_CONDITION")) {
        params.initial_condition =
            qtensor::initial_condition_type_from_string(QTENSOR_DEFAULT_INITIAL_CONDITION);
    }
    if (!env_has_value("REFERENCE_OUTPUT_DIR")) {
        params.output_dir = QTENSOR_DEFAULT_OUTPUT_DIR;
    }
    if (!env_has_value("REFERENCE_QN_HISTORY_DIR")) {
        params.qn_history_dir = QTENSOR_DEFAULT_QN_HISTORY_DIR;
    }
    if (!env_has_value("REFERENCE_SAVE_M_EIGENVALUES")) {
        params.save_m_eigenvalues = QTENSOR_DEFAULT_SAVE_M_EIGENVALUES != 0;
    }
    if (!env_has_value("REFERENCE_M_EIGENVALUE_DIR")) {
        params.m_eigenvalue_dir =
            (std::filesystem::path(params.output_dir) / "m_eigenvalues").string();
    }
}

void print_solver_params(const qtensor::SolverParams& params) {
    std::cout << std::setprecision(12);
    std::cout << "Parameters:\n";
    std::cout << "  spatial: N = " << params.N << ", grid = " << params.N + 1 << " x "
              << params.N + 1 << ", ndof = " << 5 * (params.N + 1) * (params.N + 1)
              << "\n";
    std::cout << "  time: T = " << params.time << ", Nt = " << params.Nt
              << ", dt = " << params.dt << "\n";
    std::cout << "  model: c02 = " << params.c02 << ", c21 = " << params.c21
              << ", c22 = " << params.c22 << ", c24 = " << params.c24 << "\n";
    std::cout << "  quadrature: N_integral = " << params.N_integral << "\n";
    std::cout << "  projection: epsilon_projection = " << params.epsilon_projection << "\n";
    std::cout << "  anchoring: " << qtensor::anchoring_type_name(params.anchoring) << "\n";
    std::cout << "  initial condition: "
              << qtensor::initial_condition_type_name(params.initial_condition)
              << ", s0 = " << params.initial_s0
              << ", core_radius = " << params.initial_core_radius
              << ", transition_width = " << params.initial_transition_width
              << ", half_defect_distance = " << params.initial_half_defect_distance
              << ", phase_shift = " << params.initial_phase_shift << "\n";
    std::cout << "  Newton: maxit = " << params.newton_maxit
              << ", relative_tol = " << params.newton_tol
              << ", absolute_tol = " << params.newton_abs_tol << "\n";
    std::cout << "  GMRES: linear_tol = " << params.linear_tol
              << ", linear_maxit = " << params.linear_maxit << ", restart = ";
    if (params.linear_restart > 0) {
        std::cout << params.linear_restart;
    } else {
        std::cout << "full";
    }
    std::cout << "\n";
    std::cout << "  steady: enabled = " << on_off(params.enable_steady_stop)
              << ", q_rel_tol = " << params.steady_q_rel_tol
              << ", energy_rel_tol = " << params.steady_energy_rel_tol
              << ", patience = " << params.steady_patience
              << ", min_steps = " << params.steady_min_steps << "\n";
    std::cout << "  debug: stop_step = ";
    if (params.stop_step > 0) {
        std::cout << params.stop_step;
    } else {
        std::cout << "full";
    }
    std::cout << "\n";
    std::cout << "  parallel: M4tensor = " << on_off(params.parallel_m4tensor)
              << ", workers = ";
    if (params.parallel_workers > 0) {
        std::cout << params.parallel_workers;
    } else {
        std::cout << "auto";
    }
    std::cout << ", operator = " << on_off(params.parallel_operator)
              << ", operator backend = " << qtensor::parallel_runtime_backend()
              << ", configured workers = " << qtensor::parallel_runtime_workers()
              << ", operator workers = " << qtensor::operator_runtime_workers() << "\n";
    std::cout << "  output: dir = " << params.output_dir << "\n";
    std::cout << "  qn_history: save = " << on_off(params.save_qn_history)
              << ", dir = " << params.qn_history_dir << "\n";
    std::cout << "  M eigenvalues: save = " << on_off(params.save_m_eigenvalues)
              << ", dir = " << params.m_eigenvalue_dir << "\n\n";
}

}  // namespace

int main() {
    try {
        qtensor::SolverParams params = qtensor::solver_params_from_environment();
        apply_target_defaults(params);
        qtensor::configure_parallel_runtime(params.parallel_workers, params.parallel_operator);
        std::cout << "\n================ Reference solution (C++/Eigen) ================\n";
        std::cout << "Legendre-Dirichlet reference solver.\n";
        std::cout << "Core routines are organized by module under include/ and src/.\n";
        print_solver_params(params);

        qtensor::ReferenceResult result = qtensor::run_reference_solution(params);

        std::filesystem::path out_dir = result.params.output_dir;
        std::filesystem::create_directories(out_dir);
        qtensor::write_q_csv(out_dir / "q_reference.csv", result.q_reference);
        qtensor::write_q_csv(out_dir / "q0.csv", result.q0);
        qtensor::write_vector_csv(out_dir / "energy.csv", result.stats.energy, "index,energy");
        qtensor::write_vector_csv(out_dir / "boundary_error.csv", result.stats.boundary_error,
                         "index,boundary_error");
        qtensor::write_step_stats_csv(out_dir / "step_stats.csv", result.stats);

        std::cout << "\nSaved C++ outputs in " << out_dir << ".\n";
        std::cout << "Final energy = " << std::setprecision(12)
                  << result.stats.energy(result.stats.energy.size() - 1)
                  << ", max boundary error = " << result.stats.boundary_error.maxCoeff()
                  << ", total wall = " << result.stats.wall_seconds << " s.\n";
        if (result.stats.stopped_early) {
            std::cout << "Stopped early at step " << result.stats.completed_steps << "/"
                      << result.stats.requested_steps << ", t = " << result.stats.stop_time
                      << ", reason = " << result.stats.stop_reason << ".\n";
        }
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "qtensor target failed: " << ex.what() << "\n";
        return 1;
    }
}
