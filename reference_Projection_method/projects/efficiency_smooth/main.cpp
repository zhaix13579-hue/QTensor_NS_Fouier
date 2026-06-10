#include "qtensor_core.hpp"

#include <algorithm>
#include <cerrno>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {

bool env_has_value(const char* name) {
    const char* raw = std::getenv(name);
    return raw != nullptr && std::string(raw).size() > 0;
}

bool has_only_trailing_space(const char* text) {
    while (*text != '\0') {
        if (!std::isspace(static_cast<unsigned char>(*text))) {
            return false;
        }
        ++text;
    }
    return true;
}

int env_positive_integer(const char* name, int default_value) {
    const char* raw = std::getenv(name);
    if (raw == nullptr || std::string(raw).empty()) {
        return default_value;
    }
    errno = 0;
    char* end = nullptr;
    long value = std::strtol(raw, &end, 10);
    if (end == raw || errno == ERANGE || !has_only_trailing_space(end) || value <= 0 ||
        value > std::numeric_limits<int>::max()) {
        throw std::runtime_error(std::string("Invalid positive integer environment variable: ") +
                                 name);
    }
    return static_cast<int>(value);
}

double env_positive_number(const char* name, double default_value) {
    const char* raw = std::getenv(name);
    if (raw == nullptr || std::string(raw).empty()) {
        return default_value;
    }
    errno = 0;
    char* end = nullptr;
    const double value = std::strtod(raw, &end);
    if (end == raw || errno == ERANGE || !has_only_trailing_space(end) ||
        !std::isfinite(value) || value <= 0.0) {
        throw std::runtime_error(std::string("Invalid positive numeric environment variable: ") +
                                 name);
    }
    return value;
}

std::string env_string(const char* name, const std::string& default_value) {
    const char* raw = std::getenv(name);
    if (raw == nullptr || std::string(raw).empty()) {
        return default_value;
    }
    return raw;
}

qtensor::SolverParams efficiency_params_from_environment() {
    qtensor::SolverParams params = qtensor::solver_params_from_environment();

    if (!env_has_value("REFERENCE_N") && !env_has_value("EFFICIENCY_N")) {
        params.N = 31;
    }
    params.N = env_positive_integer("EFFICIENCY_N", params.N);

    if (!env_has_value("FINAL_TIME") && !env_has_value("EFFICIENCY_FINAL_TIME")) {
        params.time = 1.0;
    }
    params.time = env_positive_number("EFFICIENCY_FINAL_TIME", params.time);

    if (!env_has_value("REFERENCE_NT") && !env_has_value("EFFICIENCY_NT")) {
        params.Nt = 10;
    }
    params.Nt = env_positive_integer("EFFICIENCY_NT", params.Nt);

    if (env_has_value("EFFICIENCY_DT")) {
        const double requested_dt = env_positive_number("EFFICIENCY_DT", params.time);
        params.Nt = std::max(1, static_cast<int>(std::llround(params.time / requested_dt)));
    }
    params.dt = params.time / static_cast<double>(params.Nt);

    params.c02 = env_positive_number("EFFICIENCY_C02", 20.0);
    params.c21 = env_positive_number("EFFICIENCY_C21", 1.6e-1);
    params.c22 = env_positive_number("EFFICIENCY_C22", 2.0e-1);
    params.c24 = 0.0;

    params.anchoring = qtensor::AnchoringType::SmoothEfficiencyAnchoring;
    params.initial_condition = qtensor::InitialConditionType::SmoothEfficiency;

    if (!env_has_value("REFERENCE_ENABLE_STEADY_STOP")) {
        params.enable_steady_stop = false;
    }
    if (!env_has_value("REFERENCE_SAVE_QN_HISTORY")) {
        params.save_qn_history = false;
    }
    if (!env_has_value("REFERENCE_SAVE_M_EIGENVALUES")) {
        params.save_m_eigenvalues = false;
    }
    params.parallel_m4tensor = false;
    params.parallel_operator = false;
    params.parallel_workers = 1;

    const std::string output_dir =
        env_string("EFFICIENCY_OUTPUT_DIR", "cpp_eigen/output_efficiency_smooth");
    if (!env_has_value("REFERENCE_OUTPUT_DIR")) {
        params.output_dir = output_dir;
    }
    if (!env_has_value("REFERENCE_QN_HISTORY_DIR")) {
        params.qn_history_dir =
            (std::filesystem::path(params.output_dir) / "qn_steps").string();
    }
    if (!env_has_value("REFERENCE_M_EIGENVALUE_DIR")) {
        params.m_eigenvalue_dir =
            (std::filesystem::path(params.output_dir) / "m_eigenvalues").string();
    }

    return params;
}

void write_efficiency_step_stats_csv(const std::filesystem::path& path,
                                     const qtensor::ReferenceStats& stats,
                                     double dt) {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("Failed to open efficiency output file: " + path.string());
    }

    out << "step,t,dt,m4tensor_calls,m4tensor_bfgs_iter_total,"
           "m4tensor_line_search_steps_total,nnewton,gmres_total_iter,"
           "newton_solve_seconds,m4tensor_seconds,step_seconds\n";
    out << std::setprecision(17);
    for (int i = 0; i < stats.step_seconds.size(); ++i) {
        const int step = i + 1;
        out << step << "," << step * dt << "," << dt << "," << stats.m4tensor_calls(i)
            << "," << stats.m4tensor_iter_total(i) << ","
            << stats.m4tensor_line_search_steps_total(i) << "," << stats.nnewton(i)
            << "," << stats.nlinear(i) << "," << stats.newton_solve_seconds(i)
            << "," << stats.m4tensor_seconds(i) << "," << stats.step_seconds(i) << "\n";
    }
}

}  // namespace

int main() {
    try {
        qtensor::SolverParams params = efficiency_params_from_environment();

        std::cout << "\n================ Smooth efficiency example ================\n";
        std::cout << std::setprecision(12);
        std::cout << "Smooth field: s0(x,y) = 0.60 + 0.005*sin(x+y), fixed x-director.\n";
        std::cout << "  N = " << params.N << ", T = " << params.time
                  << ", Nt = " << params.Nt << ", dt = " << params.dt << "\n";
        std::cout << "  c02 = " << params.c02 << ", c21 = " << params.c21
                  << ", c22 = " << params.c22 << ", c24 = " << params.c24 << "\n";
        std::cout << "  parallel M4tensor = "
                  << (params.parallel_m4tensor ? "on" : "off")
                  << ", operator parallel = " << (params.parallel_operator ? "on" : "off")
                  << "\n";
        std::cout << "  output = " << params.output_dir << "\n\n";

        qtensor::ReferenceResult result = qtensor::run_reference_solution(params);

        const std::filesystem::path out_dir = result.params.output_dir;
        std::filesystem::create_directories(out_dir);
        qtensor::write_q_csv(out_dir / "q0.csv", result.q0);
        qtensor::write_q_csv(out_dir / "q_reference.csv", result.q_reference);
        qtensor::write_vector_csv(out_dir / "energy.csv", result.stats.energy, "index,energy");
        qtensor::write_vector_csv(out_dir / "boundary_error.csv", result.stats.boundary_error,
                                  "index,boundary_error");
        qtensor::write_step_stats_csv(out_dir / "step_stats.csv", result.stats);
        write_efficiency_step_stats_csv(out_dir / "efficiency_step_stats.csv", result.stats,
                                        result.params.dt);

        std::cout << "\nSaved efficiency outputs in " << out_dir << ".\n";
        std::cout << "Primary per-step file: " << (out_dir / "efficiency_step_stats.csv")
                  << "\n";
        std::cout << "Final energy = " << std::setprecision(12)
                  << result.stats.energy(result.stats.energy.size() - 1)
                  << ", total wall = " << result.stats.wall_seconds << " s.\n";
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "qtensor_efficiency_smooth failed: " << ex.what() << "\n";
        return 1;
    }
}
