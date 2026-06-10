#include "qtensor_core.hpp"

#include <Eigen/Dense>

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
#include <vector>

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

double self_convergence_order(double coarse_fine, double fine_finer) {
    if (coarse_fine <= 0.0 || fine_finer <= 0.0 ||
        !std::isfinite(coarse_fine) || !std::isfinite(fine_finer)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return std::log(coarse_fine / fine_finer) / std::log(2.0);
}

qtensor::SolverParams base_time_accuracy_params() {
    qtensor::SolverParams params = qtensor::solver_params_from_environment();

    if (!env_has_value("REFERENCE_N") && !env_has_value("TIME_ACCURACY_N")) {
        params.N = 31;
    }
    params.N = env_positive_integer("TIME_ACCURACY_N", params.N);

    if (!env_has_value("FINAL_TIME") && !env_has_value("TIME_ACCURACY_FINAL_TIME")) {
        params.time = 0.04;
    }
    params.time = env_positive_number("TIME_ACCURACY_FINAL_TIME", params.time);

    if (!env_has_value("REFERENCE_ANCHORING")) {
        params.anchoring = qtensor::AnchoringType::NormalAnchoring;
    }
    if (!env_has_value("REFERENCE_INITIAL_CONDITION")) {
        params.initial_condition = qtensor::InitialConditionType::HarmonicExtension;
    }
    if (!env_has_value("REFERENCE_ENABLE_STEADY_STOP")) {
        params.enable_steady_stop = false;
    }
    if (!env_has_value("REFERENCE_SAVE_QN_HISTORY")) {
        params.save_qn_history = false;
    }
    if (!env_has_value("REFERENCE_SAVE_M_EIGENVALUES")) {
        params.save_m_eigenvalues = false;
    }
    if (!env_has_value("REFERENCE_PARALLEL_M4TENSOR")) {
        params.parallel_m4tensor = false;
    }
    if (!env_has_value("REFERENCE_PARALLEL_WORKERS")) {
        params.parallel_workers = 1;
    }
    if (!env_has_value("REFERENCE_NEWTON_TOL")) {
        params.newton_tol = 1.0e-10;
    }
    if (!env_has_value("REFERENCE_NEWTON_ABS_TOL")) {
        params.newton_abs_tol = 1.0e-13;
    }
    if (!env_has_value("REFERENCE_LINEAR_TOL")) {
        params.linear_tol = 1.0e-12;
    }

    return params;
}

struct TimeAccuracyRun {
    int level = 0;
    int Nt = 0;
    double dt = 0.0;
    double wall_seconds = 0.0;
    int completed_steps = 0;
    std::string stop_reason;
    Eigen::VectorXd q_final;
};

void write_results_csv(const std::filesystem::path& path,
                       const std::vector<TimeAccuracyRun>& runs,
                       const std::vector<double>& l2_errors,
                       const std::vector<double>& linf_errors,
                       const std::vector<double>& l2_orders,
                       const std::vector<double>& linf_orders) {
    std::filesystem::create_directories(path.parent_path());
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("Failed to open time-accuracy output: " + path.string());
    }

    out << "level,Nt,dt,completed_steps,wall_seconds,stop_reason,"
           "diff_to_next_l2,diff_to_next_linf,observed_order_l2,observed_order_linf\n";
    out << std::setprecision(17);
    for (std::size_t i = 0; i < runs.size(); ++i) {
        out << runs[i].level << "," << runs[i].Nt << "," << runs[i].dt << ","
            << runs[i].completed_steps << "," << runs[i].wall_seconds << ","
            << runs[i].stop_reason;
        if (i < l2_errors.size()) {
            out << "," << l2_errors[i] << "," << linf_errors[i];
        } else {
            out << ",,";
        }
        if (i < l2_orders.size()) {
            out << "," << l2_orders[i] << "," << linf_orders[i];
        } else {
            out << ",,";
        }
        out << "\n";
    }
}

}  // namespace

int main() {
    try {
        qtensor::SolverParams base = base_time_accuracy_params();
        const int base_nt = env_positive_integer("TIME_ACCURACY_BASE_NT",
                                                 env_has_value("REFERENCE_NT") ? base.Nt : 4);
        const int levels = env_positive_integer("TIME_ACCURACY_LEVELS", 8);
        const double min_l2_order =
            env_positive_number("TIME_ACCURACY_MIN_L2_ORDER", 1.75);
        const std::filesystem::path output_dir =
            env_string("TIME_ACCURACY_OUTPUT_DIR", "cpp_eigen/time_accuracy");
        std::cout << "\n================ Time second-order accuracy test ================\n";
        std::cout << std::setprecision(12);
        std::cout << "Self-convergence on a fixed Legendre-Dirichlet grid.\n";
        std::cout << "  N = " << base.N << ", T = " << base.time
                  << ", base Nt = " << base_nt << ", levels = " << levels << "\n";
        std::cout << "  anchoring = " << qtensor::anchoring_type_name(base.anchoring)
                  << ", initial = " << qtensor::initial_condition_type_name(base.initial_condition)
                  << "\n";
        std::cout << "  output = " << output_dir << "\n\n";

        std::vector<TimeAccuracyRun> runs;
        runs.reserve(static_cast<std::size_t>(levels));
        for (int level = 0; level < levels; ++level) {
            qtensor::SolverParams params = base;
            params.Nt = base_nt << level;
            params.dt = params.time / static_cast<double>(params.Nt);
            params.output_dir = (output_dir / ("level_" + std::to_string(level))).string();
            params.qn_history_dir =
                (std::filesystem::path(params.output_dir) / "qn_steps").string();
            params.m_eigenvalue_dir.clear();

            std::cout << "Running level " << level << ": Nt = " << params.Nt
                      << ", dt = " << params.dt << "\n";
            qtensor::ReferenceResult result = qtensor::run_reference_solution(params);

            TimeAccuracyRun run;
            run.level = level;
            run.Nt = params.Nt;
            run.dt = result.params.dt;
            run.wall_seconds = result.stats.wall_seconds;
            run.completed_steps = result.stats.completed_steps;
            run.stop_reason = result.stats.stop_reason;
            run.q_final = std::move(result.q_reference);
            runs.push_back(std::move(run));
        }

        std::vector<double> l2_errors;
        std::vector<double> linf_errors;
        if (runs.size() >= 2) {
            l2_errors.resize(runs.size() - 1);
            linf_errors.resize(runs.size() - 1);
            for (std::size_t i = 0; i + 1 < runs.size(); ++i) {
                const Eigen::VectorXd diff = runs[i].q_final - runs[i + 1].q_final;
                l2_errors[i] = diff.norm();
                linf_errors[i] = diff.lpNorm<Eigen::Infinity>();
            }
        }

        std::vector<double> l2_orders;
        std::vector<double> linf_orders;
        if (l2_errors.size() >= 2) {
            l2_orders.resize(l2_errors.size() - 1);
            linf_orders.resize(linf_errors.size() - 1);
            for (std::size_t i = 0; i + 1 < l2_errors.size(); ++i) {
                l2_orders[i] = self_convergence_order(l2_errors[i], l2_errors[i + 1]);
                linf_orders[i] = self_convergence_order(linf_errors[i], linf_errors[i + 1]);
            }
        }

        const std::filesystem::path csv_path = output_dir / "time_accuracy_results.csv";
        write_results_csv(csv_path, runs, l2_errors, linf_errors, l2_orders, linf_orders);

        std::cout << "\nTime self-convergence summary:\n";
        std::cout << "Nt -> 2Nt, ||diff||_2, ||diff||_inf, order_2, order_inf\n";
        for (std::size_t i = 0; i < l2_errors.size(); ++i) {
            std::cout << runs[i].Nt << " -> " << runs[i + 1].Nt << ", "
                      << l2_errors[i] << ", " << linf_errors[i];
            if (i < l2_orders.size()) {
                std::cout << ", " << l2_orders[i] << ", " << linf_orders[i];
            }
            std::cout << "\n";
        }
        std::cout << "Saved " << csv_path << "\n";

        if (!l2_orders.empty()) {
            const double finest_l2_order = l2_orders.back();
            if (!std::isfinite(finest_l2_order) || finest_l2_order < min_l2_order) {
                std::cerr << "Observed finest L2 order " << finest_l2_order
                          << " is below TIME_ACCURACY_MIN_L2_ORDER = " << min_l2_order
                          << ".\n";
                return 2;
            }
            std::cout << "PASS: finest observed L2 order = " << finest_l2_order << ".\n";
        }

        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "qtensor_time_accuracy failed: " << ex.what() << "\n";
        return 1;
    }
}
