#include "params.hpp"
#include "dirichlet.hpp"
#include "initial_conditions.hpp"

#include <cerrno>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>

#ifndef QTENSOR_DEFAULT_ANCHORING
#define QTENSOR_DEFAULT_ANCHORING "parallel"
#endif

#ifndef QTENSOR_DEFAULT_OUTPUT_DIR
#define QTENSOR_DEFAULT_OUTPUT_DIR "cpp_eigen/output"
#endif

#ifndef QTENSOR_DEFAULT_QN_HISTORY_DIR
#define QTENSOR_DEFAULT_QN_HISTORY_DIR "cpp_eigen/output/qn_steps"
#endif

namespace qtensor {
namespace {

bool has_only_trailing_space(const char* text) {
    while (*text != '\0') {
        if (!std::isspace(static_cast<unsigned char>(*text))) {
            return false;
        }
        ++text;
    }
    return true;
}

double env_number(const char* name, double default_value) {
    const char* raw = std::getenv(name);
    if (raw == nullptr || std::string(raw).empty()) {
        return default_value;
    }
    errno = 0;
    char* end = nullptr;
    double value = std::strtod(raw, &end);
    if (end == raw || errno == ERANGE || !has_only_trailing_space(end) ||
        !std::isfinite(value) || value <= 0.0) {
        throw std::runtime_error(std::string("Invalid positive numeric environment variable: ") + name);
    }
    return value;
}

int env_nonnegative_integer(const char* name, int default_value) {
    const char* raw = std::getenv(name);
    if (raw == nullptr || std::string(raw).empty()) {
        return default_value;
    }
    errno = 0;
    char* end = nullptr;
    long value = std::strtol(raw, &end, 10);
    if (end == raw || errno == ERANGE || !has_only_trailing_space(end) || value < 0 ||
        value > std::numeric_limits<int>::max()) {
        throw std::runtime_error(std::string("Invalid nonnegative integer environment variable: ") + name);
    }
    return static_cast<int>(value);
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
        throw std::runtime_error(std::string("Invalid positive integer environment variable: ") + name);
    }
    return static_cast<int>(value);
}

bool env_flag(const char* name, bool default_value) {
    const char* raw_c = std::getenv(name);
    if (raw_c == nullptr) {
        return default_value;
    }
    std::string raw(raw_c);
    for (char& c : raw) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    if (raw.empty()) {
        return default_value;
    }
    if (raw == "1" || raw == "true" || raw == "yes" || raw == "on") {
        return true;
    }
    if (raw == "0" || raw == "false" || raw == "no" || raw == "off") {
        return false;
    }
    throw std::runtime_error(std::string("Invalid logical environment variable: ") + name);
}

std::string env_string(const char* name, const std::string& default_value) {
    const char* raw = std::getenv(name);
    if (raw == nullptr || std::string(raw).empty()) {
        return default_value;
    }
    return raw;
}

}  // namespace

SolverParams solver_params_from_environment() {
    SolverParams params;
    params.anchoring = anchoring_type_from_string(QTENSOR_DEFAULT_ANCHORING);
    params.output_dir = QTENSOR_DEFAULT_OUTPUT_DIR;
    params.qn_history_dir = QTENSOR_DEFAULT_QN_HISTORY_DIR;
    params.N = env_positive_integer("REFERENCE_N", params.N);
    params.time = env_number("FINAL_TIME", params.time);
    params.Nt = env_positive_integer("REFERENCE_NT", params.Nt);
    params.dt = params.time / static_cast<double>(params.Nt);
    params.newton_maxit = env_positive_integer("REFERENCE_NEWTON_MAXIT", params.newton_maxit);
    params.newton_tol = env_number("REFERENCE_NEWTON_TOL", params.newton_tol);
    params.newton_abs_tol = env_number("REFERENCE_NEWTON_ABS_TOL", params.newton_abs_tol);
    params.enable_steady_stop =
        env_flag("REFERENCE_ENABLE_STEADY_STOP", params.enable_steady_stop);
    params.steady_q_rel_tol =
        env_number("REFERENCE_STEADY_Q_REL_TOL", params.steady_q_rel_tol);
    params.steady_energy_rel_tol =
        env_number("REFERENCE_STEADY_ENERGY_REL_TOL", params.steady_energy_rel_tol);
    params.steady_patience =
        env_positive_integer("REFERENCE_STEADY_PATIENCE", params.steady_patience);
    params.steady_min_steps =
        env_nonnegative_integer("REFERENCE_STEADY_MIN_STEPS", params.steady_min_steps);
    params.stop_step = env_nonnegative_integer("REFERENCE_STOP_STEP", params.stop_step);
    params.anchoring =
        anchoring_type_from_string(env_string("REFERENCE_ANCHORING",
                                             anchoring_type_name(params.anchoring)));
    params.initial_condition =
        initial_condition_type_from_string(env_string("REFERENCE_INITIAL_CONDITION",
                                                     initial_condition_type_name(params.initial_condition)));
    params.initial_s0 = env_number("REFERENCE_INITIAL_S0", params.initial_s0);
    params.initial_core_radius =
        env_number("REFERENCE_INITIAL_CORE_RADIUS", params.initial_core_radius);
    params.initial_transition_width =
        env_number("REFERENCE_INITIAL_TRANSITION_WIDTH", params.initial_transition_width);
    params.initial_half_defect_distance =
        env_number("REFERENCE_INITIAL_HALF_DEFECT_DISTANCE", params.initial_half_defect_distance);
    const char* phase_raw = std::getenv("REFERENCE_INITIAL_PHASE_SHIFT");
    if (phase_raw != nullptr && std::string(phase_raw).size() > 0) {
        errno = 0;
        char* phase_end = nullptr;
        const double phase_value = std::strtod(phase_raw, &phase_end);
        if (phase_end == phase_raw || errno == ERANGE ||
            !has_only_trailing_space(phase_end) || !std::isfinite(phase_value)) {
            throw std::runtime_error("Invalid numeric environment variable: REFERENCE_INITIAL_PHASE_SHIFT");
        }
        params.initial_phase_shift = phase_value;
    }
    params.parallel_m4tensor =
        env_flag("REFERENCE_PARALLEL_M4TENSOR", params.parallel_m4tensor);
    params.parallel_workers =
        env_nonnegative_integer("REFERENCE_PARALLEL_WORKERS", params.parallel_workers);
    params.parallel_operator =
        env_flag("REFERENCE_PARALLEL_OPERATOR", params.parallel_operator);
    params.save_qn_history = env_flag("REFERENCE_SAVE_QN_HISTORY", params.save_qn_history);
    params.save_m_eigenvalues =
        env_flag("REFERENCE_SAVE_M_EIGENVALUES", params.save_m_eigenvalues);
    params.output_dir = env_string("REFERENCE_OUTPUT_DIR", params.output_dir);
    params.qn_history_dir = env_string("REFERENCE_QN_HISTORY_DIR", params.qn_history_dir);
    params.m_eigenvalue_dir =
        env_string("REFERENCE_M_EIGENVALUE_DIR", params.m_eigenvalue_dir);
    params.linear_maxit = 5 * params.N * params.N;
    params.linear_tol = env_number("REFERENCE_LINEAR_TOL", params.linear_tol);
    params.linear_maxit = env_nonnegative_integer("REFERENCE_LINEAR_MAXIT", params.linear_maxit);
    params.linear_restart = env_nonnegative_integer("REFERENCE_LINEAR_RESTART", params.linear_restart);
    return params;
}

}  // namespace qtensor
