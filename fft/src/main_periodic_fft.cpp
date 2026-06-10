#include "model_kernels.hpp"
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>

using namespace be;

namespace {
constexpr double PI = 3.141592653589793238462643383279502884;
namespace fs = std::filesystem;

struct RunConfig {
    int n = 32;
    int ntime = 40000;
    int newton_max = -1;
    int gmres_max = -1;
    int print_stride = 1;
    int energy_stride = 1;
    double Length = 2.0*PI;
    double time = 40;
    double newton_tol = 1e-8;
    double newton_abs_tol = 1e-10;
    double gmres_tol = 1e-10;
    bool enable_steady_stop = true;
    double steady_q_rel_tol = 1.0e-10;
    double steady_energy_rel_tol = 1.0e-12;
    int steady_patience = 20;
    int steady_min_steps = 1000;
    int stop_step = 0;
    std::string ic = "smooth_uniaxial";
    std::string output = "trajectory_periodic_fft";
    std::string jvp_mode = "analytic";
    bool allow_unconverged_output = false;
};

struct DivergenceStats {
    double interior_rms = 0.0;
    double interior_max = 0.0;
    double global_rms = 0.0;
    double global_max = 0.0;
    double global_mean = 0.0;
};

struct StepStatsRecord {
    std::string record = "step";
    int step = 0;
    int total_steps = 0;
    double t = 0.0;
    double energy = 0.0;
    double closure_sec = 0.0;
    long long bfgs_iter = 0;
    int bfgs_iter_max = 0;
    int bfgs_converged = 0;
    double newton_sec = 0.0;
    long long newton_iter = 0;
    long long gmres_iter = 0;
    double newton_relres = 0.0;
    double newton_absres = 0.0;
    double q_relative_change = std::numeric_limits<double>::quiet_NaN();
    double energy_relative_change = std::numeric_limits<double>::quiet_NaN();
    int steady_counter = 0;
    std::string stop_reason = "running";
    std::string failure_reason;
    DivergenceStats div;
    bool converged = true;
    double total_seconds = 0.0;
};

struct OutputLayout {
    std::string output_dir;
    std::string output_prefix;
    std::string stats_output;
    std::string temp_stats_output;
    std::string metadata_output;
    std::string qn_steps_dir;
    std::string qn_steps_index_output;
};

int idx2(int y, int x, int n) {
    return y*n + x;
}

DivergenceStats velocity_divergence_stats(const Vec& qv, int n, const PeriodicSpectral2D& D) {
    const int N = n*n;
    if(static_cast<int>(qv.size()) != 8*N) throw std::runtime_error("divergence stats state length mismatch");
    Vec v1(N), v2(N);
    for(int k=0; k<N; ++k) {
        v1[k] = qv[8*k+5];
        v2[k] = qv[8*k+6];
    }
    const Vec div = add(D.dx(v1), D.dy(v2));

    double global_sum = 0.0;
    double global_sum2 = 0.0;
    double global_max = 0.0;
    for(double d : div) {
        global_sum += d;
        global_sum2 += d*d;
        global_max = std::max(global_max, std::abs(d));
    }

    double interior_sum2 = 0.0;
    double interior_max = 0.0;
    int interior_count = 0;
    if(n > 2) {
        for(int y=1; y<n-1; ++y) {
            for(int x=1; x<n-1; ++x) {
                const double d = div[idx2(y,x,n)];
                interior_sum2 += d*d;
                interior_max = std::max(interior_max, std::abs(d));
                ++interior_count;
            }
        }
    } else {
        interior_sum2 = global_sum2;
        interior_max = global_max;
        interior_count = N;
    }

    DivergenceStats stats;
    stats.global_rms = std::sqrt(global_sum2 / std::max(1, N));
    stats.global_max = global_max;
    stats.global_mean = global_sum / std::max(1, N);
    stats.interior_rms = std::sqrt(interior_sum2 / std::max(1, interior_count));
    stats.interior_max = interior_max;
    return stats;
}

double relative_state_change(const Vec& qnew, const Vec& qold) {
    if(qnew.size() != qold.size()) {
        throw std::runtime_error("relative state change size mismatch");
    }
    Vec dq = add(qnew, qold, 1.0, -1.0);
    return norm2(dq) / std::max(1.0, norm2(qold));
}

double relative_energy_change(double enew, double eold) {
    return std::abs(enew - eold) / std::max(1.0, std::abs(eold));
}

bool update_steady_stop(int step, double q_rel_change, double energy_rel_change,
                        const RunConfig& cfg, int& steady_counter) {
    if(!cfg.enable_steady_stop || step < cfg.steady_min_steps) {
        steady_counter = 0;
        return false;
    }
    if(q_rel_change <= cfg.steady_q_rel_tol &&
       energy_rel_change <= cfg.steady_energy_rel_tol) {
        ++steady_counter;
    } else {
        steady_counter = 0;
    }
    return steady_counter >= cfg.steady_patience;
}

void write_stats_header(std::ostream& out) {
    out << "record,step,total_steps,t,energy,closure_sec,bfgs_iter,bfgs_iter_max,bfgs_converged,"
        << "newton_sec,newton_iter,gmres_iter,newton_relres,newton_absres,"
        << "q_relative_change,energy_relative_change,steady_counter,stop_reason,failure_reason,"
        << "div_int_rms,div_int_max,div_global_rms,div_global_max,div_global_mean,converged,total_seconds\n";
}

void write_stats_row(std::ostream& out, const StepStatsRecord& r) {
    out << r.record
        << "," << r.step
        << "," << r.total_steps
        << "," << r.t
        << "," << r.energy
        << "," << r.closure_sec
        << "," << r.bfgs_iter
        << "," << r.bfgs_iter_max
        << "," << r.bfgs_converged
        << "," << r.newton_sec
        << "," << r.newton_iter
        << "," << r.gmres_iter
        << "," << r.newton_relres
        << "," << r.newton_absres
        << "," << r.q_relative_change
        << "," << r.energy_relative_change
        << "," << r.steady_counter
        << "," << r.stop_reason
        << "," << r.failure_reason
        << "," << r.div.interior_rms
        << "," << r.div.interior_max
        << "," << r.div.global_rms
        << "," << r.div.global_max
        << "," << r.div.global_mean
        << "," << (r.converged ? 1 : 0)
        << "," << r.total_seconds
        << "\n";
}

std::string sanitize_path_component(const std::string& text) {
    std::string out;
    out.reserve(text.size());
    for(unsigned char ch : text) {
        if(std::isalnum(ch) || ch == '_' || ch == '-' || ch == '.') out.push_back(static_cast<char>(ch));
        else out.push_back('_');
    }
    while(!out.empty() && out.front() == '_') out.erase(out.begin());
    while(!out.empty() && out.back() == '_') out.pop_back();
    return out.empty() ? "value" : out;
}

std::string double_path_tag(double x) {
    std::ostringstream ss;
    ss << std::setprecision(12) << std::defaultfloat << x;
    return sanitize_path_component(ss.str());
}

std::string output_prefix_only(const std::string& output) {
    fs::path p(output);
    std::string name = p.filename().string();
    if(name.empty() || name == "." || name == "..") name = "trajectory_periodic_fft";
    fs::path name_path(name);
    std::string stem = name_path.stem().string();
    if(stem.empty() || stem == "." || stem == "..") stem = name;
    return sanitize_path_component(stem);
}

std::string qn_step_filename(int step) {
    std::ostringstream ss;
    ss << "qn_steps_" << std::setw(6) << std::setfill('0') << step << ".csv";
    return ss.str();
}

std::string make_ns_data_dir_name(const RunConfig& cfg, const ModelParams& P, double dt, const std::string& fft_backend) {
    std::ostringstream ss;
    ss << "NS_data"
       << "_dt_" << double_path_tag(dt)
       << "_steps_" << cfg.ntime
       << "_T_" << double_path_tag(cfg.time)
       << "_space_periodic_fourier_fft_n_" << cfg.n
       << "_backend_" << sanitize_path_component(fft_backend)
       << "_bc_periodic"
       << "_ic_" << sanitize_path_component(cfg.ic)
       << "_c02_" << double_path_tag(P.c02)
       << "_c21_" << double_path_tag(P.c21)
       << "_c22_" << double_path_tag(P.c22)
       << "_c24_" << double_path_tag(P.c24)
       << "_rhos_" << double_path_tag(P.rhos)
       << "_eta_" << double_path_tag(P.eta);
    return ss.str();
}

OutputLayout make_output_layout(const RunConfig& cfg, const ModelParams& P, double dt, const std::string& fft_backend) {
    OutputLayout layout;
    const fs::path output_dir = fs::path("release") / make_ns_data_dir_name(cfg, P, dt, fft_backend);
    std::error_code ec;
    fs::create_directories(output_dir, ec);
    if(ec) {
        throw std::runtime_error("cannot create output directory: " + output_dir.string() + " (" + ec.message() + ")");
    }

    const std::string output_prefix = output_prefix_only(cfg.output);
    const fs::path qn_steps_dir = output_dir / "qn_steps";
    fs::create_directories(qn_steps_dir, ec);
    if(ec) {
        throw std::runtime_error("cannot create qn_steps directory: " + qn_steps_dir.string() + " (" + ec.message() + ")");
    }
    layout.output_dir = output_dir.string();
    layout.output_prefix = output_prefix;
    layout.stats_output = (output_dir / (output_prefix + "_stats.csv")).string();
    layout.temp_stats_output = layout.stats_output + ".tmp";
    layout.metadata_output = (output_dir / "run_metadata.txt").string();
    layout.qn_steps_dir = qn_steps_dir.string();
    layout.qn_steps_index_output = (qn_steps_dir / "qn_steps_index.csv").string();
    return layout;
}

std::string qn_step_output_path(const OutputLayout& layout, int step) {
    return (fs::path(layout.qn_steps_dir) / qn_step_filename(step)).string();
}

void write_qn_step_file(const std::string& path, int n, double Length, int step, double t, const Vec& qv) {
    const int expected = 8*n*n;
    if(static_cast<int>(qv.size()) != expected) {
        throw std::runtime_error("qn step state length mismatch");
    }
    const std::string temp_path = path + ".tmp";
    {
        std::ofstream out(temp_path, std::ios::trunc);
        if(!out) throw std::runtime_error("cannot open qn step output: " + temp_path);
        out << std::setprecision(17);
        out << "step,t,iy,ix,x,y,q1,q2,q3,q4,q5,v1,v2,v3\n";
        for(int iy=0; iy<n; ++iy) {
            const double y = -0.5*Length + Length*iy/n;
            for(int ix=0; ix<n; ++ix) {
                const double x = -0.5*Length + Length*ix/n;
                const int k = idx2(iy, ix, n);
                out << step << "," << t << "," << iy << "," << ix << "," << x << "," << y;
                for(int comp=0; comp<8; ++comp) out << "," << qv[8*k + comp];
                out << "\n";
            }
        }
        if(!out) throw std::runtime_error("failed while writing qn step output: " + temp_path);
    }
    if(std::rename(temp_path.c_str(), path.c_str()) != 0) {
        throw std::runtime_error("cannot rename temporary qn step output to final output: " + path);
    }
}

void write_qn_steps_index_header(std::ostream& out) {
    out << "step,t,path\n";
}

void write_qn_steps_index_row(std::ostream& out, int step, double t, const std::string& path) {
    out << step << "," << t << "," << path << "\n";
}

void write_run_metadata(const std::string& path, const RunConfig& cfg, const ModelParams& P, double dt, const std::string& fft_backend, const OutputLayout& layout) {
    std::ofstream out(path, std::ios::trunc);
    if(!out) throw std::runtime_error("cannot open run metadata output: " + path);
    out << "project=BE_cpp_periodic_fft\n"
        << "n=" << cfg.n << "\n"
        << "ntime=" << cfg.ntime << "\n"
        << "time=" << cfg.time << "\n"
        << "dt=" << dt << "\n"
        << "Length=" << cfg.Length << "\n"
        << "space=periodic_fourier_fft\n"
        << "fft_backend=" << fft_backend << "\n"
        << "boundary=periodic\n"
        << "ic=" << cfg.ic << "\n"
        << "c02=" << P.c02 << "\n"
        << "c21=" << P.c21 << "\n"
        << "c22=" << P.c22 << "\n"
        << "c24=" << P.c24 << "\n"
        << "rhos=" << P.rhos << "\n"
        << "eta=" << P.eta << "\n"
        << "newton_max=" << cfg.newton_max << "\n"
        << "gmres_max=" << cfg.gmres_max << "\n"
        << "newton_tol=" << cfg.newton_tol << "\n"
        << "newton_abs_tol=" << cfg.newton_abs_tol << "\n"
        << "gmres_tol=" << cfg.gmres_tol << "\n"
        << "enable_steady_stop=" << (cfg.enable_steady_stop ? 1 : 0) << "\n"
        << "steady_q_rel_tol=" << cfg.steady_q_rel_tol << "\n"
        << "steady_energy_rel_tol=" << cfg.steady_energy_rel_tol << "\n"
        << "steady_patience=" << cfg.steady_patience << "\n"
        << "steady_min_steps=" << cfg.steady_min_steps << "\n"
        << "stop_step=" << cfg.stop_step << "\n"
        << "jvp_mode=" << cfg.jvp_mode << "\n"
        << "allow_unconverged_output=" << (cfg.allow_unconverged_output ? 1 : 0) << "\n"
        << "output_dir=" << layout.output_dir << "\n"
        << "output_prefix=" << layout.output_prefix << "\n"
        << "stats_output=" << layout.stats_output << "\n"
        << "qn_steps_dir=" << layout.qn_steps_dir << "\n"
        << "qn_steps_index_output=" << layout.qn_steps_index_output << "\n";
}

std::string get_arg(int argc, char** argv, const std::string& key, const std::string& def) {
    for(int i=1; i+1<argc; ++i) if(argv[i] == key) return argv[i+1];
    return def;
}

bool has_arg(int argc, char** argv, const std::string& key) {
    for(int i=1; i<argc; ++i) if(argv[i] == key) return true;
    return false;
}

std::string read_text_file(const std::string& path) {
    std::ifstream in(path);
    if(!in) throw std::runtime_error("cannot open config file: " + path);
    return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
}

bool json_string(const std::string& text, const std::string& key, std::string& value) {
    const std::regex r("\"" + key + "\"\\s*:\\s*\"([^\"]*)\"");
    std::smatch m;
    if(std::regex_search(text, m, r)) {
        value = m[1].str();
        return true;
    }
    return false;
}

bool json_number(const std::string& text, const std::string& key, double& value) {
    const std::regex r("\"" + key + "\"\\s*:\\s*(-?[0-9]+(?:\\.[0-9]*)?(?:[eE][+-]?[0-9]+)?)");
    std::smatch m;
    if(std::regex_search(text, m, r)) {
        value = std::stod(m[1].str());
        return true;
    }
    return false;
}

bool json_bool(const std::string& text, const std::string& key, bool& value) {
    const std::regex r("\"" + key + "\"\\s*:\\s*(true|false)");
    std::smatch m;
    if(std::regex_search(text, m, r)) {
        value = (m[1].str() == "true");
        return true;
    }
    return false;
}

void apply_config_file(RunConfig& cfg, const std::string& path) {
    const std::string text = read_text_file(path);
    double x = 0.0;
    std::string s;
    bool b = false;
    if(json_number(text, "n", x)) cfg.n = static_cast<int>(x);
    if(json_number(text, "ntime", x)) cfg.ntime = static_cast<int>(x);
    if(json_number(text, "newton_max", x)) cfg.newton_max = static_cast<int>(x);
    if(json_number(text, "gmres_max", x)) cfg.gmres_max = static_cast<int>(x);
    if(json_number(text, "print_stride", x)) cfg.print_stride = static_cast<int>(x);
    if(json_number(text, "energy_stride", x)) cfg.energy_stride = static_cast<int>(x);
    if(json_number(text, "Length", x)) cfg.Length = x;
    if(json_number(text, "time", x)) cfg.time = x;
    if(json_number(text, "newton_tol", x)) cfg.newton_tol = x;
    if(json_number(text, "newton_abs_tol", x)) cfg.newton_abs_tol = x;
    if(json_number(text, "gmres_tol", x)) cfg.gmres_tol = x;
    if(json_number(text, "steady_q_rel_tol", x)) cfg.steady_q_rel_tol = x;
    if(json_number(text, "steady_energy_rel_tol", x)) cfg.steady_energy_rel_tol = x;
    if(json_number(text, "steady_patience", x)) cfg.steady_patience = static_cast<int>(x);
    if(json_number(text, "steady_min_steps", x)) cfg.steady_min_steps = static_cast<int>(x);
    if(json_number(text, "stop_step", x)) cfg.stop_step = static_cast<int>(x);
    if(json_bool(text, "enable_steady_stop", b)) cfg.enable_steady_stop = b;
    if(json_string(text, "ic", s)) cfg.ic = s;
    if(json_string(text, "profile", s)) cfg.ic = s;
    if(json_string(text, "output", s)) cfg.output = s;
    if(json_string(text, "jvp_mode", s)) cfg.jvp_mode = s;
    if(json_bool(text, "allow_unconverged_output", b)) cfg.allow_unconverged_output = b;
}

void apply_cli(RunConfig& cfg, int argc, char** argv) {
    if(has_arg(argc, argv, "--n")) cfg.n = std::stoi(get_arg(argc, argv, "--n", std::to_string(cfg.n)));
    if(has_arg(argc, argv, "--ntime")) cfg.ntime = std::stoi(get_arg(argc, argv, "--ntime", std::to_string(cfg.ntime)));
    if(has_arg(argc, argv, "--time")) cfg.time = std::stod(get_arg(argc, argv, "--time", std::to_string(cfg.time)));
    if(has_arg(argc, argv, "--length")) cfg.Length = std::stod(get_arg(argc, argv, "--length", std::to_string(cfg.Length)));
    if(has_arg(argc, argv, "--newton-max")) cfg.newton_max = std::stoi(get_arg(argc, argv, "--newton-max", std::to_string(cfg.newton_max)));
    if(has_arg(argc, argv, "--gmres-max")) cfg.gmres_max = std::stoi(get_arg(argc, argv, "--gmres-max", std::to_string(cfg.gmres_max)));
    if(has_arg(argc, argv, "--newton-tol")) cfg.newton_tol = std::stod(get_arg(argc, argv, "--newton-tol", std::to_string(cfg.newton_tol)));
    if(has_arg(argc, argv, "--newton-abs-tol")) cfg.newton_abs_tol = std::stod(get_arg(argc, argv, "--newton-abs-tol", std::to_string(cfg.newton_abs_tol)));
    if(has_arg(argc, argv, "--gmres-tol")) cfg.gmres_tol = std::stod(get_arg(argc, argv, "--gmres-tol", std::to_string(cfg.gmres_tol)));
    if(has_arg(argc, argv, "--steady-q-rel-tol")) cfg.steady_q_rel_tol = std::stod(get_arg(argc, argv, "--steady-q-rel-tol", std::to_string(cfg.steady_q_rel_tol)));
    if(has_arg(argc, argv, "--steady-energy-rel-tol")) cfg.steady_energy_rel_tol = std::stod(get_arg(argc, argv, "--steady-energy-rel-tol", std::to_string(cfg.steady_energy_rel_tol)));
    if(has_arg(argc, argv, "--steady-patience")) cfg.steady_patience = std::stoi(get_arg(argc, argv, "--steady-patience", std::to_string(cfg.steady_patience)));
    if(has_arg(argc, argv, "--steady-min-steps")) cfg.steady_min_steps = std::stoi(get_arg(argc, argv, "--steady-min-steps", std::to_string(cfg.steady_min_steps)));
    if(has_arg(argc, argv, "--stop-step")) cfg.stop_step = std::stoi(get_arg(argc, argv, "--stop-step", std::to_string(cfg.stop_step)));
    if(has_arg(argc, argv, "--disable-steady-stop")) cfg.enable_steady_stop = false;
    if(has_arg(argc, argv, "--enable-steady-stop")) cfg.enable_steady_stop = true;
    if(has_arg(argc, argv, "--print-stride")) cfg.print_stride = std::stoi(get_arg(argc, argv, "--print-stride", std::to_string(cfg.print_stride)));
    if(has_arg(argc, argv, "--energy-stride")) cfg.energy_stride = std::stoi(get_arg(argc, argv, "--energy-stride", std::to_string(cfg.energy_stride)));
    if(has_arg(argc, argv, "--profile")) cfg.ic = get_arg(argc, argv, "--profile", cfg.ic);
    if(has_arg(argc, argv, "--ic")) cfg.ic = get_arg(argc, argv, "--ic", cfg.ic);
    if(has_arg(argc, argv, "--output")) cfg.output = get_arg(argc, argv, "--output", cfg.output);
    if(has_arg(argc, argv, "--jvp")) cfg.jvp_mode = get_arg(argc, argv, "--jvp", cfg.jvp_mode);
    if(has_arg(argc, argv, "--allow-unconverged-output")) cfg.allow_unconverged_output = true;
}

void finalize_config(RunConfig& cfg) {
    if(cfg.newton_max < 0) cfg.newton_max = 8 * cfg.n;
    if(cfg.gmres_max < 0) cfg.gmres_max = 8 * cfg.n * cfg.n;
    if(cfg.jvp_mode != "analytic" && cfg.jvp_mode != "AnalyticJacobiG") {
        throw std::runtime_error("Analytic Jacobi_G JVP is required for Newton/GMRES. Finite-difference JVP is disabled by project policy.");
    }
    cfg.jvp_mode = "analytic";
    if(cfg.newton_max < 1) throw std::runtime_error("newton_max must be positive");
    if(cfg.gmres_max < 1) throw std::runtime_error("gmres_max must be positive");
    if(cfg.newton_tol <= 0.0) throw std::runtime_error("newton_tol must be positive");
    if(cfg.newton_abs_tol < 0.0) throw std::runtime_error("newton_abs_tol must be nonnegative");
    if(cfg.gmres_tol <= 0.0) throw std::runtime_error("gmres_tol must be positive");
    if(cfg.steady_q_rel_tol <= 0.0) throw std::runtime_error("steady_q_rel_tol must be positive");
    if(cfg.steady_energy_rel_tol <= 0.0) throw std::runtime_error("steady_energy_rel_tol must be positive");
    if(cfg.steady_patience < 1) throw std::runtime_error("steady_patience must be positive");
    if(cfg.steady_min_steps < 0) throw std::runtime_error("steady_min_steps must be nonnegative");
    if(cfg.stop_step < 0) throw std::runtime_error("stop_step must be nonnegative");
}
}

int main(int argc, char** argv) {
    std::string stats_output;
    std::string temp_stats_output;
    std::ofstream stats_file;
    std::ofstream qn_steps_index_file;
    int completed_steps = 0;
    double closure_sec_total = 0.0;
    double newton_sec_total = 0.0;
    long long bfgs_iter_total = 0;
    long long newton_iter_total = 0;
    long long gmres_iter_total = 0;
    double last_energy = 0.0;
    DivergenceStats last_div;
    double last_newton_relres = 0.0;
    double last_newton_absres = 0.0;
    bool last_converged = true;
    int last_steady_counter = 0;
    std::string last_stop_reason = "not_started";
    bool run_timer_started = false;
    int run_total_steps = 0;
    double run_dt = 0.0;
    std::chrono::high_resolution_clock::time_point start;
    try {
        RunConfig cfg;
        const std::string config_path = get_arg(argc, argv, "--config", "");
        if(!config_path.empty()) apply_config_file(cfg, config_path);
        apply_cli(cfg, argc, argv);
        finalize_config(cfg);

        if(cfg.n < 2) throw std::runtime_error("n must be at least 2");
        if(cfg.ntime < 1) throw std::runtime_error("ntime must be positive");
        const double dt = cfg.time / cfg.ntime;
        run_total_steps = cfg.ntime;
        run_dt = dt;

        ModelParams P;
        SolverParams S;
        S.n = cfg.n;
        S.Length = cfg.Length;
        S.time = cfg.time;
        S.ntime = cfg.ntime;
        S.newton_max = cfg.newton_max;
        S.newton_tol = cfg.newton_tol;
        S.newton_abs_tol = cfg.newton_abs_tol;
        S.gmres_tol = cfg.gmres_tol;
        S.gmres_max = cfg.gmres_max;

        PeriodicSpectral2D D(cfg.n, cfg.Length);
        Vec q = initial_periodic(cfg.n, cfg.Length, cfg.ic);
        Vec p = zero_pressure(cfg.n);
        std::vector<Vec3> a = default_a_storage(cfg.n);
        const OutputLayout output_layout = make_output_layout(cfg, P, dt, D.backend_name());
        stats_output = output_layout.stats_output;
        temp_stats_output = output_layout.temp_stats_output;
        write_run_metadata(output_layout.metadata_output, cfg, P, dt, D.backend_name(), output_layout);
        qn_steps_index_file.open(output_layout.qn_steps_index_output, std::ios::trunc);
        if(!qn_steps_index_file) throw std::runtime_error("cannot open qn steps index output: " + output_layout.qn_steps_index_output);
        write_qn_steps_index_header(qn_steps_index_file);
        const std::string initial_qn_path = qn_step_output_path(output_layout, 0);
        write_qn_step_file(initial_qn_path, cfg.n, cfg.Length, 0, 0.0, q);
        write_qn_steps_index_row(qn_steps_index_file, 0, 0.0, initial_qn_path);
        qn_steps_index_file.flush();
        stats_file.open(temp_stats_output, std::ios::trunc);
        if(!stats_file) throw std::runtime_error("cannot open stats output: " + temp_stats_output);
        write_stats_header(stats_file);

        std::cout << "BE_cpp_periodic_fft\n";
        std::cout << "n=" << cfg.n << " ntime=" << cfg.ntime << " dt=" << dt
                  << " Length=" << cfg.Length << " ic=" << cfg.ic << "\n";
        std::cout << "newton_max=" << cfg.newton_max
                  << " gmres_max=" << cfg.gmres_max
                  << " newton_tol=" << cfg.newton_tol
                  << " newton_abs_tol=" << cfg.newton_abs_tol
                  << " jvp_mode=" << cfg.jvp_mode
                  << " fft_backend=" << D.backend_name()
                  << " allow_unconverged_output=" << (cfg.allow_unconverged_output ? 1 : 0)
                  << "\n";
        std::cout << "steady_stop=" << (cfg.enable_steady_stop ? 1 : 0)
                  << " steady_q_rel_tol=" << cfg.steady_q_rel_tol
                  << " steady_energy_rel_tol=" << cfg.steady_energy_rel_tol
                  << " steady_patience=" << cfg.steady_patience
                  << " steady_min_steps=" << cfg.steady_min_steps
                  << " stop_step=" << cfg.stop_step
                  << "\n";
        std::cout << "output_dir=" << output_layout.output_dir << "\n";
        std::cout << "stats_output=" << stats_output << "\n";
        std::cout << "qn_steps_dir=" << output_layout.qn_steps_dir << "\n";
        std::cout << "step_stats columns: step t energy closure_sec"
                  << " bfgs_iter bfgs_iter_max bfgs_converged"
                  << " newton_sec newton_iter gmres_iter newton_relres newton_absres"
                  << " q_relative_change energy_relative_change steady_counter stop_reason failure_reason"
                  << " div_int_rms div_int_max div_global_rms div_global_max div_global_mean"
                  << " converged\n";

        start = std::chrono::high_resolution_clock::now();
        run_timer_started = true;
        last_energy = total_energy_periodic(q, cfg.n, D, P).total;
        last_div = velocity_divergence_stats(q, cfg.n, D);
        StepStatsRecord initial_stats;
        initial_stats.record = "initial";
        initial_stats.step = 0;
        initial_stats.total_steps = cfg.ntime;
        initial_stats.t = 0.0;
        initial_stats.energy = last_energy;
        initial_stats.div = last_div;
        write_stats_row(stats_file, initial_stats);
        stats_file.flush();

        const int requested_steps = cfg.ntime;
        const int max_step = (cfg.stop_step > 0) ? std::min(cfg.ntime, cfg.stop_step) : cfg.ntime;
        bool stopped_early = false;
        std::string stop_reason = "completed_requested_steps";
        int steady_counter = 0;
        for(int step=1; step<=max_step && !stopped_early; ++step) {
            const auto closure_start = std::chrono::high_resolution_clock::now();
            ClosureData C = build_closure_from_state(q, cfg.n, a, step);
            const auto closure_finish = std::chrono::high_resolution_clock::now();
            const double closure_sec = std::chrono::duration<double>(closure_finish - closure_start).count();

            const auto newton_start = std::chrono::high_resolution_clock::now();
            PeriodicFullStepResult result = step_periodic_full_newton(
                q, p, C.M, C.Minv, C.m4P, C.Q4, cfg.n, D, dt, P, S);
            const auto newton_finish = std::chrono::high_resolution_clock::now();
            const double newton_sec = std::chrono::duration<double>(newton_finish - newton_start).count();
            const long long bfgs_iter_step = C.bfgs_iter_total;
            const int bfgs_iter_max_step = C.bfgs_iter_max;
            const int bfgs_converged_step = C.bfgs_converged_count;
            closure_sec_total += closure_sec;
            newton_sec_total += newton_sec;
            bfgs_iter_total += bfgs_iter_step;
            newton_iter_total += result.newton_iter;
            gmres_iter_total += result.gmres_iter;
            last_newton_relres = result.final_relative_residual;
            last_newton_absres = result.final_residual_norm;
            last_converged = result.converged;
            if(!result.converged && !cfg.allow_unconverged_output) {
                if(!result.qnew.empty()) {
                    last_energy = total_energy_periodic(result.qnew, cfg.n, D, P).total;
                    last_div = velocity_divergence_stats(result.qnew, cfg.n, D);
                }
                StepStatsRecord failed_stats;
                failed_stats.record = "failed_step";
                failed_stats.step = step;
                failed_stats.total_steps = cfg.ntime;
                failed_stats.t = step*dt;
                failed_stats.energy = last_energy;
                failed_stats.closure_sec = closure_sec;
                failed_stats.bfgs_iter = bfgs_iter_step;
                failed_stats.bfgs_iter_max = bfgs_iter_max_step;
                failed_stats.bfgs_converged = bfgs_converged_step;
                failed_stats.newton_sec = newton_sec;
                failed_stats.newton_iter = result.newton_iter;
                failed_stats.gmres_iter = result.gmres_iter;
                failed_stats.newton_relres = result.final_relative_residual;
                failed_stats.newton_absres = result.final_residual_norm;
                failed_stats.steady_counter = steady_counter;
                failed_stats.stop_reason = "nonconvergence";
                failed_stats.failure_reason = result.failure_reason.empty() ? "newton_failed" : result.failure_reason;
                failed_stats.div = last_div;
                failed_stats.converged = false;
                last_steady_counter = steady_counter;
                last_stop_reason = "nonconvergence";
                write_stats_row(stats_file, failed_stats);
                stats_file.flush();
                std::ostringstream msg;
                msg << "Newton failed to converge at step " << step << "/" << cfg.ntime
                    << " with final_relative_residual=" << result.final_relative_residual
                    << " final_residual_norm=" << result.final_residual_norm
                    << " newton_max=" << cfg.newton_max
                    << " newton_tol=" << cfg.newton_tol
                    << " newton_abs_tol=" << cfg.newton_abs_tol
                    << " gmres_converged=" << (result.gmres_converged ? 1 : 0)
                    << " last_gmres_relres=" << result.last_gmres_relres
                    << " failure_reason=" << (result.failure_reason.empty() ? "newton_failed" : result.failure_reason)
                    << ". Refusing to save unconverged output; pass --allow-unconverged-output to override.";
                throw std::runtime_error(msg.str());
            }
            const double previous_energy = last_energy;
            const double q_rel_change = relative_state_change(result.qnew, q);
            const double next_energy = total_energy_periodic(result.qnew, cfg.n, D, P).total;
            const double energy_rel_change = relative_energy_change(next_energy, previous_energy);
            const bool steady_now = update_steady_stop(step, q_rel_change, energy_rel_change, cfg, steady_counter);
            if(steady_now) {
                stopped_early = true;
                stop_reason = "steady_state";
            }

            q = std::move(result.qnew);
            p = std::move(result.pnew);
            a = std::move(C.a);
            const std::string qn_path = qn_step_output_path(output_layout, step);
            write_qn_step_file(qn_path, cfg.n, cfg.Length, step, step*dt, q);
            write_qn_steps_index_row(qn_steps_index_file, step, step*dt, qn_path);
            qn_steps_index_file.flush();
            completed_steps = step;
            last_steady_counter = steady_counter;
            last_stop_reason = stop_reason;
            last_energy = next_energy;
            last_div = velocity_divergence_stats(q, cfg.n, D);

            StepStatsRecord step_stats;
            step_stats.record = "step";
            step_stats.step = step;
            step_stats.total_steps = cfg.ntime;
            step_stats.t = step*dt;
            step_stats.energy = last_energy;
            step_stats.closure_sec = closure_sec;
            step_stats.bfgs_iter = bfgs_iter_step;
            step_stats.bfgs_iter_max = bfgs_iter_max_step;
            step_stats.bfgs_converged = bfgs_converged_step;
            step_stats.newton_sec = newton_sec;
            step_stats.newton_iter = result.newton_iter;
            step_stats.gmres_iter = result.gmres_iter;
            step_stats.newton_relres = result.final_relative_residual;
            step_stats.newton_absres = result.final_residual_norm;
            step_stats.q_relative_change = q_rel_change;
            step_stats.energy_relative_change = energy_rel_change;
            step_stats.steady_counter = steady_counter;
            step_stats.stop_reason = steady_now ? "steady_state" : "running";
            step_stats.failure_reason = result.failure_reason;
            step_stats.div = last_div;
            step_stats.converged = result.converged;
            write_stats_row(stats_file, step_stats);
            stats_file.flush();

            const bool print_now = cfg.print_stride > 0 && (step == 1 || step == cfg.ntime || step % cfg.print_stride == 0);
            if(print_now) {
                std::cout << "step_stats"
                          << " step=" << step << "/" << cfg.ntime
                          << " t=" << step*dt
                          << " energy=" << last_energy
                          << " closure_sec=" << closure_sec
                          << " bfgs_iter=" << bfgs_iter_step
                          << " bfgs_iter_max=" << bfgs_iter_max_step
                          << " bfgs_converged=" << bfgs_converged_step
                          << " newton_sec=" << newton_sec
                          << " newton_iter=" << result.newton_iter
                          << " gmres_iter=" << result.gmres_iter
                          << " newton_relres=" << result.final_relative_residual
                          << " newton_absres=" << result.final_residual_norm
                          << " q_rel=" << q_rel_change
                          << " energy_rel=" << energy_rel_change
                          << " steady_counter=" << steady_counter
                          << " stop_reason=" << (steady_now ? "steady_state" : "running")
                          << " failure_reason=" << result.failure_reason
                          << " div_int_rms=" << last_div.interior_rms
                          << " div_int_max=" << last_div.interior_max
                          << " div_global_rms=" << last_div.global_rms
                          << " div_global_max=" << last_div.global_max
                          << " div_global_mean=" << last_div.global_mean
                          << " converged=" << (result.converged ? 1 : 0)
                          << "\n";
            }
        }
        if(!stopped_early && max_step < requested_steps) {
            stopped_early = true;
            stop_reason = "stop_step";
            std::cout << "Stopped early at step " << completed_steps << "/" << requested_steps
                      << " because stop_step=" << cfg.stop_step << " was set.\n";
        }
        if(stopped_early && stop_reason == "steady_state") {
            std::cout << "Steady stop at step " << completed_steps << "/" << requested_steps
                      << " t=" << completed_steps*dt
                      << " consecutive=" << steady_counter << ".\n";
        }
        last_steady_counter = steady_counter;
        last_stop_reason = stop_reason;
        if(qn_steps_index_file.is_open()) qn_steps_index_file.close();
        const auto finish = std::chrono::high_resolution_clock::now();
        std::chrono::duration<double> elapsed = finish - start;
        StepStatsRecord summary_stats;
        summary_stats.record = "summary";
        summary_stats.step = completed_steps;
        summary_stats.total_steps = cfg.ntime;
        summary_stats.t = completed_steps * dt;
        summary_stats.energy = last_energy;
        summary_stats.closure_sec = closure_sec_total;
        summary_stats.bfgs_iter = bfgs_iter_total;
        summary_stats.newton_sec = newton_sec_total;
        summary_stats.newton_iter = newton_iter_total;
        summary_stats.gmres_iter = gmres_iter_total;
        summary_stats.newton_relres = last_newton_relres;
        summary_stats.newton_absres = last_newton_absres;
        summary_stats.steady_counter = steady_counter;
        summary_stats.stop_reason = stop_reason;
        summary_stats.div = last_div;
        summary_stats.converged = last_converged;
        summary_stats.total_seconds = elapsed.count();
        write_stats_row(stats_file, summary_stats);
        stats_file.close();
        if(std::rename(temp_stats_output.c_str(), stats_output.c_str()) != 0) {
            throw std::runtime_error("cannot rename temporary stats output to final output: " + stats_output);
        }
        temp_stats_output.clear();

        std::cout << "run_summary"
                  << " steps=" << completed_steps << "/" << cfg.ntime
                  << " energy=" << last_energy
                  << " closure_sec_total=" << closure_sec_total
                  << " bfgs_iter_total=" << bfgs_iter_total
                  << " newton_sec_total=" << newton_sec_total
                  << " newton_iter_total=" << newton_iter_total
                  << " gmres_iter_total=" << gmres_iter_total
                  << " stopped_early=" << (stopped_early ? 1 : 0)
                  << " stop_reason=" << stop_reason
                  << " steady_counter=" << steady_counter
                  << " div_int_rms=" << last_div.interior_rms
                  << " div_int_max=" << last_div.interior_max
                  << " div_global_rms=" << last_div.global_rms
                  << " div_global_max=" << last_div.global_max
                  << " div_global_mean=" << last_div.global_mean
                  << " total_seconds=" << elapsed.count()
                  << "\n";
        std::cout << "Saved " << stats_output << "\n";
        std::cout << "Saved " << output_layout.qn_steps_index_output << "\n";
        std::cout << "Total seconds: " << elapsed.count() << "\n";
        return 0;
    } catch(const std::exception& e) {
        if(stats_file.is_open()) {
            StepStatsRecord summary_stats;
            summary_stats.record = "summary";
            summary_stats.step = completed_steps;
            summary_stats.total_steps = run_total_steps;
            summary_stats.t = completed_steps * run_dt;
            summary_stats.energy = last_energy;
            summary_stats.closure_sec = closure_sec_total;
            summary_stats.bfgs_iter = bfgs_iter_total;
            summary_stats.newton_sec = newton_sec_total;
            summary_stats.newton_iter = newton_iter_total;
            summary_stats.gmres_iter = gmres_iter_total;
            summary_stats.newton_relres = last_newton_relres;
            summary_stats.newton_absres = last_newton_absres;
            summary_stats.steady_counter = last_steady_counter;
            summary_stats.stop_reason = last_stop_reason;
            summary_stats.div = last_div;
            summary_stats.converged = last_converged;
            if(run_timer_started) {
                const auto finish = std::chrono::high_resolution_clock::now();
                summary_stats.total_seconds = std::chrono::duration<double>(finish - start).count();
            }
            write_stats_row(stats_file, summary_stats);
            stats_file.close();
        }
        if(qn_steps_index_file.is_open()) qn_steps_index_file.close();
        if(!temp_stats_output.empty()) {
            std::rename(temp_stats_output.c_str(), stats_output.c_str());
            std::cerr << "Saved partial stats " << stats_output << "\n";
        }
        std::cerr << "be_periodic_fft error: " << e.what() << "\n";
        return 1;
    }
}
