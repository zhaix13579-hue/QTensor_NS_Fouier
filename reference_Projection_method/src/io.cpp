#include "io.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace qtensor {
namespace {

// ====== MATLAB v5 MAT 文件写入内部工具 ======

constexpr std::uint32_t kMiInt8 = 1;
constexpr std::uint32_t kMiInt32 = 5;
constexpr std::uint32_t kMiUInt32 = 6;
constexpr std::uint32_t kMiDouble = 9;
constexpr std::uint32_t kMiMatrix = 14;
constexpr std::uint32_t kMxDoubleClass = 6;

void append_u32(std::vector<unsigned char>& out, std::uint32_t value) {
    out.push_back(static_cast<unsigned char>(value & 0xffu));
    out.push_back(static_cast<unsigned char>((value >> 8) & 0xffu));
    out.push_back(static_cast<unsigned char>((value >> 16) & 0xffu));
    out.push_back(static_cast<unsigned char>((value >> 24) & 0xffu));
}

void append_i32(std::vector<unsigned char>& out, std::int32_t value) {
    append_u32(out, static_cast<std::uint32_t>(value));
}

void append_u64(std::vector<unsigned char>& out, std::uint64_t value) {
    for (int i = 0; i < 8; ++i) {
        out.push_back(static_cast<unsigned char>((value >> (8 * i)) & 0xffu));
    }
}

void append_double(std::vector<unsigned char>& out, double value) {
    static_assert(sizeof(double) == sizeof(std::uint64_t), "double must be 64-bit");
    std::uint64_t raw = 0;
    std::memcpy(&raw, &value, sizeof(double));
    append_u64(out, raw);
}

void append_bytes(std::vector<unsigned char>& out, const unsigned char* data, std::size_t size) {
    out.insert(out.end(), data, data + size);
}

void append_padding(std::vector<unsigned char>& out, std::size_t used_bytes) {
    const std::size_t pad = (8 - (used_bytes % 8)) % 8;
    out.insert(out.end(), pad, 0);
}

void append_tag(std::vector<unsigned char>& out, std::uint32_t type, std::uint32_t bytes) {
    append_u32(out, type);
    append_u32(out, bytes);
}

std::vector<unsigned char> build_double_matrix_bytes(const std::string& name,
                                                     std::size_t rows,
                                                     std::size_t cols,
                                                     const double* data) {
    std::vector<unsigned char> body;

    append_tag(body, kMiUInt32, 8);
    append_u32(body, kMxDoubleClass);
    append_u32(body, 0u);

    append_tag(body, kMiInt32, 8);
    append_i32(body, static_cast<std::int32_t>(rows));
    append_i32(body, static_cast<std::int32_t>(cols));

    append_tag(body, kMiInt8, static_cast<std::uint32_t>(name.size()));
    append_bytes(body, reinterpret_cast<const unsigned char*>(name.data()), name.size());
    append_padding(body, 8 + name.size());

    const std::size_t data_bytes = rows * cols * sizeof(double);
    append_tag(body, kMiDouble, static_cast<std::uint32_t>(data_bytes));
    for (std::size_t i = 0; i < rows * cols; ++i) {
        append_double(body, data[i]);
    }
    append_padding(body, 8 + data_bytes);

    return body;
}

}  // namespace

// ====== MAT 写入 ======

void write_qn_step_mat_v5(const std::filesystem::path& path,
                          const Eigen::VectorXd& qn,
                          int step,
                          double t) {
    std::filesystem::create_directories(path.parent_path());

    std::ofstream out(path, std::ios::binary);
    if (!out) {
        throw std::runtime_error("Failed to open MAT file for writing: " + path.string());
    }

    std::array<char, 128> header{};
    const std::string text = "MATLAB 5.0 MAT-file, Created by C++/Eigen qn history";
    std::fill(header.begin(), header.end(), ' ');
    std::copy(text.begin(), text.end(), header.begin());
    header[124] = 0;
    header[125] = 1;
    header[126] = 'I';
    header[127] = 'M';
    out.write(header.data(), static_cast<std::streamsize>(header.size()));

    const auto emit = [&](const std::string& name,
                          std::size_t rows,
                          std::size_t cols,
                          const double* data) {
        const std::vector<unsigned char> body = build_double_matrix_bytes(name, rows, cols, data);
        const std::uint32_t body_bytes = static_cast<std::uint32_t>(body.size());
        out.put(static_cast<char>(kMiMatrix & 0xffu));
        out.put(static_cast<char>((kMiMatrix >> 8) & 0xffu));
        out.put(static_cast<char>((kMiMatrix >> 16) & 0xffu));
        out.put(static_cast<char>((kMiMatrix >> 24) & 0xffu));
        out.put(static_cast<char>(body_bytes & 0xffu));
        out.put(static_cast<char>((body_bytes >> 8) & 0xffu));
        out.put(static_cast<char>((body_bytes >> 16) & 0xffu));
        out.put(static_cast<char>((body_bytes >> 24) & 0xffu));
        out.write(reinterpret_cast<const char*>(body.data()),
                  static_cast<std::streamsize>(body.size()));
    };

    emit("qn", static_cast<std::size_t>(qn.size()), 1, qn.data());
    const double step_value = static_cast<double>(step);
    emit("step", 1, 1, &step_value);
    emit("t", 1, 1, &t);
}

void write_qn_history_index(const std::filesystem::path& dir,
                            int final_step,
                            int ndigits,
                            double dt,
                            double final_time,
                            int vector_length,
                            int disc_n,
                            int requested_nt) {
    std::filesystem::create_directories(dir);

    {
        std::ofstream out(dir / "qn_step_index.csv");
        if (!out) {
            throw std::runtime_error("Failed to open qn history index CSV for writing.");
        }
        out << "step,time,file\n";
        out << std::setprecision(17);
        for (int step = 0; step <= final_step; ++step) {
            out << step << "," << step * dt << "," << qn_step_filename(dir, step, ndigits).filename().string()
                << "\n";
        }
    }

    {
        std::ofstream out(dir / "qn_step_index.txt");
        if (!out) {
            throw std::runtime_error("Failed to open qn history index text file for writing.");
        }
        out << "description=Time history of qn for Q-tensor eigenvalue/eigenvector post-processing.\n";
        out << "layout=Each qn_step file contains qn, step, and t for one time level, including step = 0.\n";
        out << "vector_length=" << vector_length << "\n";
        out << "num_time_levels=" << (final_step + 1) << "\n";
        out << "Nt=" << requested_nt << "\n";
        out << "dt=" << std::setprecision(17) << dt << "\n";
        out << "final_time=" << final_time << "\n";
        out << "disc_n=" << disc_n << "\n";
        out << "final_step=" << final_step << "\n";
        out << "file_pattern=qn_step_%0" << ndigits << "d.mat\n";
    }
}

std::filesystem::path qn_step_filename(const std::filesystem::path& dir,
                                       int step,
                                       int ndigits) {
    std::ostringstream ss;
    ss << "qn_step_" << std::setw(ndigits) << std::setfill('0') << step << ".mat";
    return dir / ss.str();
}

int qn_history_digits(int Nt) {
    int digits = 1;
    int value = Nt;
    while (value >= 10) {
        value /= 10;
        ++digits;
    }
    return std::max(6, digits);
}

// ====== CSV 输出 ======

void write_vector_csv(const std::filesystem::path& path,
                      const Eigen::VectorXd& values,
                      const std::string& header) {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("Failed to open output file: " + path.string());
    }
    out << header << "\n";
    out << std::setprecision(17);
    for (int i = 0; i < values.size(); ++i) {
        out << i << "," << values(i) << "\n";
    }
}

void write_q_csv(const std::filesystem::path& path, const Eigen::VectorXd& q) {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("Failed to open output file: " + path.string());
    }
    out << "node,q1,q2,q3,q4,q5\n";
    out << std::setprecision(17);
    const int ngrid = static_cast<int>(q.size()) / 5;
    for (int k = 0; k < ngrid; ++k) {
        out << k;
        for (int a = 0; a < 5; ++a) {
            out << "," << q(5 * k + a);
        }
        out << "\n";
    }
}

std::filesystem::path m_eigenvalue_step_filename(const std::filesystem::path& dir,
                                                 int step,
                                                 int ndigits) {
    std::ostringstream ss;
    ss << "m_eigenvalues_step_" << std::setw(ndigits) << std::setfill('0') << step
       << ".csv";
    return dir / ss.str();
}

void write_m_eigenvalue_step_csv(const std::filesystem::path& path,
                                 const Eigen::MatrixXd& eigenvalues,
                                 int step,
                                 double t) {
    if (eigenvalues.rows() != 5) {
        throw std::invalid_argument("M eigenvalue table must have size 5-by-Ngrid.");
    }

    std::filesystem::create_directories(path.parent_path());
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("Failed to open output file: " + path.string());
    }

    out << "node,step,time,lambda1,lambda2,lambda3,lambda4,lambda5\n";
    out << std::setprecision(17);
    for (int k = 0; k < eigenvalues.cols(); ++k) {
        out << k << "," << step << "," << t;
        for (int a = 0; a < eigenvalues.rows(); ++a) {
            out << "," << eigenvalues(a, k);
        }
        out << "\n";
    }
}

void write_m_eigenvalue_history_index(const std::filesystem::path& dir,
                                      int final_step,
                                      int ndigits,
                                      double dt,
                                      double final_time,
                                      int ngrid,
                                      int disc_n,
                                      int requested_nt) {
    std::filesystem::create_directories(dir);

    {
        std::ofstream out(dir / "m_eigenvalue_step_index.csv");
        if (!out) {
            throw std::runtime_error("Failed to open M eigenvalue history index CSV.");
        }
        out << "step,time,file\n";
        out << std::setprecision(17);
        for (int step = 1; step <= final_step; ++step) {
            out << step << "," << step * dt << ","
                << m_eigenvalue_step_filename(dir, step, ndigits).filename().string() << "\n";
        }
    }

    {
        std::ofstream out(dir / "m_eigenvalue_step_index.txt");
        if (!out) {
            throw std::runtime_error("Failed to open M eigenvalue history index text file.");
        }
        out << "description=Time history of per-node eigenvalues of each local 5-by-5 mobility block M.\n";
        out << "layout=Each CSV stores one time step; eigenvalues are sorted ascending by Eigen.\n";
        out << "num_time_levels=" << final_step << "\n";
        out << "Nt=" << requested_nt << "\n";
        out << "dt=" << std::setprecision(17) << dt << "\n";
        out << "final_time=" << final_time << "\n";
        out << "disc_n=" << disc_n << "\n";
        out << "ngrid=" << ngrid << "\n";
        out << "final_step=" << final_step << "\n";
        out << "file_pattern=m_eigenvalues_step_%0" << ndigits << "d.csv\n";
    }
}

void write_step_stats_csv(const std::filesystem::path& path, const ReferenceStats& stats) {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("Failed to open output file: " + path.string());
    }
    out << "step,step_seconds,nnewton,nlinear,assembly_seconds,m4tensor_seconds,"
           "newton_solve_seconds,non_mobility_seconds,m4tensor_calls,"
           "m4tensor_bfgs_iter_total,m4tensor_line_search_steps_total,m4tensor_wall_max,"
           "m4tensor_iter_mean,m4tensor_iter_max,projection_count,newton_initial_residual,"
           "newton_final_residual,newton_relative_residual,newton_converged,"
           "q_relative_change,energy_relative_change,parallel_workers,operator_workers\n";
    out << std::setprecision(17);
    for (int i = 0; i < stats.step_seconds.size(); ++i) {
        out << (i + 1) << "," << stats.step_seconds(i) << "," << stats.nnewton(i) << ","
            << stats.nlinear(i) << "," << stats.assembly_seconds(i) << ","
            << stats.m4tensor_seconds(i) << "," << stats.newton_solve_seconds(i) << ","
            << stats.non_mobility_seconds(i) << "," << stats.m4tensor_calls(i) << ","
            << stats.m4tensor_iter_total(i) << ","
            << stats.m4tensor_line_search_steps_total(i) << ","
            << stats.m4tensor_wall_max(i) << ","
            << stats.m4tensor_iter_mean(i) << "," << stats.m4tensor_iter_max(i) << ","
            << stats.projection_count(i) << "," << stats.newton_initial_residual(i) << ","
            << stats.newton_final_residual(i) << "," << stats.newton_relative_residual(i)
            << "," << stats.newton_converged(i) << "," << stats.q_relative_change(i)
            << "," << stats.energy_relative_change(i) << ","
            << stats.parallel_worker_count(i) << "," << stats.operator_worker_count(i)
            << "\n";
    }
}

}  // namespace qtensor
