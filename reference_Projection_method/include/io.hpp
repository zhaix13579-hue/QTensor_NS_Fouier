#pragma once

#include "types.hpp"
#include <Eigen/Dense>
#include <filesystem>
#include <vector>

namespace qtensor {

// MAT 文件写入（MATLAB v5 格式）
void write_qn_step_mat_v5(const std::filesystem::path& path,
                          const Eigen::VectorXd& qn,
                          int step,
                          double t);

void write_qn_history_index(const std::filesystem::path& dir,
                            int final_step,
                            int ndigits,
                            double dt,
                            double final_time,
                            int vector_length,
                            int disc_n,
                            int requested_nt);

std::filesystem::path qn_step_filename(const std::filesystem::path& dir,
                                       int step,
                                       int ndigits);

int qn_history_digits(int Nt);

// CSV 输出函数
void write_vector_csv(const std::filesystem::path& path,
                      const Eigen::VectorXd& values,
                      const std::string& header);

void write_q_csv(const std::filesystem::path& path, const Eigen::VectorXd& q);

std::filesystem::path m_eigenvalue_step_filename(const std::filesystem::path& dir,
                                                 int step,
                                                 int ndigits);

void write_m_eigenvalue_step_csv(const std::filesystem::path& path,
                                 const Eigen::MatrixXd& eigenvalues,
                                 int step,
                                 double t);

void write_m_eigenvalue_history_index(const std::filesystem::path& dir,
                                      int final_step,
                                      int ndigits,
                                      double dt,
                                      double final_time,
                                      int ngrid,
                                      int disc_n,
                                      int requested_nt);

void write_step_stats_csv(const std::filesystem::path& path,
                          const ReferenceStats& stats);

}  // namespace qtensor
