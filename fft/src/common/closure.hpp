#pragma once
#include "bfgs_line_search.hpp"
#include <array>
#include <vector>
#include <string>

namespace be {
struct Block5Field { int n=0, N=0; std::vector<Mat5> block; };
struct ClosureData {
    Block5Field M, Minv, m4P, Q4;
    std::vector<Vec3> a;
    std::vector<double> M_eigs, Minv_eigs;
    long long bfgs_iter_total = 0;
    int bfgs_iter_max = 0;
    int bfgs_converged_count = 0;
};

void closure_basis_matrices(Mat5& X1,Mat5& X2,Mat5& X3,Mat5& X4,Mat5& X5,Mat5& X6);
Mat5 block5_apply_single(const Mat5& A, const Mat5& B); // alias for mul5
void block5_matvec(const Block5Field& A, const Vec& x5, Vec& y5);
ClosureData build_closure_from_state(const Vec& qv, int n, const std::vector<Vec3>& a_prev, int iter_time);
std::vector<Vec3> default_a_storage(int n);
}
