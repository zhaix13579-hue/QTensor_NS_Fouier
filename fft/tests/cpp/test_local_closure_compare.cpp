#include "closure.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

using namespace be;

namespace {
constexpr int kSkip = 77;

bool read_vec(std::istream& in, double* values, int count) {
    for(int i=0; i<count; ++i) {
        if(!(in >> values[i])) return false;
    }
    return true;
}

double max_abs_mat(const Mat5& got, const double* want) {
    double err = 0.0;
    for(int i=0; i<25; ++i) err = std::max(err, std::abs(got[i]-want[i]));
    return err;
}

double rel_l2_mat(const Mat5& got, const double* want) {
    double num = 0.0;
    double den = 0.0;
    for(int i=0; i<25; ++i) {
        const double d = got[i] - want[i];
        num += d*d;
        den += want[i]*want[i];
    }
    return std::sqrt(num) / std::max(1.0, std::sqrt(den));
}

bool check_mat(const std::string& name, const Mat5& got, const double* want, double abs_tol, double rel_tol) {
    const double abs_err = max_abs_mat(got, want);
    const double rel_err = rel_l2_mat(got, want);
    std::cout << name << " max_abs=" << abs_err << " rel_l2=" << rel_err << "\n";
    return abs_err <= abs_tol || rel_err <= rel_tol;
}

bool check_a(const Vec3& got, const double* want, double tol) {
    double err = 0.0;
    for(int i=0; i<3; ++i) err = std::max(err, std::abs(got[i]-want[i]));
    std::cout << "a max_abs=" << err << "\n";
    return err <= tol;
}
}

int main(int argc, char** argv) {
    const std::string path = argc > 1 ? argv[1] : "tests/data/local_closure_reference.txt";
    constexpr double a_tol = 2e-7;
    constexpr double matrix_abs_tol = 2e-7;
    constexpr double matrix_rel_tol = 1e-7;
    std::ifstream in(path);
    if(!in) {
        std::cerr << "reference file not found: " << path << "\n";
        return kSkip;
    }

    int num = 0;
    in >> num;
    if(num <= 0) {
        std::cerr << "invalid local closure reference count\n";
        return 1;
    }

    double worst_abs = 0.0;
    double worst_rel = 0.0;
    bool ok = true;
    for(int sample=0; sample<num; ++sample) {
        double q[5], a_ref[3], M_ref[25], Minv_ref[25], m4P_ref[25], Q4_ref[25];
        if(!read_vec(in, q, 5) || !read_vec(in, a_ref, 3) ||
           !read_vec(in, M_ref, 25) || !read_vec(in, Minv_ref, 25) ||
           !read_vec(in, m4P_ref, 25) || !read_vec(in, Q4_ref, 25)) {
            std::cerr << "truncated reference row at sample " << sample << "\n";
            return 1;
        }

        Vec qv(8, 0.0);
        for(int i=0; i<5; ++i) qv[i] = q[i];
        const auto C = build_closure_from_state(qv, 1, default_a_storage(1), 1);

        std::cout << "sample " << sample << "\n";
        ok = check_a(C.a[0], a_ref, a_tol) && ok;
        ok = check_mat("M", C.M.block[0], M_ref, matrix_abs_tol, matrix_rel_tol) && ok;
        ok = check_mat("M_inv", C.Minv.block[0], Minv_ref, matrix_abs_tol, matrix_rel_tol) && ok;
        ok = check_mat("m4P", C.m4P.block[0], m4P_ref, matrix_abs_tol, matrix_rel_tol) && ok;
        ok = check_mat("Q4", C.Q4.block[0], Q4_ref, matrix_abs_tol, matrix_rel_tol) && ok;

        worst_abs = std::max({worst_abs,
                              max_abs_mat(C.M.block[0], M_ref),
                              max_abs_mat(C.Minv.block[0], Minv_ref),
                              max_abs_mat(C.m4P.block[0], m4P_ref),
                              max_abs_mat(C.Q4.block[0], Q4_ref)});
        worst_rel = std::max({worst_rel,
                              rel_l2_mat(C.M.block[0], M_ref),
                              rel_l2_mat(C.Minv.block[0], Minv_ref),
                              rel_l2_mat(C.m4P.block[0], m4P_ref),
                              rel_l2_mat(C.Q4.block[0], Q4_ref)});
    }

    std::cout << "local closure worst max_abs=" << worst_abs << " worst rel_l2=" << worst_rel << "\n";
    if(!ok) {
        std::cerr << "local closure comparison failed\n";
        return 1;
    }
    std::cout << "local closure comparison passed\n";
    return 0;
}
