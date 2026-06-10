#include "derivatives.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

using namespace be;

namespace {
constexpr double PI = 3.141592653589793238462643383279502884;

int id(int y, int x, int n) {
    return y*n + x;
}

double max_abs_diff(const Vec& a, const Vec& b) {
    double err = 0.0;
    for(size_t i=0; i<a.size(); ++i) err = std::max(err, std::abs(a[i]-b[i]));
    return err;
}

double rel_l2_diff(const Vec& a, const Vec& b) {
    Vec d(a.size());
    for(size_t i=0; i<a.size(); ++i) d[i] = a[i]-b[i];
    return norm2(d) / std::max(1.0, norm2(b));
}

bool check_field(const std::string& name, const Vec& got, const Vec& want, double abs_tol, double rel_tol) {
    const double abs_err = max_abs_diff(got, want);
    const double rel_err = rel_l2_diff(got, want);
    std::cout << name << " max_abs=" << abs_err << " rel_l2=" << rel_err << "\n";
    return abs_err <= abs_tol || rel_err <= rel_tol;
}

bool test_periodic_derivatives() {
    const int n = 16;
    const double L = 2.0*PI;
    PeriodicSpectral2D D(n, L);
    const auto nodes = D.nodes();

    Vec f(n*n), fx(n*n), fy(n*n), fxx(n*n), fxy(n*n), fyy(n*n);
    for(int y=0; y<n; ++y) {
        for(int x=0; x<n; ++x) {
            const double X = nodes[x];
            const double Y = nodes[y];
            const double A = 2.0*X + 3.0*Y;
            const double B = 3.0*X - Y;
            const int k = id(y, x, n);
            f[k] = std::sin(A) + 0.5*std::cos(B);
            fx[k] = 2.0*std::cos(A) - 1.5*std::sin(B);
            fy[k] = 3.0*std::cos(A) + 0.5*std::sin(B);
            fxx[k] = -4.0*std::sin(A) - 4.5*std::cos(B);
            fxy[k] = -6.0*std::sin(A) + 1.5*std::cos(B);
            fyy[k] = -9.0*std::sin(A) - 0.5*std::cos(B);
        }
    }

    const auto R = D.all(f);
    bool ok = true;
    ok = check_field("periodic fx", R.fx, fx, 1e-10, 1e-10) && ok;
    ok = check_field("periodic fy", R.fy, fy, 1e-10, 1e-10) && ok;
    ok = check_field("periodic fxx", R.fxx, fxx, 1e-10, 1e-10) && ok;
    ok = check_field("periodic fxy", R.fxy, fxy, 1e-10, 1e-10) && ok;
    ok = check_field("periodic fyy", R.fyy, fyy, 1e-10, 1e-10) && ok;
    return ok;
}

}

int main() {
    bool ok = true;
    ok = test_periodic_derivatives() && ok;
    if(!ok) {
        std::cerr << "derivative comparison failed\n";
        return 1;
    }
    std::cout << "derivative comparison passed\n";
    return 0;
}
