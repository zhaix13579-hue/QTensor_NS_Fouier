#pragma once
#include "closure.hpp"
#include "derivatives.hpp"
#include "gmres.hpp"
#include <string>

namespace be {
struct ModelParams { double c02=13.111739244, c21=1.6e-3, c22=2.0e-3, c24=1.5e-3, rhos=1.0, eta=1.0; };
struct SolverParams { int n=16; double Length=2.0; double time=0.02; int ntime=20; int newton_max=30; double newton_tol=1e-6; double newton_abs_tol=0.0; double gmres_tol=1e-6; int gmres_max=80; bool verbose=false; };
struct PeriodicFullStepResult {
    Vec q_tilde;
    Vec qnew;
    Vec pnew;
    int newton_iter=0;
    int gmres_iter=0;
    bool converged=false;
    bool gmres_converged=true;
    double last_gmres_relres=0.0;
    std::string failure_reason;
    double initial_residual_norm=0.0;
    double final_residual_norm=0.0;
    double final_relative_residual=0.0;
};
struct PeriodicEnergyComponents {
    double kinetic=0.0;
    double entropy=0.0;
    double bulk=0.0;
    double elastic_c21=0.0;
    double elastic_c22=0.0;
    double elastic_c24=0.0;
    double total=0.0;
};

Vec initial_periodic(int n, double Length, const std::string& profile);
Vec zero_pressure(int n);

Vec q_only5(const Vec& qv, int n);
void write_q_only5(Vec& qv, const Vec& q5, int n);
Vec nu_plus_basic(const Vec& q5, int n, const Derivative2D& D, const ModelParams& P);
Vec nu_minus_basic(const Vec& qv, int n, const Derivative2D& D, const ModelParams& P);
Vec compute_kappa_t_n_projection_periodic(const Vec& qnew, const Vec& qold, const Block5Field& B, int n, const PeriodicSpectral2D& D);
Vec compute_div_n_mu_s_periodic(const Vec& qold, const Vec& mu, const Block5Field& B, int n, const PeriodicSpectral2D& D);
Vec compute_div_kappa_m4_periodic(const Vec& qnew, const Vec& qold, const Block5Field& B, int n, const PeriodicSpectral2D& D);
Vec compute_b_left_periodic(const Vec& qnew, const Vec& qold, const Block5Field& M, const Block5Field& m4P, const Block5Field& Q4, int n, const PeriodicSpectral2D& D, double dt, const ModelParams& P);
Vec compute_b_right_periodic(const Vec& qold, const Vec& p, const Block5Field& M, const Block5Field& m4P, int n, const PeriodicSpectral2D& D, double dt, const ModelParams& P);
Vec compute_full_residual_periodic(const Vec& qnew, const Vec& qold, const Vec& p, const Block5Field& M, const Block5Field& m4P, const Block5Field& Q4, int n, const PeriodicSpectral2D& D, double dt, const ModelParams& P);
Vec analytic_jacobi_g_periodic(const Vec& w, const Vec& qnew, const Vec& qold, const Block5Field& M, const Block5Field& m4P, const Block5Field& Q4, int n, const PeriodicSpectral2D& D, double dt, const ModelParams& P);
PeriodicEnergyComponents total_energy_periodic_from_derivatives(const Vec& qv, const Vec& qx, const Vec& qy, int n, double Length, const ModelParams& P);
PeriodicEnergyComponents total_energy_periodic(const Vec& qv, int n, const PeriodicSpectral2D& D, const ModelParams& P);
PeriodicFullStepResult step_periodic_full_newton(const Vec& qold, const Vec& pold, const Block5Field& M, const Block5Field& M_inv, const Block5Field& m4P, const Block5Field& Q4, int n, const PeriodicSpectral2D& D, double dt, const ModelParams& P, const SolverParams& S);
void pressure_project_periodic(Vec& qv, Vec& p, int n, const PeriodicSpectral2D& D, double dt, double rhos);
}
