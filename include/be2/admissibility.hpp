#pragma once

#include "be2/state.hpp"

#include <array>
#include <limits>

namespace be2 {

struct QepsilonConstants {
    double epsilon = 1.0e-5;
    double L = -1.0 / 3.0 + 1.0e-5;
    double U = 2.0 / 3.0 - 2.0e-5;
    double Smax = 1.0 / 3.0 - 1.0e-5;
    double C_low = -1.0 + 3.0e-5;
    double C_high = 1.0 - 3.0e-5;
};

struct LambdaProjectionInfo {
    bool projected = false;
    int region_id = 0;
    double correction_inf = 0.0;
    double epsilon_projection = 1.0e-5;
};

struct QmatProjectionInfo : LambdaProjectionInfo {
    Vec3 lambda_in = Vec3::Zero();
    Vec3 lambda_proj = Vec3::Zero();
};

struct QfieldProjectionInfo {
    int projection_count = 0;
    double max_correction_inf = 0.0;
    double mean_correction_inf = 0.0;
    std::array<int, 7> region_counts = {0, 0, 0, 0, 0, 0, 0};
    double epsilon_projection = 1.0e-5;
};

struct QfieldAdmissibilityInfo {
    bool ok = false;
    double min_lambda = std::numeric_limits<double>::infinity();
    double max_lambda = -std::numeric_limits<double>::infinity();
    double min_distance_to_lower = std::numeric_limits<double>::infinity();
    double min_distance_to_upper = std::numeric_limits<double>::infinity();
    int num_violations = 0;
    double margin = 1.0e-10;
};

QepsilonConstants qepsilon_constants(double epsilon = 1.0e-5);
std::pair<Vec3, LambdaProjectionInfo> project_lambda_qepsilon(
    const Vec3& lambda_in,
    double epsilon = 1.0e-5);
std::pair<Mat3, QmatProjectionInfo> project_Qmat_qepsilon(
    const Mat3& Q,
    double epsilon = 1.0e-5);
std::pair<Vec5, QfieldProjectionInfo> project_qfield_qepsilon(
    const Vec5& q,
    double epsilon = 1.0e-5);
std::pair<Field, QfieldProjectionInfo> project_qfield_qepsilon(
    const Field& qfield,
    double epsilon = 1.0e-5);
QfieldAdmissibilityInfo qfield_admissibility_diagnostics(
    const Field& q,
    double margin = 1.0e-10);
bool is_qfield_admissible(const Field& q, double margin = 1.0e-10);

}  // namespace be2
