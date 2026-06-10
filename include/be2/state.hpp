#pragma once

#include "be2/closure.hpp"

#include <utility>
#include <vector>

namespace be2 {

struct Field {
    int ny = 0;
    int nx = 0;
    int components = 0;
    std::vector<double> data;

    Field() = default;
    Field(int ny_in, int nx_in, int components_in);

    int points() const { return ny * nx; }
    int size() const { return static_cast<int>(data.size()); }

    double& operator()(int j, int i, int component);
    double operator()(int j, int i, int component) const;
    double& at_point(int point, int component);
    double at_point(int point, int component) const;
};

Field make_qfield(int ny, int nx);
Field make_vfield(int ny, int nx);

std::vector<double> pack_qfield(const Field& q);
Field unpack_qfield(const std::vector<double>& qvec, int nx, int ny);

std::vector<double> pack_unknown_qv(const Field& q, const Field& v);
std::pair<Field, Field> unpack_unknown_qv(const std::vector<double>& uvec, int nx, int ny);

std::vector<double> pack_state(const Field& q, const Field& v);
std::pair<Field, Field> unpack_state(const std::vector<double>& state, int nx, int ny);

Mat3 qfield_point_to_Qmat(const Field& q, int point);
Vec5 qfield_point_to_q5(const Field& q, int point);
void set_qfield_point_from_q5(Field& q, int point, const Vec5& value);

}  // namespace be2
