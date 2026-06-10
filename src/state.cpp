#include "be2/state.hpp"

#include <stdexcept>

namespace be2 {
namespace {

void validate_grid(int ny, int nx, int components) {
    if (ny <= 0 || nx <= 0 || components <= 0) {
        throw std::invalid_argument("Field: dimensions and component count must be positive");
    }
}

void validate_field(const Field& f, int components, const char* label) {
    if (f.ny <= 0 || f.nx <= 0 || f.components != components ||
        f.data.size() != static_cast<size_t>(f.ny * f.nx * components)) {
        throw std::invalid_argument(label);
    }
}

void validate_same_grid(const Field& q, const Field& v) {
    if (q.ny != v.ny || q.nx != v.nx) {
        throw std::invalid_argument("q and v grid sizes must match");
    }
}

}  // namespace

Field::Field(int ny_in, int nx_in, int components_in)
    : ny(ny_in),
      nx(nx_in),
      components(components_in),
      data(static_cast<size_t>(ny_in * nx_in * components_in), 0.0) {
    validate_grid(ny, nx, components);
}

double& Field::operator()(int j, int i, int component) {
    return data[static_cast<size_t>(component * points() + i * ny + j)];
}

double Field::operator()(int j, int i, int component) const {
    return data[static_cast<size_t>(component * points() + i * ny + j)];
}

double& Field::at_point(int point, int component) {
    return data[static_cast<size_t>(component * points() + point)];
}

double Field::at_point(int point, int component) const {
    return data[static_cast<size_t>(component * points() + point)];
}

Field make_qfield(int ny, int nx) {
    return Field(ny, nx, 5);
}

Field make_vfield(int ny, int nx) {
    return Field(ny, nx, 3);
}

std::vector<double> pack_qfield(const Field& q) {
    validate_field(q, 5, "pack_qfield: q must have 5 components");
    std::vector<double> out(static_cast<size_t>(5 * q.points()), 0.0);
    for (int point = 0; point < q.points(); ++point) {
        for (int c = 0; c < 5; ++c) {
            out[static_cast<size_t>(5 * point + c)] = q.at_point(point, c);
        }
    }
    return out;
}

Field unpack_qfield(const std::vector<double>& qvec, int nx, int ny) {
    const int n = nx * ny;
    if (static_cast<int>(qvec.size()) != 5 * n) {
        throw std::invalid_argument("unpack_qfield: qvec must have length 5*Nx*Ny");
    }
    Field q = make_qfield(ny, nx);
    for (int point = 0; point < n; ++point) {
        for (int c = 0; c < 5; ++c) {
            q.at_point(point, c) = qvec[static_cast<size_t>(5 * point + c)];
        }
    }
    return q;
}

std::vector<double> pack_unknown_qv(const Field& q, const Field& v) {
    validate_field(q, 5, "pack_unknown_qv: q must have 5 components");
    validate_field(v, 3, "pack_unknown_qv: v must have 3 components");
    validate_same_grid(q, v);
    std::vector<double> out(static_cast<size_t>(8 * q.points()), 0.0);
    for (int point = 0; point < q.points(); ++point) {
        for (int c = 0; c < 5; ++c) {
            out[static_cast<size_t>(8 * point + c)] = q.at_point(point, c);
        }
        for (int c = 0; c < 3; ++c) {
            out[static_cast<size_t>(8 * point + 5 + c)] = v.at_point(point, c);
        }
    }
    return out;
}

std::pair<Field, Field> unpack_unknown_qv(const std::vector<double>& uvec, int nx, int ny) {
    const int n = nx * ny;
    if (static_cast<int>(uvec.size()) != 8 * n) {
        throw std::invalid_argument("unpack_unknown_qv: Uvec must have length 8*Nx*Ny");
    }
    Field q = make_qfield(ny, nx);
    Field v = make_vfield(ny, nx);
    for (int point = 0; point < n; ++point) {
        for (int c = 0; c < 5; ++c) {
            q.at_point(point, c) = uvec[static_cast<size_t>(8 * point + c)];
        }
        for (int c = 0; c < 3; ++c) {
            v.at_point(point, c) = uvec[static_cast<size_t>(8 * point + 5 + c)];
        }
    }
    return {q, v};
}

std::vector<double> pack_state(const Field& q, const Field& v) {
    return pack_unknown_qv(q, v);
}

std::pair<Field, Field> unpack_state(const std::vector<double>& state, int nx, int ny) {
    return unpack_unknown_qv(state, nx, ny);
}

Vec5 qfield_point_to_q5(const Field& q, int point) {
    validate_field(q, 5, "qfield_point_to_q5: q must have 5 components");
    if (point < 0 || point >= q.points()) {
        throw std::out_of_range("qfield_point_to_q5: point out of range");
    }
    Vec5 value;
    for (int c = 0; c < 5; ++c) {
        value(c) = q.at_point(point, c);
    }
    return value;
}

Mat3 qfield_point_to_Qmat(const Field& q, int point) {
    return q5_to_Qmat(qfield_point_to_q5(q, point));
}

void set_qfield_point_from_q5(Field& q, int point, const Vec5& value) {
    validate_field(q, 5, "set_qfield_point_from_q5: q must have 5 components");
    if (point < 0 || point >= q.points()) {
        throw std::out_of_range("set_qfield_point_from_q5: point out of range");
    }
    for (int c = 0; c < 5; ++c) {
        q.at_point(point, c) = value(c);
    }
}

}  // namespace be2

