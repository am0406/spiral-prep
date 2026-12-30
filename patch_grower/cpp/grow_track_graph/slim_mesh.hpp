// slim_reparameterize around the solver: the triangle mesh of the decimated
// raster, and how much a flattening distorts it.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include "numeric.hpp"

namespace vc::grow {

struct SlimMesh {
    std::vector<double> xyz;  // (vertices, 3)
    std::vector<double> uv;   // (vertices, 2), the raster position
    std::vector<int32_t> faces;  // (faces, 3): all upper left triangles, then all lower right ones

    size_t vertex_count() const { return uv.size() / 2; }
    size_t face_count() const { return faces.size() / 3; }

    SlimMesh(const double* grid, Shape shape, double spacing, int decimate)
    {
        const int64_t rows = (shape.rows + decimate - 1) / decimate;
        const int64_t columns = (shape.columns + decimate - 1) / decimate;
        std::vector<int32_t> id(static_cast<size_t>(rows * columns), -1);
        for (int64_t r = 0; r < rows; ++r)
            for (int64_t c = 0; c < columns; ++c) {
                const double* p = grid + 3 * decimate * (r * shape.columns + c);
                if (!(p[0] >= 0))
                    continue;
                id[static_cast<size_t>(r * columns + c)] = static_cast<int32_t>(vertex_count());
                xyz.insert(xyz.end(), p, p + 3);
                uv.push_back(static_cast<double>(c) * spacing * decimate);
                uv.push_back(static_cast<double>(r) * spacing * decimate);
            }
        std::vector<int32_t> lower;
        for (int64_t r = 0; r + 1 < rows; ++r)
            for (int64_t c = 0; c + 1 < columns; ++c) {
                const int32_t* top = id.data() + r * columns + c;
                const int32_t* bottom = top + columns;
                if (std::min({top[0], top[1], bottom[0], bottom[1]}) < 0)
                    continue;
                faces.insert(faces.end(), {top[0], top[1], bottom[0]});
                lower.insert(lower.end(), {top[1], bottom[1], bottom[0]});
            }
        faces.insert(faces.end(), lower.begin(), lower.end());
    }

    // Mean and 95th percentile over the faces of s1^2 + s2^2 + 1/s1^2 + 1/s2^2,
    // with s the singular values of the map from `flat` to xyz.
    std::pair<double, double> distortion(const double* flat) const
    {
        std::vector<double> energy;
        energy.reserve(face_count());
        double sum = 0.0;
        for (size_t f = 0; f < faces.size(); f += 3) {
            const int32_t* v = faces.data() + f;
            const double *q0 = flat + 2 * v[0], *q1 = flat + 2 * v[1], *q2 = flat + 2 * v[2];
            const double a = q1[0] - q0[0], b = q2[0] - q0[0], c = q1[1] - q0[1], d = q2[1] - q0[1];
            const double det = a * d - b * c;
            if (!(std::abs(det) > 1e-9))
                continue;
            const double *p0 = xyz.data() + 3 * v[0], *p1 = xyz.data() + 3 * v[1], *p2 = xyz.data() + 3 * v[2];
            std::array<double, 3> ju, jv;  // the columns of the 3x2 Jacobian
            for (size_t k = 0; k < 3; ++k) {
                const double e = p1[k] - p0[k], g = p2[k] - p0[k];
                ju[k] = (e * d - g * c) / det;
                jv[k] = (g * a - e * b) / det;
            }
            const double uu = ju[0] * ju[0] + ju[1] * ju[1] + ju[2] * ju[2];
            const double vv = jv[0] * jv[0] + jv[1] * jv[1] + jv[2] * jv[2];
            const double uv_ = ju[0] * jv[0] + ju[1] * jv[1] + ju[2] * jv[2];
            const double nx = ju[1] * jv[2] - ju[2] * jv[1], ny = ju[2] * jv[0] - ju[0] * jv[2],
                         nz = ju[0] * jv[1] - ju[1] * jv[0];
            const double half = 0.5 * (uu + vv);
            const double s1 = std::sqrt(half + std::hypot(0.5 * (uu - vv), uv_));
            const double s2 = s1 > 0 ? std::sqrt(nx * nx + ny * ny + nz * nz) / s1 : 0.0;
            const double r1 = 1.0 / std::max(s1, 1e-9), r2 = 1.0 / std::max(s2, 1e-9);
            energy.push_back((s1 * s1 + r1 * r1) + (s2 * s2 + r2 * r2));
            sum += energy.back();
        }
        if (energy.empty())  // numpy's words for the percentile of nothing
            throw std::out_of_range("index -1 is out of bounds for axis 0 with size 0");
        const double count = static_cast<double>(energy.size());
        std::sort(energy.begin(), energy.end());
        return {sum / count, quantile(energy, 0.95)};
    }
};

}  // namespace vc::grow
