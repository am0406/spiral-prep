// rasterize, masked_gaussian_smooth and mask_folded_cells of
// grow_track_graph.py. A raster is an image of x, y, z with -1 for "missing".
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "delaunay.hpp"
#include "numeric.hpp"
#include "quadric.hpp"
#include "trim.hpp"

namespace vc::grow {

struct Raster {
    Shape shape;
    std::vector<double> xyz;
    int64_t valid = 0;
};

// Linear interpolation of the points over their triangulation at every raster
// vertex that lies within support_radius of a point.
class Rasterizer {
public:
    Rasterizer(const Points& points, const Triangles& mesh, double spacing, double support_radius)
        : points_(points), mesh_(mesh), spacing_(spacing), reach_(support_radius),
          near_(points.uv, points.xyz, points.count, support_radius / 3)
    {
        double hi[2] = {points.uv[0], points.uv[1]};
        origin_[0] = hi[0], origin_[1] = hi[1];
        for (size_t i = 0; i < 2 * points.count; ++i) {
            origin_[i % 2] = std::min(origin_[i % 2], points.uv[i]);
            hi[i % 2] = std::max(hi[i % 2], points.uv[i]);
        }
        shape_ = {static_cast<int64_t>(std::ceil((hi[1] - origin_[1]) / spacing)) + 1,
                  static_cast<int64_t>(std::ceil((hi[0] - origin_[0]) / spacing)) + 1};
    }

    Raster run()
    {
        owner_.assign(shape_.size(), -1);
        depth_.assign(shape_.size(), -kSlack);
        for (size_t t = 0; t < mesh_.vertices.size(); ++t)
            claim(static_cast<int32_t>(t));
        Raster out{shape_, std::vector<double>(3 * shape_.size(), -1.0)};
        for (int64_t row = 0; row < shape_.rows; ++row)
            for (int64_t column = 0; column < shape_.columns; ++column) {
                const auto at = static_cast<size_t>(row * shape_.columns + column);
                out.valid += owner_[at] >= 0 && interpolate(owner_[at], position(row, column), &out.xyz[3 * at]);
            }
        return out;
    }

private:
    // Raster vertices this close to a triangle (in voxels) may belong to it:
    // neighbors that are too thin to be used leave gaps of rounding size.
    static constexpr double kSlack = 1e-9;
    static constexpr double kHullSlack = 100 * std::numeric_limits<double>::epsilon();  // as scipy

    UV position(int64_t row, int64_t column) const
    {
        return {origin_[0] + static_cast<double>(column) * spacing_,
                origin_[1] + static_cast<double>(row) * spacing_};
    }
    UV corner(int32_t t, int k) const
    {
        const int32_t i = mesh_.vertices[static_cast<size_t>(t)][static_cast<size_t>(k)];
        return {points_.uv[2 * i], points_.uv[2 * i + 1]};
    }
    static double cross(const UV& a, const UV& b, const UV& c)
    {
        return (b.u - a.u) * (c.v - a.v) - (b.v - a.v) * (c.u - a.u);
    }

    // Assigns the raster vertices inside triangle t, unless they lie deeper
    // in another one (possible on shared edges only).
    void claim(int32_t t)
    {
        const std::array<UV, 3> p{corner(t, 0), corner(t, 1), corner(t, 2)};
        const auto [v_lo, v_hi] = std::minmax({p[0].v, p[1].v, p[2].v});
        const auto row0 = first_above(v_lo - origin_[1]), row1 = last_below(v_hi - origin_[1], shape_.rows);
        if (row0 > row1)
            return;
        const auto [u_lo, u_hi] = std::minmax({p[0].u, p[1].u, p[2].u});
        const auto column0 = first_above(u_lo - origin_[0]), column1 = last_below(u_hi - origin_[0], shape_.columns);
        if (column0 > column1)
            return;
        std::array<double, 3> length;
        for (int k = 0; k < 3; ++k)
            length[k] = std::hypot(p[(k + 1) % 3].u - p[k].u, p[(k + 1) % 3].v - p[k].v);
        const double longest = std::max({length[0], length[1], length[2]});
        if (!(cross(p[0], p[1], p[2]) > kSlack * longest * longest))
            return;
        for (int64_t row = row0; row <= row1; ++row) {
            const double v = position(row, 0).v;
            double lo = u_lo, hi = u_hi;
            for (int k = 0; k < 3; ++k) {
                const UV &a = p[k], &b = p[(k + 1) % 3];
                const double height = b.v - a.v;
                if (std::abs(height) <= kSlack || v < std::min(a.v, b.v) - kSlack
                    || v > std::max(a.v, b.v) + kSlack)
                    continue;
                const double u = a.u + std::clamp((v - a.v) / height, 0.0, 1.0) * (b.u - a.u);
                if (height > 0)  // the interior lies left of the edge
                    hi = std::min(hi, u);
                else
                    lo = std::max(lo, u);
            }
            // One vertex more on both sides, for the exact test to decide.
            const int64_t begin = std::max(column0, first_above(lo - origin_[0]) - 1);
            const int64_t end = std::min(column1, last_below(hi - origin_[0], shape_.columns) + 1);
            for (int64_t column = begin; column <= end; ++column) {
                const UV q = position(row, column);
                double depth = kUnbounded;
                for (int k = 0; k < 3; ++k)
                    depth = std::min(depth, cross(p[k], p[(k + 1) % 3], q) / length[k]);
                const auto at = static_cast<size_t>(row * shape_.columns + column);
                if (depth > depth_[at]) {
                    depth_[at] = depth;
                    owner_[at] = t;
                }
            }
        }
    }
    int64_t first_above(double offset) const
    {
        return std::max<int64_t>(0, static_cast<int64_t>(std::ceil((offset - kSlack) / spacing_)));
    }
    int64_t last_below(double offset, int64_t size) const
    {
        return std::min(size - 1, static_cast<int64_t>(std::floor((offset + kSlack) / spacing_)));
    }

    // The value at q in triangle t; false when q is outside the hull or too
    // far from every point.
    bool interpolate(int32_t t, const UV& q, double* xyz) const
    {
        const std::array<UV, 3> p{corner(t, 0), corner(t, 1), corner(t, 2)};
        const double area = cross(p[0], p[1], p[2]);
        std::array<double, 3> weight;  // of the vertex opposite to edge k
        for (int k = 0; k < 3; ++k) {
            weight[k] = cross(p[k], p[(k + 1) % 3], q) / area;
            if (weight[k] < -kHullSlack && mesh_.neighbors[static_cast<size_t>(t)][static_cast<size_t>(k)] < 0)
                return false;
        }
        if (!supported(p, q))
            return false;
        const auto& vertices = mesh_.vertices[static_cast<size_t>(t)];
        for (int c = 0; c < 3; ++c)
            xyz[c] = weight[1] * points_.xyz[3 * vertices[0] + c] + weight[2] * points_.xyz[3 * vertices[1] + c]
                + weight[0] * points_.xyz[3 * vertices[2] + c];
        return true;
    }

    // Is there a point within reach of q, which lies in triangle p?
    bool supported(const std::array<UV, 3>& p, const UV& q) const
    {
        for (const UV& corner : p)
            if (std::sqrt((q.u - corner.u) * (q.u - corner.u) + (q.v - corner.v) * (q.v - corner.v)) <= reach_)
                return true;
        // The circle around a Delaunay triangle holds no point, so no point
        // is closer to q than the circle's edge.
        const UV b{p[1].u - p[0].u, p[1].v - p[0].v}, c{p[2].u - p[0].u, p[2].v - p[0].v};
        const double b2 = b.u * b.u + b.v * b.v, c2 = c.u * c.u + c.v * c.v, twice = 2 * (b.u * c.v - b.v * c.u);
        const UV center{(c.v * b2 - b.v * c2) / twice, (b.u * c2 - c.u * b2) / twice};
        const double gap = std::hypot(center.u, center.v)
            - std::hypot(q.u - p[0].u - center.u, q.v - p[0].v - center.v);
        if (gap > reach_ * (1 + 1e-6))
            return false;
        return near_.any_within(q.u, q.v, reach_);
    }

    const Points points_;
    const Triangles& mesh_;
    double spacing_, reach_;
    NeighborGrid near_;
    double origin_[2];
    Shape shape_;
    std::vector<int32_t> owner_;  // triangle per raster vertex
    std::vector<double> depth_;   // its distance from the triangle's border
};

// Smooths the valid vertices without bleeding missing ones into them.
inline void masked_gaussian_smooth(double* xyz, Shape shape, GaussianFilter smooth)
{
    std::vector<double> image(4 * shape.size(), 0.0), blurred(4 * shape.size());  // weight, x, y, z
    for (size_t i = 0; i < shape.size(); ++i)
        if (xyz[3 * i] >= 0) {
            image[4 * i] = 1.0;
            std::copy_n(xyz + 3 * i, 3, &image[4 * i + 1]);
        }
    smooth.apply(image.data(), blurred.data(), shape, 4);
    for (size_t i = 0; i < shape.size(); ++i) {
        const double weight = blurred[4 * i];
        if (image[4 * i] > 0 && weight > 1e-6)
            for (size_t c = 0; c < 3; ++c)
                xyz[3 * i + c] = blurred[4 * i + 1 + c] / std::max(weight, 1e-6);
    }
}

// Removes the corners of cells whose normal opposes the smoothed normal field;
// returns how many valid vertices that were.
inline int64_t mask_folded_cells(double* xyz, Shape shape, int dilate, GaussianFilter smooth)
{
    const Shape cells{std::max<int64_t>(0, shape.rows - 1), std::max<int64_t>(0, shape.columns - 1)};
    const int64_t columns = shape.columns;
    std::vector<double> normal(3 * cells.size(), 0.0), blurred(3 * cells.size());
    std::vector<uint8_t> good(cells.size(), 0), bad(shape.size(), 0);
    for (int64_t row = 0; row < cells.rows; ++row)
        for (int64_t column = 0; column < cells.columns; ++column) {
            const double* p = xyz + 3 * (row * columns + column);
            const double *right = p + 3, *below = p + 3 * columns;
            if (!(p[0] >= 0 && right[0] >= 0 && below[0] >= 0 && below[3] >= 0))
                continue;
            const double du[3] = {right[0] - p[0], right[1] - p[1], right[2] - p[2]};
            const double dv[3] = {below[0] - p[0], below[1] - p[1], below[2] - p[2]};
            const double n[3] = {du[1] * dv[2] - du[2] * dv[1], du[2] * dv[0] - du[0] * dv[2],
                                 du[0] * dv[1] - du[1] * dv[0]};
            const double size = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
            const auto at = static_cast<size_t>(row * cells.columns + column);
            good[at] = size > 0;
            for (size_t c = 0; c < 3 && size > 0; ++c)
                normal[3 * at + c] = n[c] / size;
        }
    smooth.apply(normal.data(), blurred.data(), cells, 3);
    for (int64_t row = 0; row < cells.rows; ++row)
        for (int64_t column = 0; column < cells.columns; ++column) {
            const auto at = static_cast<size_t>(row * cells.columns + column);
            if (!good[at])
                continue;
            const double *n = &normal[3 * at], *mean = &blurred[3 * at];
            const double size = std::sqrt(mean[0] * mean[0] + mean[1] * mean[1] + mean[2] * mean[2]);
            const double dot = n[0] * mean[0] + n[1] * mean[1] + n[2] * mean[2];
            if (size > 1e-6 && dot / std::max(size, 1e-6) < 0.3) {
                const auto corner = static_cast<size_t>(row * columns + column);
                bad[corner] = bad[corner + 1] = bad[corner + columns] = bad[corner + columns + 1] = 1;
            }
        }
    for (int pass = 0; pass < dilate; ++pass) {  // binary_dilation
        const std::vector<uint8_t> before = bad;
        for (int64_t row = 0; row < shape.rows; ++row)
            for (int64_t column = 0; column < columns; ++column) {
                const auto at = static_cast<size_t>(row * columns + column);
                bad[at] |= (row > 0 && before[at - columns]) || (row + 1 < shape.rows && before[at + columns])
                    || (column > 0 && before[at - 1]) || (column + 1 < columns && before[at + 1]);
            }
    }
    int64_t masked = 0;
    for (size_t i = 0; i < shape.size(); ++i) {
        if (!bad[i])
            continue;
        masked += xyz[3 * i] >= 0;
        std::fill_n(xyz + 3 * i, 3, -1.0);
    }
    return masked;
}

// Do all points lie on one line, up to rounding?
inline bool nearly_collinear(const Points& points)
{
    const auto at = [&](size_t i) { return UV{points.uv[2 * i], points.uv[2 * i + 1]}; };
    const auto farthest_from = [&](const UV& from) {
        size_t best = 0;
        double distance = -1.0;
        for (size_t i = 0; i < points.count; ++i) {
            const double d = std::hypot(at(i).u - from.u, at(i).v - from.v);
            if (d > distance)
                distance = d, best = i;
        }
        return at(best);
    };
    const UV a = farthest_from(at(0)), b = farthest_from(a);
    const double length = std::hypot(b.u - a.u, b.v - a.v);
    for (size_t i = 0; i < points.count; ++i)
        if (std::abs((b.u - a.u) * (at(i).v - a.v) - (b.v - a.v) * (at(i).u - a.u)) > 1e-9 * length * length)
            return false;
    return true;
}

}  // namespace vc::grow
