// The point trims of grow_track_graph.py: trim_offsheet_points,
// z_consistency_trim, irls_trim, and sheet_thickness_stats.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "numeric.hpp"

namespace vc::grow {

using Mask = std::vector<uint8_t>;

struct Points {
    const double* uv;
    const double* xyz;
    size_t count;
};

// A UV raster whose origin is the smallest UV of the kept points.
class UvGrid {
public:
    UvGrid(const Points& points, const Mask& keep, double cell) : cell_(cell)
    {
        std::array<double, 2> hi{-kUnbounded, -kUnbounded};
        for (size_t i = 0; i < points.count; ++i) {
            if (!keep[i])
                continue;
            for (int c = 0; c < 2; ++c) {
                origin[c] = std::min(origin[c], points.uv[2 * i + c]);
                hi[c] = std::max(hi[c], points.uv[2 * i + c]);
            }
        }
        shape = {static_cast<int64_t>((hi[1] - origin[1]) / cell_) + 1,
                 static_cast<int64_t>((hi[0] - origin[0]) / cell_) + 1};
    }
    int64_t column(double u) const { return index(u - origin[0], shape.columns); }
    int64_t row(double v) const { return index(v - origin[1], shape.rows); }
    size_t cell_of(const double* uv) const
    {
        return static_cast<size_t>(row(uv[1]) * shape.columns + column(uv[0]));
    }

    std::array<double, 2> origin{kUnbounded, kUnbounded};  // u, v
    Shape shape;

private:
    int64_t index(double offset, int64_t size) const
    {
        return std::clamp<int64_t>(static_cast<int64_t>(offset / cell_), 0, size - 1);
    }
    double cell_;
};

// _contiguous_track_groups: [begin, end) of every track's block of points.
inline std::vector<std::pair<size_t, size_t>> track_groups(const int64_t* ids, size_t count)
{
    std::vector<std::pair<size_t, size_t>> groups;
    std::vector<int64_t> seen;
    for (size_t begin = 0, i = 1; i <= count; ++i)
        if (i == count || ids[i] != ids[begin]) {
            groups.emplace_back(begin, i);
            seen.push_back(ids[begin]);
            begin = i;
        }
    std::sort(seen.begin(), seen.end());
    if (std::adjacent_find(seen.begin(), seen.end()) != seen.end())
        throw std::invalid_argument("points of a track are not contiguous");
    return groups;
}

// median_filter(residual, size=min(window, n)) <= tolerance along every
// track. The median is within tolerance when more than half of the window is,
// so counting replaces sorting.
inline bool keep_sustained(const Mask& within, const std::vector<std::pair<size_t, size_t>>& groups,
                           int window, Mask& keep)
{
    bool any = false;
    for (const auto& [begin, end] : groups) {
        const uint8_t* in = &within[begin];
        const auto n = static_cast<int64_t>(end - begin);
        const int64_t size = n < 3 ? 1 : std::min<int64_t>(window, n);
        const int64_t before = size / 2, after = size - before - 1;
        int64_t count = 0;
        for (int64_t i = -before; i <= after; ++i)
            count += in[reflect(i, n)];
        for (int64_t i = 0;; ++i) {
            keep[begin + static_cast<size_t>(i)] = count > size / 2;
            any |= count > size / 2;
            if (i + 1 == n)
                break;
            const int64_t entering = i + 1 + after, leaving = i - before;
            count += in[entering < n ? entering : reflect(entering, n)];
            count -= in[leaving >= 0 ? leaving : reflect(leaving, n)];
        }
    }
    return any;
}

// _median_reference: per 8-unit cell the componentwise median of the kept
// points, smoothed over 3 x 3 cells. NaN where there is no consensus.
inline std::array<std::vector<double>, 3> median_reference(const Points& points, const Mask& keep,
                                                           const UvGrid& grid)
{
    const size_t cells = grid.shape.size();
    std::vector<uint32_t> first(cells + 1, 0), cell(points.count);
    for (size_t i = 0; i < points.count; ++i)
        if (keep[i])
            ++first[(cell[i] = static_cast<uint32_t>(grid.cell_of(points.uv + 2 * i))) + 1];
    for (size_t c = 0; c < cells; ++c)
        first[c + 1] += first[c];
    std::vector<uint32_t> next(first.begin(), first.end() - 1);
    std::array<std::vector<double>, 3> reference;
    std::vector<double> sorted(first.back());
    std::vector<double> weight(cells, 0.0);
    for (int axis = 0; axis < 3; ++axis) {
        std::copy(first.begin(), first.end() - 1, next.begin());
        for (size_t i = 0; i < points.count; ++i)
            if (keep[i])
                sorted[next[cell[i]]++] = points.xyz[3 * i + axis];
        std::vector<double>& image = reference[axis];
        image.assign(cells, 0.0);
        for (size_t c = 0; c < cells; ++c) {
            if (first[c] == first[c + 1])
                continue;
            const auto begin = sorted.begin() + first[c], end = sorted.begin() + first[c + 1];
            const auto middle = begin + (end - begin) / 2;
            std::nth_element(begin, middle, end);
            image[c] = *middle;
            weight[c] = 1.0;
        }
        uniform_filter3(image.data(), grid.shape);
    }
    uniform_filter3(weight.data(), grid.shape);
    for (auto& image : reference)
        for (size_t c = 0; c < cells; ++c)
            image[c] = weight[c] > 0 ? image[c] / std::max(weight[c], 1e-12)
                                     : std::numeric_limits<double>::quiet_NaN();
    return reference;
}

inline Mask trim_offsheet_points(const Points& points, const int64_t* track_ids, double residual_tol,
                                 int iterations, int window)
{
    const auto groups = track_groups(track_ids, points.count);
    Mask keep(points.count, 1), within(points.count);
    for (int pass = 0; pass < iterations; ++pass) {
        const UvGrid grid(points, keep, 8.0);
        const auto reference = median_reference(points, keep, grid);
        for (size_t i = 0; i < points.count; ++i) {
            const size_t cell = grid.cell_of(points.uv + 2 * i);
            const double dx = points.xyz[3 * i] - reference[0][cell];
            const double dy = points.xyz[3 * i + 1] - reference[1][cell];
            const double dz = points.xyz[3 * i + 2] - reference[2][cell];
            // No consensus (NaN) is no evidence against the point.
            within[i] = !(std::sqrt(dx * dx + dy * dy + dz * dz) > residual_tol);
        }
        if (!keep_sustained(within, groups, window, keep))
            throw std::runtime_error("all points trimmed; residual_tol too strict");
    }
    return keep;
}

inline Mask z_consistency_trim(const Points& points, const int64_t* track_ids, double cell, double tol,
                               int window, GaussianFilter smooth)
{
    const auto groups = track_groups(track_ids, points.count);
    Mask keep(points.count, 1), within(points.count);
    const UvGrid grid(points, keep, cell);
    const size_t cells = grid.shape.size();
    std::vector<double> binned(2 * cells), smoothed(2 * cells);  // weight and sum of z - v
    std::vector<uint32_t> flat(points.count);
    for (size_t i = 0; i < points.count; ++i)
        flat[i] = static_cast<uint32_t>(grid.cell_of(points.uv + 2 * i));
    for (int pass = 0; pass < 2; ++pass) {
        std::fill(binned.begin(), binned.end(), 0.0);
        for (size_t i = 0; i < points.count; ++i)
            if (keep[i]) {
                binned[2 * flat[i]] += 1.0;
                binned[2 * flat[i] + 1] += points.xyz[3 * i + 2] - points.uv[2 * i + 1];
            }
        smooth.apply(binned.data(), smoothed.data(), grid.shape, 2);
        for (size_t i = 0; i < points.count; ++i) {
            const double w = points.xyz[3 * i + 2] - points.uv[2 * i + 1], mass = smoothed[2 * flat[i]];
            const double reference = mass > 1e-6 ? smoothed[2 * flat[i] + 1] / std::max(mass, 1e-6) : 0.0;
            within[i] = std::abs(w - reference) <= tol;
        }
        keep_sustained(within, groups, window, keep);
    }
    return keep;
}

// Solves the symmetric 3 x 3 system for three right-hand sides by elimination
// with row pivoting; returns the determinant.
inline double solve3(double a[3][3], double b[3][3])
{
    double determinant = 1.0;
    for (int k = 0; k < 3; ++k) {
        int pivot = k;
        for (int i = k + 1; i < 3; ++i)
            if (std::abs(a[i][k]) > std::abs(a[pivot][k]))
                pivot = i;
        if (pivot != k) {
            std::swap_ranges(a[k], a[k] + 3, a[pivot]);
            std::swap_ranges(b[k], b[k] + 3, b[pivot]);
            determinant = -determinant;
        }
        determinant *= a[k][k];
        if (a[k][k] == 0.0)
            return 0.0;
        for (int i = k + 1; i < 3; ++i) {
            const double factor = a[i][k] / a[k][k];
            for (int j = k + 1; j < 3; ++j)
                a[i][j] -= factor * a[k][j];
            for (int c = 0; c < 3; ++c)
                b[i][c] -= factor * b[k][c];
        }
    }
    for (int k = 2; k >= 0; --k)
        for (int c = 0; c < 3; ++c) {
            for (int j = k + 1; j < 3; ++j)
                b[k][c] -= a[k][j] * b[j][c];
            b[k][c] /= a[k][k];
        }
    return determinant;
}

// The plane (value, d/du, d/dv) of x, y and z from a cell's smoothed moments;
// their weighted mean where the points around the cell do not span a plane.
inline std::array<double, 9> fit_plane(const std::array<double, 16>& m)
{
    double design[3][3] = {{m[0], m[1], m[2]}, {m[1], m[3], m[4]}, {m[2], m[4], m[5]}};
    double rhs[3][3];
    for (size_t axis = 0; axis < 3; ++axis)
        for (size_t k = 0; k < 3; ++k)
            rhs[k][axis] = m[6 + 3 * axis + k];
    const double mass = m[0], scale = std::max(mass, 1.0);
    const double determinant = solve3(design, rhs);
    const bool spanned = mass > 1e-8 && std::abs(determinant) > 1e-6 * (scale * scale * scale);
    std::array<double, 9> plane;
    for (size_t axis = 0; axis < 3; ++axis) {
        plane[3 * axis] = spanned ? rhs[0][axis] : mass > 1e-8 ? m[6 + 3 * axis] / mass : 0.0;
        plane[3 * axis + 1] = spanned ? rhs[1][axis] : 0.0;
        plane[3 * axis + 2] = spanned ? rhs[2][axis] : 0.0;
    }
    return plane;
}

// Robust local planes xyz ~ (1, du, dv) per cell. Only cells that hold points
// are solved, and only what they need is smoothed.
inline Mask irls_trim(const Points& points, double cell, int iterations, double tau, double residual_tol,
                      GaussianFilter smooth)
{
    constexpr size_t kMoments = 16;  // 6 of (1, du, dv), then (1, du, dv) * x, y, z; the last is unused
    const UvGrid grid(points, Mask(points.count, 1), cell);
    const size_t cells = grid.shape.size();
    const int64_t columns = grid.shape.columns;
    std::vector<uint32_t> flat(points.count);
    std::vector<std::array<double, 2>> offset(points.count);
    std::vector<uint8_t> occupied(cells, 0);
    for (size_t i = 0; i < points.count; ++i) {
        const double* uv = points.uv + 2 * i;
        const int64_t row = grid.row(uv[1]), column = grid.column(uv[0]);
        flat[i] = static_cast<uint32_t>(row * columns + column);
        offset[i] = {uv[0] - (grid.origin[0] + (static_cast<double>(column) + 0.5) * cell),
                     uv[1] - (grid.origin[1] + (static_cast<double>(row) + 0.5) * cell)};
        occupied[flat[i]] = 1;
    }
    std::vector<double> weight(points.count, 1.0), binned(kMoments * cells);
    std::vector<std::array<double, 9>> planes(cells);
    Mask keep(points.count);
    for (int iteration = 0; iteration < iterations; ++iteration) {
        std::fill(binned.begin(), binned.end(), 0.0);
        for (size_t i = 0; i < points.count; ++i) {
            const double du = offset[i][0], dv = offset[i][1], w = weight[i];
            const double* xyz = points.xyz + 3 * i;
            const double terms[kMoments] = {1.0, du, dv, du * du, du * dv, dv * dv,
                xyz[0], xyz[0] * du, xyz[0] * dv, xyz[1], xyz[1] * du, xyz[1] * dv,
                xyz[2], xyz[2] * du, xyz[2] * dv, 0.0};
            double* moments = &binned[kMoments * flat[i]];
            for (size_t k = 0; k < kMoments; ++k)
                moments[k] += w * terms[k];
        }
        for (int64_t row = 0; row < grid.shape.rows; ++row) {
            const uint8_t* here = occupied.data() + row * columns;
            const int64_t first = std::find(here, here + columns, 1) - here;
            int64_t last = columns;
            while (last > first && !here[last - 1])
                --last;
            if (first == last)
                continue;
            smooth.down(binned.data(), grid.shape, kMoments, row, first, last);
            for (int64_t c = first; c < last; ++c)
                if (here[c]) {
                    std::array<double, kMoments> moments;
                    smooth.along(c, c + 1, moments.data());
                    planes[static_cast<size_t>(row * columns + c)] = fit_plane(moments);
                }
        }
        for (size_t i = 0; i < points.count; ++i) {
            const std::array<double, 9>& k = planes[flat[i]];
            double squared = 0.0;
            for (size_t axis = 0; axis < 3; ++axis) {
                const double d = points.xyz[3 * i + axis]
                    - (k[3 * axis] + k[3 * axis + 1] * offset[i][0] + k[3 * axis + 2] * offset[i][1]);
                squared += d * d;
            }
            const double residual = std::sqrt(squared), relative = residual / tau;
            weight[i] = 1.0 / (1.0 + relative * relative);
            keep[i] = residual <= residual_tol;
        }
    }
    return keep;
}

// The unit eigenvector of the smallest eigenvalue of a symmetric matrix.
inline std::array<double, 3> thinnest_axis(double a[3][3])
{
    double v[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    for (int sweep = 0; sweep < 30; ++sweep) {
        const double off = std::abs(a[0][1]) + std::abs(a[0][2]) + std::abs(a[1][2]);
        if (off <= 1e-17 * (std::abs(a[0][0]) + std::abs(a[1][1]) + std::abs(a[2][2])))
            break;
        for (int p = 0; p < 2; ++p)
            for (int q = p + 1; q < 3; ++q) {
                if (a[p][q] == 0.0)
                    continue;
                const double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                for (int k = 0; k < 3; ++k) {
                    const double kp = a[k][p], kq = a[k][q];
                    a[k][p] = c * kp - s * kq, a[k][q] = s * kp + c * kq;
                }
                for (int k = 0; k < 3; ++k) {
                    const double pk = a[p][k], qk = a[q][k];
                    a[p][k] = c * pk - s * qk, a[q][k] = s * pk + c * qk;
                    const double kp = v[k][p], kq = v[k][q];
                    v[k][p] = c * kp - s * kq, v[k][q] = s * kp + c * kq;
                }
            }
    }
    const int least = a[0][0] <= a[1][1] ? (a[0][0] <= a[2][2] ? 0 : 2) : (a[1][1] <= a[2][2] ? 1 : 2);
    return {v[0][least], v[1][least], v[2][least]};
}

struct Thickness { int64_t cells = 0, thick = 0; };

// Counts the UV cells whose points spread more than thick_tol along the local
// normal between the 15th and 85th percentile.
inline Thickness sheet_thickness(const Points& points, double cell, double thick_tol)
{
    Thickness out;
    if (!points.count)
        return out;
    const auto index = [&](double value) { return static_cast<int64_t>(std::floor(value / cell)); };
    std::array<int64_t, 2> lo{INT64_MAX, INT64_MAX}, hi{INT64_MIN, INT64_MIN};
    for (size_t i = 0; i < points.count; ++i)
        for (int c = 0; c < 2; ++c) {
            lo[c] = std::min(lo[c], index(points.uv[2 * i + c]));
            hi[c] = std::max(hi[c], index(points.uv[2 * i + c]));
        }
    const int64_t columns = hi[0] - lo[0] + 1;
    std::vector<size_t> first(static_cast<size_t>(columns * (hi[1] - lo[1] + 1)) + 1, 0);
    std::vector<uint32_t> bin(points.count);
    for (size_t i = 0; i < points.count; ++i) {
        bin[i] = static_cast<uint32_t>((index(points.uv[2 * i + 1]) - lo[1]) * columns
                                       + index(points.uv[2 * i]) - lo[0]);
        ++first[bin[i] + 1];
    }
    for (size_t b = 1; b < first.size(); ++b)
        first[b] += first[b - 1];
    std::vector<size_t> next(first.begin(), first.end() - 1);
    std::vector<std::array<double, 3>> grouped(points.count);
    for (size_t i = 0; i < points.count; ++i)
        std::copy_n(points.xyz + 3 * i, 3, grouped[next[bin[i]]++].data());
    std::vector<double> along;
    for (size_t b = 0; b + 1 < first.size(); ++b) {
        const size_t begin = first[b], end = first[b + 1];
        if (end - begin < 8)
            continue;
        ++out.cells;
        double mean[3] = {}, covariance[3][3] = {};
        for (size_t i = begin; i < end; ++i)
            for (int c = 0; c < 3; ++c)
                mean[c] += grouped[i][c];
        for (double& value : mean)
            value /= static_cast<double>(end - begin);
        for (size_t i = begin; i < end; ++i)
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                    covariance[r][c] += (grouped[i][r] - mean[r]) * (grouped[i][c] - mean[c]);
        const std::array<double, 3> normal = thinnest_axis(covariance);
        along.clear();
        for (size_t i = begin; i < end; ++i)
            along.push_back((grouped[i][0] - mean[0]) * normal[0] + (grouped[i][1] - mean[1]) * normal[1]
                            + (grouped[i][2] - mean[2]) * normal[2]);
        std::sort(along.begin(), along.end());
        out.thick += quantile(along, 0.85) - quantile(along, 0.15) > thick_tol;
    }
    return out;
}

}  // namespace vc::grow
