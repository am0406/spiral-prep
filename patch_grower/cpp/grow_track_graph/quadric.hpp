// The local surface test of publish_consensus_gaps: points near a UV position
// (scipy's cKDTree.query_ball_point) and a least-squares quadric through them
// (numpy.linalg.lstsq).
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "numeric.hpp"

namespace vc::grow {

// Points bucketed by UV cell and stored cell by cell.
class NeighborGrid {
public:
    NeighborGrid(const double* uv, const double* xyz, size_t count, double cell) : cell_(cell)
    {
        lo_ = {kUnbounded, kUnbounded};
        std::array<double, 2> hi{-kUnbounded, -kUnbounded};
        for (size_t i = 0; i < count; ++i)
            for (int c = 0; c < 2; ++c) {
                lo_[c] = std::min(lo_[c], uv[2 * i + c]);
                hi[c] = std::max(hi[c], uv[2 * i + c]);
            }
        for (int c = 0; c < 2; ++c)
            size_[c] = static_cast<int64_t>((hi[c] - lo_[c]) / cell_) + 1;
        std::vector<int64_t> bin(count);
        first_.assign(static_cast<size_t>(size_[0] * size_[1]) + 1, 0);
        for (size_t i = 0; i < count; ++i) {
            bin[i] = index(uv[2 * i + 1], 1) * size_[0] + index(uv[2 * i], 0);
            ++first_[static_cast<size_t>(bin[i]) + 1];
        }
        for (size_t b = 1; b < first_.size(); ++b)
            first_[b] += first_[b - 1];
        std::vector<int64_t> next(first_.begin(), first_.end() - 1);
        points_.resize(count);
        for (size_t i = 0; i < count; ++i)
            points_[static_cast<size_t>(next[static_cast<size_t>(bin[i])]++)]
                = {uv[2 * i], uv[2 * i + 1], xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]};
    }

    // Calls visit(u, v, xyz) for every point within `reach` of (u0, v0).
    template <typename Visit>
    void in_ball(double u0, double v0, double reach, Visit&& visit) const
    {
        const int64_t row0 = index(v0 - reach, 1), row1 = index(v0 + reach, 1);
        const int64_t column0 = index(u0 - reach, 0), column1 = index(u0 + reach, 0);
        const double limit = reach * reach;
        for (int64_t row = row0; row <= row1; ++row) {
            const int64_t begin = first_[static_cast<size_t>(row * size_[0] + column0)];
            const int64_t end = first_[static_cast<size_t>(row * size_[0] + column1) + 1];
            for (int64_t i = begin; i < end; ++i) {
                const std::array<double, 5>& p = points_[static_cast<size_t>(i)];
                const double du = p[0] - u0, dv = p[1] - v0;
                if (du * du + dv * dv <= limit)
                    visit(p[0], p[1], &p[2]);
            }
        }
    }

    bool any_within(double u0, double v0, double reach) const
    {
        const int64_t row0 = index(v0 - reach, 1), row1 = index(v0 + reach, 1);
        const int64_t column0 = index(u0 - reach, 0), column1 = index(u0 + reach, 0);
        for (int64_t row = row0; row <= row1; ++row) {
            const int64_t begin = first_[static_cast<size_t>(row * size_[0] + column0)];
            const int64_t end = first_[static_cast<size_t>(row * size_[0] + column1) + 1];
            for (int64_t i = begin; i < end; ++i) {
                const std::array<double, 5>& p = points_[static_cast<size_t>(i)];
                if (std::sqrt((p[0] - u0) * (p[0] - u0) + (p[1] - v0) * (p[1] - v0)) <= reach)
                    return true;
            }
        }
        return false;
    }

private:
    int64_t index(double value, int axis) const
    {
        const double at = std::floor((value - lo_[axis]) / cell_);
        return static_cast<int64_t>(std::clamp(at, 0.0, static_cast<double>(size_[axis] - 1)));
    }
    double cell_;
    std::array<double, 2> lo_;
    std::array<int64_t, 2> size_;
    std::vector<int64_t> first_;
    std::vector<std::array<double, 5>> points_;  // u, v, x, y, z
};

// Least-squares fit xyz ~ quadric(du, dv) around a center.
class QuadricFit {
public:
    static constexpr int kTerms = 6;  // 1, du, dv, du*du, du*dv, dv*dv
    double coefficient[kTerms][3];

    static void basis(double du, double dv, double out[kTerms])
    {
        out[0] = 1.0, out[1] = du, out[2] = dv, out[3] = du * du, out[4] = du * dv, out[5] = dv * dv;
    }

    // Householder QR of the design matrix `rows` (kTerms + 3 columns: design
    // then xyz) and the minimum-norm solution of the triangle by one-sided
    // Jacobi rotations, dropping singular values below numpy's rcond.
    void solve(std::vector<std::array<double, kTerms + 3>>& rows)
    {
        const size_t n = rows.size();
        for (size_t k = 0; k < kTerms && k < n; ++k) {
            double squared = 0.0;
            for (size_t i = k; i < n; ++i)
                squared += rows[i][k] * rows[i][k];
            const double alpha = rows[k][k] > 0 ? -std::sqrt(squared) : std::sqrt(squared);
            if (alpha == 0.0)
                continue;
            const double head = rows[k][k] - alpha;  // reflector (head, rows[k+1..][k])
            const double scale = -1.0 / (alpha * head);
            double sum[kTerms + 3] = {};
            for (size_t c = k + 1; c < kTerms + 3; ++c)
                sum[c] = head * rows[k][c];
            for (size_t i = k + 1; i < n; ++i)
                for (size_t c = k + 1; c < kTerms + 3; ++c)
                    sum[c] += rows[i][k] * rows[i][c];
            for (size_t c = k + 1; c < kTerms + 3; ++c)
                rows[k][c] -= scale * sum[c] * head;
            for (size_t i = k + 1; i < n; ++i)
                for (size_t c = k + 1; c < kTerms + 3; ++c)
                    rows[i][c] -= scale * sum[c] * rows[i][k];
            rows[k][k] = alpha;
            for (size_t i = k + 1; i < n; ++i)
                rows[i][k] = 0.0;
        }
        const double cutoff = std::numeric_limits<double>::epsilon()
            * static_cast<double>(std::max<size_t>(n, kTerms));
        // R = U S V^T by rotating the columns of R until they are orthogonal.
        double a[kTerms][kTerms] = {}, v[kTerms][kTerms] = {}, rhs[kTerms][3] = {};
        for (size_t i = 0; i < kTerms; ++i) {
            v[i][i] = 1.0;
            for (size_t j = i; i < n && j < kTerms; ++j)
                a[i][j] = rows[i][j];
            for (size_t c = 0; i < n && c < 3; ++c)
                rhs[i][c] = rows[i][kTerms + c];
        }
        for (int sweep = 0; sweep < 60; ++sweep) {
            bool rotated = false;
            for (int p = 0; p < kTerms; ++p)
                for (int q = p + 1; q < kTerms; ++q) {
                    double pp = 0, qq = 0, pq = 0;
                    for (int i = 0; i < kTerms; ++i)
                        pp += a[i][p] * a[i][p], qq += a[i][q] * a[i][q], pq += a[i][p] * a[i][q];
                    if (pq == 0.0 || std::abs(pq) <= 1e-16 * std::sqrt(pp * qq))
                        continue;
                    rotated = true;
                    const double tau = (qq - pp) / (2.0 * pq);
                    const double t = (tau >= 0 ? 1.0 : -1.0) / (std::abs(tau) + std::sqrt(1.0 + tau * tau));
                    const double c = 1.0 / std::sqrt(1.0 + t * t), s = c * t;
                    for (int i = 0; i < kTerms; ++i) {
                        const double ap = a[i][p], vp = v[i][p];
                        a[i][p] = c * ap - s * a[i][q], a[i][q] = s * ap + c * a[i][q];
                        v[i][p] = c * vp - s * v[i][q], v[i][q] = s * vp + c * v[i][q];
                    }
                }
            if (!rotated)
                break;
        }
        double squared[kTerms] = {}, largest = 0.0;
        for (int j = 0; j < kTerms; ++j) {
            for (int i = 0; i < kTerms; ++i)
                squared[j] += a[i][j] * a[i][j];
            largest = std::max(largest, squared[j]);
        }
        for (auto& row : coefficient)
            std::fill(row, row + 3, 0.0);
        for (int j = 0; j < kTerms; ++j) {
            if (std::sqrt(squared[j]) <= cutoff * std::sqrt(largest))
                continue;
            for (int c = 0; c < 3; ++c) {
                double dot = 0.0;
                for (int i = 0; i < kTerms; ++i)
                    dot += a[i][j] * rhs[i][c];
                for (int i = 0; i < kTerms; ++i)
                    coefficient[i][c] += v[i][j] * (dot / squared[j]);
            }
        }
    }
};

}  // namespace vc::grow
