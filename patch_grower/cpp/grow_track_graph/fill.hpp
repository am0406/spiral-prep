// GraphLatticeGrower.fill_points: Catmull-Rom densification across rails.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include "lattice.hpp"
#include "numeric.hpp"

namespace vc::grow {

// numpy.interp for xs[j] <= x < xs[j + 1], or x at the last node j.
inline double interp(double x, const double* xs, const double* ys, size_t count, size_t j)
{
    if (j + 1 == count || xs[j] == x)
        return ys[j];
    return (ys[j + 1] - ys[j]) / (xs[j + 1] - xs[j]) * (x - xs[j]) + ys[j];
}

inline size_t last_not_above(double x, const double* xs, size_t count)
{
    return static_cast<size_t>(std::upper_bound(xs, xs + count, x) - xs) - 1;
}

struct FillPoints { std::vector<double> uv, xyz; };

// Per accepted track (in order), the sorted arclengths of its surviving points.
inline FillPoints fill_points(const GraphLatticeGrower& grower,
                              const std::vector<std::vector<double>>& kept_arcs, double spacing,
                              double fill_gap)
{
    const double uv_radius = grower.uv_radius();
    using Control = std::array<double, 4>;  // transverse coordinate, x, y, z
    struct Rail {                           // _monotone_param: parallel increasing
        int32_t track;
        const std::vector<double>* kept;
        std::vector<double> parallel, s, transverse;
    };
    FillPoints out;
    for (int family = 0; family < 2; ++family) {
        std::vector<Rail> rails;
        double t_lo = kUnbounded, t_hi = -kUnbounded;
        for (size_t i = 0; i < grower.accepted().size(); ++i) {
            const int32_t track = grower.accepted()[i];
            const TrackUV& tuv = grower.track_uv(track);
            if (tuv.gauge || tuv.family != family || tuv.anchors.size() < 2)
                continue;
            const auto parallel = [&](const Anchor& a) { return family == 0 ? a.u : a.v; };
            const double sign = parallel(tuv.anchors.back()) >= parallel(tuv.anchors.front()) ? 1.0 : -1.0;
            Rail rail{track, &kept_arcs[i], {}, {}, {}};
            for (const Anchor& a : tuv.anchors) {
                if (!rail.parallel.empty() && !(sign * (parallel(a) - rail.parallel.back()) > 0.1))
                    continue;
                rail.parallel.push_back(parallel(a));
                rail.s.push_back(a.s);
                rail.transverse.push_back(family == 0 ? a.v : a.u);
            }
            if (rail.parallel.size() < 2)
                continue;
            if (sign < 0) {
                std::reverse(rail.parallel.begin(), rail.parallel.end());
                std::reverse(rail.s.begin(), rail.s.end());
                std::reverse(rail.transverse.begin(), rail.transverse.end());
            }
            t_lo = std::min(t_lo, rail.parallel.front());
            t_hi = std::max(t_hi, rail.parallel.back());
            rails.push_back(std::move(rail));
        }
        if (rails.size() < 2)
            continue;
        t_lo = std::max(-uv_radius, t_lo);
        t_hi = std::min(uv_radius, t_hi);
        if (t_hi <= t_lo)
            continue;
        const Arange t_grid(t_lo, t_hi + 1e-9, spacing);
        std::vector<std::vector<Control>> per_t(static_cast<size_t>(t_grid.size));
        for (const Rail& rail : rails) {
            const std::vector<double>& kept = *rail.kept;
            if (kept.empty())
                continue;
            const TrackUV& tuv = grower.track_uv(rail.track);
            const int32_t* zyx = grower.points(rail.track);
            const size_t anchors = rail.parallel.size(), count = tuv.cumulative.size();
            auto i = static_cast<int64_t>(std::max(0.0, std::floor((rail.parallel.front() - t_lo) / spacing) - 1));
            for (; i < t_grid.size && t_grid[i] <= rail.parallel.back(); ++i) {
                const double t = t_grid[i];
                if (t < rail.parallel.front())
                    continue;
                const size_t j = last_not_above(t, rail.parallel.data(), anchors);
                const double s = interp(t, rail.parallel.data(), rail.s.data(), anchors, j);
                const double q = interp(t, rail.parallel.data(), rail.transverse.data(), anchors, j);
                // Trimmed rail regions spawn no fill.
                const auto right = std::lower_bound(kept.begin(), kept.end(), s);
                const double after = right == kept.end() ? kept.back() : *right;
                const double before = right == kept.begin() ? kept.front() : *(right - 1);
                if (!(std::min(std::abs(s - before), std::abs(after - s)) <= 8.0) || std::abs(q) > uv_radius
                    || !tuv.in_ok_span(s))
                    continue;
                const size_t k = s >= tuv.cumulative.back() ? count - 1
                    : last_not_above(std::max(s, 0.0), tuv.cumulative.data(), count);
                Control control{q, 0, 0, 0};
                for (int c = 0; c < 3; ++c) {
                    const double here = zyx[3 * k + 2 - c];
                    control[1 + c] = here;
                    if (k + 1 < count && s > tuv.cumulative[k])
                        control[1 + c] = (zyx[3 * k + 5 - c] - here)
                            / (tuv.cumulative[k + 1] - tuv.cumulative[k]) * (s - tuv.cumulative[k]) + here;
                }
                per_t[static_cast<size_t>(i)].push_back(control);
            }
        }
        std::vector<Control> row;
        for (int64_t i_t = 0; i_t < t_grid.size; ++i_t) {
            std::vector<Control>& controls = per_t[static_cast<size_t>(i_t)];
            if (controls.size() < 2)
                continue;
            std::sort(controls.begin(), controls.end());
            row.clear();
            for (const Control& control : controls)
                if (row.empty() || control[0] - row.back()[0] > 0.5)
                    row.push_back(control);
            const double t = t_grid[i_t];
            for (size_t i = 0; i + 1 < row.size(); ++i) {
                const Control &p1 = row[i], &p2 = row[i + 1];
                const double gap = p2[0] - p1[0];
                if (gap <= spacing || gap > fill_gap)
                    continue;
                // Four controls and their knots; a missing outer one is mirrored.
                Control p0, p3;
                for (int c = 0; c < 4; ++c) {
                    p0[c] = i > 0 ? row[i - 1][c] : 2 * p1[c] - p2[c];
                    p3[c] = i + 2 < row.size() ? row[i + 2][c] : 2 * p2[c] - p1[c];
                }
                const double k0 = p0[0], k1 = p1[0], k2 = p2[0], k3 = p3[0];
                const Arange qs(k1 + spacing, k2 - 1e-6, spacing);
                for (int64_t n = 0; n < qs.size; ++n) {
                    const double q = qs[n];
                    if (!(std::abs(q) <= uv_radius))
                        continue;
                    // _catmull_rom_segments
                    const double a = (q - k0) / (k1 - k0), b = (q - k1) / (k2 - k1);
                    const double c = (q - k2) / (k3 - k2), d = (q - k0) / (k2 - k0);
                    const double e = (q - k1) / (k3 - k1), one_b = 1.0 - b;
                    const double w0 = one_b * (1.0 - d) * (1.0 - a);
                    const double w1 = one_b * ((1.0 - d) * a + d * one_b) + b * (1.0 - e) * one_b;
                    const double w2 = one_b * d * b + b * ((1.0 - e) * b + e * (1.0 - c));
                    const double w3 = b * e * c;
                    if (family == 0)
                        out.uv.insert(out.uv.end(), {t, q});
                    else
                        out.uv.insert(out.uv.end(), {q, t});
                    for (int x = 1; x < 4; ++x)
                        out.xyz.push_back(w0 * p0[x] + w1 * p1[x] + w2 * p2[x] + w3 * p3[x]);
                }
            }
        }
    }
    return out;
}

}  // namespace vc::grow
