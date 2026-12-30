// GraphLatticeGrower.refine_uv.
#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <vector>

#include "lattice.hpp"
#include "lsqr.hpp"
#include "numeric.hpp"

namespace vc::grow {

struct RefineStats { size_t nodes; double median_shift, p95_shift; };

// Global least-squares pass over the anchor graph: anchors shared by tracks
// are one node, consecutive anchors demand an arclength step in the parallel
// coordinate and none in the transverse one.
template <typename MakeVector>
RefineStats refine_uv(GraphLatticeGrower& grower, MakeVector&& make_vector,
                      double transverse_weight = 0.25, double stay_weight = 0.05)
{
    struct UV { double u, v; bool operator==(const UV&) const = default; };
    struct Hash {
        size_t operator()(const UV& key) const
        {
            // + 0.0 folds -0.0 into 0.0, which compare equal.
            const auto a = std::bit_cast<uint64_t>(key.u + 0.0), b = std::bit_cast<uint64_t>(key.v + 0.0);
            return (a ^ (b * 0x9E3779B97F4A7C15ull)) * 0xBF58476D1CE4E5B9ull >> 16;
        }
    };
    std::unordered_map<UV, int32_t, Hash> node_of;
    std::vector<UV> current;
    std::vector<int32_t> nodes;
    std::vector<Difference> rows[2];
    for (const int32_t track : grower.accepted()) {
        const TrackUV& tuv = grower.track_uv(track);
        for (size_t i = 0; i < tuv.anchors.size(); ++i) {
            const Anchor& b = tuv.anchors[i];
            const auto [found, fresh] = node_of.try_emplace({b.u, b.v}, static_cast<int32_t>(current.size()));
            if (fresh)
                current.push_back({b.u, b.v});
            nodes.push_back(found->second);
            if (!i)
                continue;
            const Anchor& a = tuv.anchors[i - 1];
            const int32_t n1 = nodes[nodes.size() - 2], n2 = nodes.back();
            const double ds = b.s - a.s;
            if (n1 == n2 || ds <= 0)
                continue;
            const UV &from = current[n1], &to = current[n2];
            const double step = tuv.family == 0 ? to.u - from.u : to.v - from.v;
            const int parallel = tuv.family == 0 ? 0 : 1;
            rows[parallel].push_back({n2, n1, 1.0, (step >= 0 ? 1.0 : -1.0) * ds});
            rows[1 - parallel].push_back({n2, n1, transverse_weight, 0.0});
        }
    }
    const size_t n = current.size();
    std::vector<double> refined[2];
    for (int coord = 0; coord < 2; ++coord) {
        const NumpyVector u = make_vector(rows[coord].size() + n), v = make_vector(n);
        double* b = u.data;
        for (const Difference& row : rows[coord])
            *b++ = row.weight * row.target;
        for (const UV& node : current)
            *b++ = stay_weight * (coord == 0 ? node.u : node.v);
        refined[coord] = DifferenceLsqr(rows[coord], stay_weight, u, v).solve();
    }
    size_t at = 0;
    for (const int32_t track : grower.accepted())
        for (Anchor& anchor : grower.track_uv(track).anchors) {
            const int32_t node = nodes[at++];
            anchor.u = refined[0][node];
            anchor.v = refined[1][node];
        }
    std::vector<double> shift(n);
    for (size_t i = 0; i < n; ++i) {
        const double du = refined[0][i] - current[i].u, dv = refined[1][i] - current[i].v;
        shift[i] = std::sqrt(du * du + dv * dv);
    }
    std::sort(shift.begin(), shift.end());
    if (!n)
        return {0, 0.0, 0.0};
    return {n, n % 2 ? shift[n / 2] : (shift[n / 2 - 1] + shift[n / 2]) / 2, quantile(shift, 0.95)};
}

}  // namespace vc::grow
