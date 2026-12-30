// class GraphLatticeGrower of grow_track_graph.py, method by method, with the
// same names. Every floating-point operation is done in the order Python does
// it, so accepted tracks, anchors, spans and counters are identical.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "numeric.hpp"
#include "quadric.hpp"

namespace vc::grow {

// The members of an uncompressed NPZ are memory-mapped at any byte offset.
template <typename T>
struct Unaligned {
    const unsigned char* bytes = nullptr;
    T operator[](int64_t index) const
    {
        T value;
        std::memcpy(&value, bytes + index * static_cast<int64_t>(sizeof(T)), sizeof(T));
        return value;
    }
};

// PackedTracks and CrossingCsr: borrowed pointers into the memory-mapped files.
struct Stores {
    int64_t track_count = 0;
    const int32_t* coordinates = nullptr;  // z, y, x
    const int64_t* offsets = nullptr;
    const int8_t* family_codes = nullptr;
    const double* arclengths = nullptr;
    Unaligned<int64_t> crossing_offsets;
    Unaligned<int32_t> partners, self_local, partner_local;
    Unaligned<double> positions;
};

struct Parameters {
    double uv_radius, pair_tol_abs, pair_tol_frac, transverse_frac, extrap_limit;
    int min_obs;
    double min_track_arclength, anchor_reach;
    int min_connect;
    double evidence_spacing, rail_agree_frac;
    int rail_min_votes;
    double proposal_agree_frac;
    int span_witnesses;
    double witness_min_offset, witness_max_offset, witness_shear_tol;
    bool trim_bridges;
    double max_span, blind_gap;
    bool anchor_corroborate;
    double growth_min_span;
};

// The counters of GraphLatticeGrower.diag. The metadata lists them in the order
// they were first incremented, as collections.Counter does.
enum class Count {
    bootstrap_ambiguous_tangent, bootstrap_accepted, obs_extrapolation_limit, obs_outside_radius,
    lattice_underconnected, orientation_flip_reject, lattice_disagree_reject,
    graph_growth_narrow_reject, rail_discarded, lattice_lost_support, accepted, knitted_anchors,
    iterations, growth_cycles, growth_stop_exhausted, grow_seconds, graph_trimmed,
    graph_no_evidence_drop, graph_span_too_long, graph_fixpoint_iterations, graph_span_published,
    graph_span_rejected, graph_anchor_uncorroborated, graph_finalize_seconds,
    gap_window_published, gap_window_reject, end_window_published, size
};
inline constexpr const char* kCountNames[] = {
    "bootstrap_ambiguous_tangent", "bootstrap_accepted", "obs_extrapolation_limit", "obs_outside_radius",
    "lattice_underconnected", "orientation_flip_reject", "lattice_disagree_reject",
    "graph_growth_narrow_reject", "rail_discarded", "lattice_lost_support", "accepted", "knitted_anchors",
    "iterations", "growth_cycles", "growth_stop_exhausted", "grow_seconds", "graph_trimmed",
    "graph_no_evidence_drop", "graph_span_too_long", "graph_fixpoint_iterations", "graph_span_published",
    "graph_span_rejected", "graph_anchor_uncorroborated", "graph_finalize_seconds",
    "gap_window_published", "gap_window_reject", "end_window_published"};
static_assert(std::size(kCountNames) == static_cast<size_t>(Count::size));

struct Diagnostics {
    std::array<double, static_cast<size_t>(Count::size)> value{};
    std::vector<Count> order;

    double& operator[](Count key)
    {
        double& slot = value[static_cast<size_t>(key)];
        if (slot == 0.0 && std::find(order.begin(), order.end(), key) == order.end())
            order.push_back(key);
        return slot;
    }
};

struct Anchor { double s, u, v; };
struct Span { double lo, hi; };
// One crossing that supports a track: position on it, UV, the partner track
// (local id) and the position on the partner.
struct Evidence { double s, u, v; int32_t partner; double s_partner; };

// TrackUV: piecewise-linear UV parameterization of one accepted track.
struct TrackUV {
    int family = 0;
    double sign = 1.0;
    bool gauge = false, bootstrap = false;
    std::optional<double> verified_lo, verified_hi;
    std::vector<Anchor> anchors;
    std::vector<Span> ok_spans;
    std::vector<Evidence> evidence;
    std::vector<double> cumulative;  // PackedTracks.cumulative_length

    static void add_span(std::vector<Span>& spans, double lo, double hi)
    {
        if (hi <= lo)
            return;
        const Span added{lo, hi};
        spans.insert(std::upper_bound(spans.begin(), spans.end(), added,
            [](const Span& a, const Span& b) { return a.lo < b.lo || (a.lo == b.lo && a.hi < b.hi); }), added);
        size_t last = 0;
        for (size_t i = 1; i < spans.size(); ++i) {
            if (spans[i].lo <= spans[last].hi + 1.0)
                spans[last].hi = std::max(spans[last].hi, spans[i].hi);
            else
                spans[++last] = spans[i];
        }
        spans.resize(last + 1);
    }
    void add_ok_span(double lo, double hi) { add_span(ok_spans, lo, hi); }

    bool in_ok_span(double s, double slack = 1.0) const
    {
        if (gauge)
            return true;
        for (const Span& span : ok_spans)
            if (span.lo - slack <= s && s <= span.hi + slack)
                return true;
        return false;
    }

    std::vector<Span> ok_gaps() const
    {
        std::vector<Span> gaps;
        if (gauge || anchors.empty())
            return gaps;
        const double hi = anchors.back().s;
        double cursor = anchors.front().s;
        for (const Span& span : ok_spans) {
            if (span.lo > cursor)
                gaps.push_back({cursor, std::min(span.lo, hi)});
            cursor = std::max(cursor, span.hi);
            if (cursor >= hi)
                break;
        }
        if (cursor < hi)
            gaps.push_back({cursor, hi});
        std::erase_if(gaps, [](const Span& gap) { return !(gap.hi - gap.lo > 1.0); });
        return gaps;
    }

    double direction() const  // _sign
    {
        if (anchors.size() < 2)
            return sign;
        const Anchor &first = anchors.front(), &last = anchors.back();
        const double d = family == 0 ? last.u - first.u : last.v - first.v;
        return d * (last.s - first.s) >= 0 ? 1.0 : -1.0;
    }

    bool uv_at(double s, double extrap_limit, double& u, double& v) const
    {
        if (anchors.empty())
            return false;
        const Anchor &first = anchors.front(), &last = anchors.back();
        if (s > first.s && s < last.s) {
            const auto above = std::upper_bound(anchors.begin(), anchors.end(), s,
                [](double value, const Anchor& anchor) { return value < anchor.s; });
            const Anchor &b = *above, &a = *(above - 1);
            const double t = b.s == a.s ? 0.0 : (s - a.s) / (b.s - a.s);
            u = a.u + t * (b.u - a.u);
            v = a.v + t * (b.v - a.v);
            return true;
        }
        // A track whose anchors span only a few voxels has no reliable
        // orientation: it may not vouch far beyond its anchored span.
        double span = last.s - first.s;
        if (anchors.size() == 1)
            span = gauge ? kUnbounded : 0.0;
        const double credit = !gauge && span < 15.0 && !verified_lo ? 20.0 : 60.0;
        const bool before = s <= first.s;
        const Anchor& end = before ? first : last;
        const double gap = before ? first.s - s : s - last.s;
        if (gap > extrap_limit)
            return false;
        if (!gauge) {
            const double lo = verified_lo ? std::min(first.s, *verified_lo) : first.s;
            const double hi = verified_hi ? std::max(last.s, *verified_hi) : last.s;
            if (before ? s < lo - credit : s > hi + credit)
                return false;
        }
        const double step = before ? -(direction() * gap) : direction() * gap;
        u = family == 0 ? end.u + step : end.u;
        v = family == 0 ? end.v : end.v + step;
        return true;
    }

    void add_anchor(double s, double u, double v)
    {
        anchors.insert(std::upper_bound(anchors.begin(), anchors.end(), s,
            [](double value, const Anchor& anchor) { return value < anchor.s; }), Anchor{s, u, v});
    }
};

// Points of the published surface, one contiguous block per accepted track.
struct SurfacePoints {
    std::vector<double> uv, xyz, arcs;
    std::vector<int64_t> track_ids;
};

class GraphLatticeGrower {
public:
    GraphLatticeGrower(const Stores& stores, const Parameters& parameters)
        : stores_(stores), p_(parameters), slots_(1u << 15, Slot{-1, -1}) {}

    Diagnostics diag;

    double uv_radius() const { return p_.uv_radius; }
    // Local ids, in the order the tracks were accepted.
    const std::vector<int32_t>& accepted() const { return accepted_; }
    std::vector<int64_t> discarded_rows() const
    {
        std::vector<int64_t> rows;
        for (const Track& track : tracks_)
            if (track.state == State::discarded)
                rows.push_back(track.row);
        return rows;
    }
    int64_t row(int32_t track) const { return tracks_[track].row; }
    const int32_t* points(int32_t track) const  // z, y, x of every point
    {
        return stores_.coordinates + 3 * stores_.offsets[tracks_[track].row];
    }
    TrackUV& track_uv(int32_t track) { return uvs_[tracks_[track].uv]; }
    const TrackUV& track_uv(int32_t track) const { return uvs_[tracks_[track].uv]; }

    void grow_lattice(int64_t seed_row);
    void finalize_graph();
    SurfacePoints surface_points_arcs(double rast_extrap = 100.0) const;
    int publish_consensus_gaps(const double* uv_kept, const double* xyz_kept, size_t count,
                               double window, double tol, double reach_uv, int min_neighbors,
                               double max_extend);

private:
    enum class State : uint8_t { free, accepted, discarded };
    // A track the grower has met, under a small local id.
    struct Track {
        int64_t row;
        int32_t uv = -1;  // index into uvs_ once accepted
        int8_t family;
        State state = State::free;
        bool listed = false;  // crossings already copied to incidences_
        int64_t first = 0, last = 0;
    };
    // CrossingCsr.incident, reduced to partners of the other family.
    struct Incidence { int32_t partner, local, partner_local; double position; };
    struct Slot { int64_t row; int32_t track; };
    struct Observation { double s, u, v; int32_t partner; double s_partner; };
    struct Proposal { int32_t track; std::vector<Observation> chosen; };
    struct Crosser { int32_t track; double s, q; };
    struct Witness { int32_t track; double lo, hi; };
    struct PublishedSpan { double lo, hi; std::vector<Witness> witnesses; bool blind, ok; };

    int32_t track_of(int64_t row);
    std::pair<const Incidence*, const Incidence*> incident(int32_t track);
    int64_t length(int32_t track) const
    {
        const int64_t row = tracks_[track].row;
        return stores_.offsets[row + 1] - stores_.offsets[row];
    }
    TrackUV& accept(int32_t track);
    void discard(int32_t track) { tracks_[track].state = State::discarded; }
    void compact_accepted()
    {
        std::erase_if(accepted_, [&](int32_t t) { return tracks_[t].state != State::accepted; });
    }
    bool is_accepted(int32_t track) const { return tracks_[track].state == State::accepted; }
    bool inside_uv_radius(double u, double v) const
    {
        return !(std::abs(u) > p_.uv_radius || std::abs(v) > p_.uv_radius);
    }

    void bootstrap_tracks(int32_t seed);
    bool tangent(int32_t track, int64_t local, double out[3]) const;
    void candidates(int family, std::vector<int32_t>& out);
    void observations(int32_t candidate, std::vector<Observation>& out);
    void consistent_subset(int family, const std::vector<Observation>& obs,
                           std::vector<Observation>& chosen);
    size_t distinct_partners(const std::vector<Observation>& obs);
    bool growth_rejected(const std::vector<Observation>& chosen);
    int iterate(int family);
    void trim_bridges();
    int rebuild_anchors();
    void rail_crossers(std::vector<std::vector<Crosser>>& crossers);
    void span_witnesses(int32_t track, const Evidence& e_i, const Evidence& e_j,
                        const std::vector<std::vector<Crosser>>& crossers, std::vector<Witness>& hits);
    void graph_spans();

    enum class Verdict { pass, fail, frontier };
    Verdict window_on_surface(const TrackUV& tuv, const int32_t* zyx, double w_lo, double w_hi,
                              const NeighborGrid& tree, double tol, double reach_uv, int min_neighbors);

    // A mark per track that is cleared by starting a new round.
    uint32_t new_round() { mark_.resize(tracks_.size(), 0); return ++round_; }

    Stores stores_;
    Parameters p_;
    std::vector<Track> tracks_;
    std::vector<Slot> slots_;  // open-addressing table: track row -> local id
    std::vector<Incidence> incidences_;
    std::vector<TrackUV> uvs_;
    std::vector<int32_t> accepted_;  // insertion order of the Python dict
    int32_t seed_ = -1;
    std::vector<uint32_t> mark_;
    uint32_t round_ = 0;
    std::vector<int32_t> tally_, tally2_;
    std::vector<uint64_t> bits_, selected_;
    std::vector<std::array<double, 5>> samples_;
    std::vector<std::array<double, QuadricFit::kTerms + 3>> design_;
    std::vector<double> residuals_;
};

inline int32_t GraphLatticeGrower::track_of(int64_t row)
{
    if (2 * tracks_.size() >= slots_.size()) {
        std::vector<Slot> larger(2 * slots_.size(), Slot{-1, -1});
        slots_.swap(larger);
        for (size_t i = 0; i < tracks_.size(); ++i) {
            size_t at = (static_cast<uint64_t>(tracks_[i].row) * 0x9E3779B97F4A7C15ull >> 32) & (slots_.size() - 1);
            while (slots_[at].row >= 0)
                at = (at + 1) & (slots_.size() - 1);
            slots_[at] = {tracks_[i].row, static_cast<int32_t>(i)};
        }
    }
    size_t at = (static_cast<uint64_t>(row) * 0x9E3779B97F4A7C15ull >> 32) & (slots_.size() - 1);
    while (slots_[at].row >= 0) {
        if (slots_[at].row == row)
            return slots_[at].track;
        at = (at + 1) & (slots_.size() - 1);
    }
    const auto track = static_cast<int32_t>(tracks_.size());
    slots_[at] = {row, track};
    tracks_.push_back({.row = row, .family = stores_.family_codes[row]});
    return track;
}

inline auto GraphLatticeGrower::incident(int32_t track) -> std::pair<const Incidence*, const Incidence*>
{
    if (!tracks_[track].listed) {
        const int64_t row = tracks_[track].row, first = static_cast<int64_t>(incidences_.size());
        const int64_t begin = stores_.crossing_offsets[row], end = stores_.crossing_offsets[row + 1];
        bool ascending = true;
        for (int64_t record = begin; record < end; ++record) {
            const int32_t partner_row = stores_.partners[record];
            ascending &= record == begin || stores_.partners[record - 1] < partner_row;
            const Incidence found{track_of(partner_row), stores_.self_local[record],
                                  stores_.partner_local[record], stores_.positions[record]};
            // Partners are stored in ascending order, once each; a store
            // that repeats a crossing keeps the first record.
            if (tracks_[found.partner].family == tracks_[track].family
                || (!ascending && std::any_of(incidences_.begin() + first, incidences_.end(),
                    [&](const Incidence& x) {
                        return x.partner == found.partner && x.local == found.local
                            && x.partner_local == found.partner_local;
                    })))
                continue;
            incidences_.push_back(found);
        }
        tracks_[track].listed = true;
        tracks_[track].first = first;
        tracks_[track].last = static_cast<int64_t>(incidences_.size());
    }
    return {incidences_.data() + tracks_[track].first, incidences_.data() + tracks_[track].last};
}

inline TrackUV& GraphLatticeGrower::accept(int32_t track)
{
    tracks_[track].state = State::accepted;
    tracks_[track].uv = static_cast<int32_t>(uvs_.size());
    accepted_.push_back(track);
    TrackUV& tuv = uvs_.emplace_back();
    tuv.family = tracks_[track].family;
    const int64_t count = length(track);
    const int32_t* zyx = points(track);
    tuv.cumulative.resize(static_cast<size_t>(count));
    double total = 0.0;
    for (int64_t i = 0; i < count; ++i) {
        if (i) {
            const double dz = static_cast<double>(zyx[3 * i]) - zyx[3 * i - 3];
            const double dy = static_cast<double>(zyx[3 * i + 1]) - zyx[3 * i - 2];
            const double dx = static_cast<double>(zyx[3 * i + 2]) - zyx[3 * i - 1];
            total += std::sqrt(dz * dz + dy * dy + dx * dx);
        }
        tuv.cumulative[static_cast<size_t>(i)] = total;
    }
    return tuv;
}

inline bool GraphLatticeGrower::tangent(int32_t track, int64_t local, double out[3]) const
{
    const int32_t* zyx = points(track);
    const int64_t lo = std::max<int64_t>(0, local - 2), hi = std::min(length(track) - 1, local + 2);
    if (hi <= lo)
        return false;
    double squared = 0.0;
    for (int c = 0; c < 3; ++c) {
        out[c] = static_cast<double>(zyx[3 * hi + c]) - zyx[3 * lo + c];
        squared += out[c] * out[c];
    }
    const double norm = std::sqrt(squared);
    if (!(norm > 0))
        return false;
    for (int c = 0; c < 3; ++c)
        out[c] /= norm;
    return true;
}

inline void GraphLatticeGrower::bootstrap_tracks(int32_t seed)
{
    double reference[3];
    bool have_reference = false;
    const auto [begin, end] = incident(seed);
    for (const Incidence* x = begin; x != end; ++x) {
        if (is_accepted(x->partner))
            continue;
        double u, v, direction[3], sign = 1.0;
        if (!track_uv(seed).uv_at(x->position, kUnbounded, u, v) || !inside_uv_radius(u, v)
            || !tangent(x->partner, x->partner_local, direction))
            continue;
        if (!have_reference) {
            std::copy_n(direction, 3, reference);
            have_reference = true;
        } else {
            const double dot = direction[0] * reference[0] + direction[1] * reference[1]
                + direction[2] * reference[2];
            if (std::abs(dot) < 0.3) {
                ++diag[Count::bootstrap_ambiguous_tangent];
                continue;
            }
            sign = dot > 0 ? 1.0 : -1.0;
        }
        TrackUV& tuv = accept(x->partner);
        const double s = tuv.cumulative.at(static_cast<size_t>(x->partner_local));
        tuv.anchors = {{s, u, v}};
        tuv.sign = sign;
        tuv.verified_lo = s - 60.0;
        tuv.verified_hi = s + 60.0;
        tuv.bootstrap = true;
        ++diag[Count::bootstrap_accepted];
    }
    // Evidence of the bootstrap anchors: their crossing with the seed.
    for (size_t i = 1; i < accepted_.size(); ++i) {
        const auto [first, last] = incident(accepted_[i]);
        TrackUV& tuv = track_uv(accepted_[i]);
        for (const Incidence* x = first; x != last; ++x) {
            if (x->partner == seed && std::abs(x->position - tuv.anchors[0].s) < 1e-6) {
                tuv.evidence.push_back({x->position, tuv.anchors[0].u, tuv.anchors[0].v, seed,
                    track_uv(seed).cumulative.at(static_cast<size_t>(x->partner_local))});
                break;
            }
        }
    }
}

inline void GraphLatticeGrower::grow_lattice(int64_t seed_row)
{
    seed_ = track_of(seed_row);
    if (length(seed_) < 2)
        throw std::invalid_argument("seed track too short");
    TrackUV& tuv = accept(seed_);
    const double total = tuv.cumulative.back();
    if (tuv.family == 0)
        tuv.anchors = {{0.0, -total / 2.0, 0.0}, {total, total / 2.0, 0.0}};
    else
        tuv.anchors = {{0.0, 0.0, -total / 2.0}, {total, 0.0, total / 2.0}};
    tuv.gauge = true;
    const int family = tuv.family;
    bootstrap_tracks(seed_);
    int iteration = 0, cycles = 0, changed = 1;
    while (changed) {
        ++cycles;
        // Seed-family proposals are judged first against bootstrap rails.
        changed = iterate(family);
        changed += iterate(1 - family);
        iteration += 2;
    }
    diag[Count::iterations] = iteration;
    diag[Count::growth_cycles] = cycles;
    diag[Count::growth_stop_exhausted] = 1;
}

// Tracks of the family that at least min_connect accepted rails cross, in the
// order the rails meet them.
inline void GraphLatticeGrower::candidates(int family, std::vector<int32_t>& out)
{
    out.clear();
    for (const int32_t rail : accepted_)
        if (tracks_[rail].family != family)
            incident(rail);
    const uint32_t round = new_round();
    tally_.resize(tracks_.size());   // rails seen
    tally2_.resize(tracks_.size());  // last rail seen
    for (const int32_t rail : accepted_) {
        if (tracks_[rail].family == family)
            continue;
        const auto [begin, end] = incident(rail);
        for (const Incidence* x = begin; x != end; ++x) {
            const int32_t candidate = x->partner;
            if (tracks_[candidate].state != State::free || tracks_[candidate].family != family)
                continue;
            if (mark_[candidate] != round) {
                mark_[candidate] = round;
                tally_[candidate] = 1;
                tally2_[candidate] = rail;
                out.push_back(candidate);
            } else if (tally2_[candidate] != rail) {
                tally2_[candidate] = rail;
                ++tally_[candidate];
            }
        }
    }
    std::erase_if(out, [&](int32_t candidate) {
        return tally_[candidate] < p_.min_connect
            || !(stores_.arclengths[tracks_[candidate].row] >= p_.min_track_arclength);
    });
}

// UV observations of a candidate from its accepted partners.
inline void GraphLatticeGrower::observations(int32_t candidate, std::vector<Observation>& out)
{
    out.clear();
    const auto [begin, end] = incident(candidate);
    for (const Incidence* x = begin; x != end; ++x) {
        if (!is_accepted(x->partner))
            continue;
        const TrackUV& tuv = track_uv(x->partner);
        const double s_partner = tuv.cumulative.at(static_cast<size_t>(x->partner_local));
        double u, v;
        if (!tuv.uv_at(s_partner, p_.extrap_limit, u, v)) {
            ++diag[Count::obs_extrapolation_limit];
            continue;
        }
        if (!inside_uv_radius(u, v)) {
            ++diag[Count::obs_outside_radius];
            continue;
        }
        out.push_back({x->position, u, v, x->partner, s_partner});
    }
}

// Greedy largest pairwise-consistent subset of observations sorted by
// arclength; empty when it does not corroborate the candidate.
inline void GraphLatticeGrower::consistent_subset(int family, const std::vector<Observation>& obs,
                                                  std::vector<Observation>& chosen)
{
    chosen.clear();
    const size_t n = obs.size();
    if (static_cast<int64_t>(n) < p_.min_obs)
        return;
    // One bit row per observation: which others it agrees with.
    const size_t words = (n + 63) / 64;
    bits_.assign((n + 2) * words, 0);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            const double ds = std::abs(obs[i].s - obs[j].s);
            const double du = obs[i].u - obs[j].u, dv = obs[i].v - obs[j].v;
            if (ds > 2.0 && !(std::abs(family == 0 ? dv : du) <= p_.transverse_frac * ds))
                continue;
            // The library hypot, as numpy, but only where it can matter.
            const double tol = std::max(p_.pair_tol_abs, p_.pair_tol_frac * ds);
            const double rough = std::abs(std::sqrt(du * du + dv * dv) - ds);
            const double margin = 1e-9 * (ds + tol);
            if (rough > tol + margin
                || (rough >= tol - margin && !(std::abs(std::hypot(du, dv) - ds) <= tol)))
                continue;
            bits_[i * words + j / 64] |= uint64_t{1} << (j % 64);
            bits_[j * words + i / 64] |= uint64_t{1} << (i % 64);
        }
    }
    uint64_t *allowed = &bits_[n * words], *best = allowed + words;
    std::vector<uint64_t>& selected = selected_;
    selected.resize(words);
    size_t best_size = 0;
    for (size_t i = 0; i < n && best_size < n; ++i) {
        const uint64_t* row = &bits_[i * words];
        size_t degree = 1;
        for (size_t w = 0; w < words; ++w)
            degree += static_cast<size_t>(std::popcount(row[w]));
        if (degree <= best_size)
            continue;
        // Agreement is symmetric, so an observation agrees with the whole
        // selection when it is left in the intersection of its rows.
        std::copy_n(row, words, allowed);
        std::fill(selected.begin(), selected.end(), 0);
        selected[i / 64] |= uint64_t{1} << (i % 64);
        size_t size = 1;
        for (size_t w = 0; w < words; ++w) {
            uint64_t rest = allowed[w];
            while (rest) {
                const int bit = std::countr_zero(rest);
                const uint64_t* other = &bits_[(64 * w + static_cast<size_t>(bit)) * words];
                selected[w] |= uint64_t{1} << bit;
                ++size;
                for (size_t k = w; k < words; ++k)
                    allowed[k] &= other[k];
                rest = bit == 63 ? 0 : allowed[w] & (~uint64_t{0} << (bit + 1));
            }
        }
        if (size > best_size) {
            best_size = size;
            std::copy_n(selected.data(), words, best);
        }
    }
    for (size_t i = 0; i < n; ++i)
        if (best[i / 64] >> (i % 64) & 1)
            chosen.push_back(obs[i]);
    // Two distinct partners make a corroboration.
    if (static_cast<int64_t>(chosen.size()) < p_.min_obs || distinct_partners(chosen) < 2) {
        chosen.clear();
        return;
    }
    // Global orientation: the parallel coordinate is monotone in arclength.
    int up = 0, down = 0;
    for (size_t i = 1; i < chosen.size(); ++i) {
        const double ds = chosen[i].s - chosen[i - 1].s;
        const double dp = family == 0 ? chosen[i].u - chosen[i - 1].u : chosen[i].v - chosen[i - 1].v;
        if (ds > 2.0 && std::abs(dp) > 2.0)
            ++(dp > 0 ? up : down);
    }
    if (up && down) {
        ++diag[Count::orientation_flip_reject];
        chosen.clear();
    }
}

inline size_t GraphLatticeGrower::distinct_partners(const std::vector<Observation>& obs)
{
    const uint32_t round = new_round();
    size_t count = 0;
    for (const Observation& o : obs) {
        count += mark_[o.partner] != round;
        mark_[o.partner] = round;
    }
    return count;
}

// _growth_rejection: a frontier supported only by a narrow bundle of rails.
inline bool GraphLatticeGrower::growth_rejected(const std::vector<Observation>& chosen)
{
    if (p_.growth_min_span <= 0.0 || !(chosen.back().s - chosen.front().s < p_.growth_min_span))
        return false;
    ++diag[Count::graph_growth_narrow_reject];
    return true;
}

// Grow one family; returns how many tracks were accepted or discarded.
inline int GraphLatticeGrower::iterate(int family)
{
    std::vector<int32_t> proposed;
    candidates(family, proposed);
    std::vector<Proposal> provisional;
    std::vector<int32_t> agree(tracks_.size(), 0), total(tracks_.size(), 0), voted;
    std::vector<Observation> obs, thinned, chosen;
    for (const int32_t candidate : proposed) {
        observations(candidate, obs);
        std::stable_sort(obs.begin(), obs.end(),
                         [](const Observation& a, const Observation& b) { return a.s < b.s; });
        // _thin_spaced: a bundle of near-coincident rails is one witness.
        thinned.clear();
        for (const Observation& o : obs)
            if (thinned.empty() || !(o.s - thinned.back().s < p_.evidence_spacing))
                thinned.push_back(o);
        consistent_subset(family, thinned, chosen);
        const size_t partners = distinct_partners(chosen);  // marks the chosen partners
        if (static_cast<int64_t>(partners) < p_.min_connect) {
            ++diag[Count::lattice_underconnected];
            continue;
        }
        const uint32_t round = round_;
        const double lo = chosen.front().s, hi = chosen.back().s;
        if (p_.proposal_agree_frac > 0.0) {
            // Geometric disagreement with too many of the spaced rails a
            // proposal straddles makes the proposal itself suspect.
            std::vector<int32_t> straddled;
            for (const Observation& o : thinned)
                if (mark_[o.partner] != round && lo <= o.s && o.s <= hi)
                    straddled.push_back(o.partner);
            std::sort(straddled.begin(), straddled.end());
            straddled.erase(std::unique(straddled.begin(), straddled.end()), straddled.end());
            if (static_cast<double>(partners)
                < p_.proposal_agree_frac * static_cast<double>(partners + straddled.size())) {
                ++diag[Count::lattice_disagree_reject];
                continue;
            }
        }
        if (growth_rejected(chosen))
            continue;
        for (const Observation& o : thinned) {
            const bool agrees = mark_[o.partner] == round;
            if (!agrees && !(lo <= o.s && o.s <= hi))
                continue;
            if (!total[o.partner]++)
                voted.push_back(o.partner);
            agree[o.partner] += agrees;
        }
        provisional.push_back({candidate, chosen});
    }
    // Rail vote: a rail mostly excluded by this round's consistent proposals
    // is on the wrong surface.
    int changed = 0;
    for (const int32_t rail : voted) {
        if (track_uv(rail).gauge || total[rail] < p_.rail_min_votes
            || !(agree[rail] < p_.rail_agree_frac * total[rail]))
            continue;
        discard(rail);
        ++diag[Count::rail_discarded];
        ++changed;
    }
    compact_accepted();
    for (auto& [candidate, support] : provisional) {
        std::erase_if(support, [&](const Observation& o) { return !is_accepted(o.partner); });
        if (static_cast<int64_t>(distinct_partners(support)) < p_.min_connect) {
            ++diag[Count::lattice_lost_support];
            continue;
        }
        if (growth_rejected(support))
            continue;
        TrackUV& tuv = accept(candidate);
        for (const Observation& o : support) {
            tuv.anchors.push_back({o.s, o.u, o.v});
            tuv.evidence.push_back({o.s, o.u, o.v, o.partner, o.s_partner});
        }
        ++changed;
        ++diag[Count::accepted];
        for (const Observation& o : support) {
            TrackUV& partner = track_uv(o.partner);
            if (partner.gauge || std::any_of(partner.anchors.begin(), partner.anchors.end(),
                    [&](const Anchor& a) { return std::abs(o.s_partner - a.s) < 2.0; }))
                continue;
            partner.add_anchor(o.s_partner, o.u, o.v);
            partner.evidence.push_back({o.s_partner, o.u, o.v, candidate, o.s});
            ++diag[Count::knitted_anchors];
        }
    }
    return changed;
}

inline void GraphLatticeGrower::finalize_graph()
{
    for (int pass = 0; pass < 5; ++pass) {
        if (p_.trim_bridges)
            trim_bridges();
        if (!rebuild_anchors())
            break;
    }
    graph_spans();
}

// Keep only tracks with two edge-disjoint paths to the seed.
inline void GraphLatticeGrower::trim_bridges()
{
    // Undirected evidence graph over the accepted tracks, each edge once.
    std::vector<int32_t>& index = tally_;
    index.assign(tracks_.size(), -1);
    const auto count = static_cast<int32_t>(accepted_.size());
    for (int32_t i = 0; i < count; ++i)
        index[accepted_[i]] = i;
    std::vector<std::pair<int32_t, int32_t>> edges;
    for (int32_t i = 0; i < count; ++i)
        for (const Evidence& e : track_uv(accepted_[i]).evidence)
            if (is_accepted(e.partner) && index[e.partner] != i)
                edges.push_back(std::minmax(i, index[e.partner]));
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    std::vector<int32_t> first(count + 1, 0), next, neighbor(2 * edges.size()), edge(2 * edges.size());
    for (const auto& [a, b] : edges)
        ++first[a + 1], ++first[b + 1];
    for (int32_t i = 0; i < count; ++i)
        first[i + 1] += first[i];
    next.assign(first.begin(), first.end() - 1);
    for (size_t k = 0; k < edges.size(); ++k) {
        const auto [a, b] = edges[k];
        neighbor[next[a]] = b, edge[next[a]++] = static_cast<int32_t>(k);
        neighbor[next[b]] = a, edge[next[b]++] = static_cast<int32_t>(k);
    }
    // Depth-first search from the seed. A track that cannot reach above its
    // own discovery hangs on a bridge, and so does everything below it.
    std::vector<int32_t> order, discovered(count, -1), low(count), parent(count, -1), parent_edge(count, -1), stack;
    next.assign(first.begin(), first.end() - 1);
    const int32_t root = index[seed_];
    discovered[root] = low[root] = 0;
    order.push_back(root);
    stack.push_back(root);
    while (!stack.empty()) {
        const int32_t a = stack.back();
        if (next[a] == first[a + 1]) {
            stack.pop_back();
            if (parent[a] >= 0)
                low[parent[a]] = std::min(low[parent[a]], low[a]);
            continue;
        }
        const int32_t k = next[a]++, b = neighbor[k];
        if (edge[k] == parent_edge[a])
            continue;
        if (discovered[b] >= 0) {
            low[a] = std::min(low[a], discovered[b]);
        } else {
            discovered[b] = low[b] = static_cast<int32_t>(order.size());
            parent[b] = a;
            parent_edge[b] = edge[k];
            order.push_back(b);
            stack.push_back(b);
        }
    }
    std::vector<uint8_t> keep(count, 0);
    for (const int32_t a : order)
        keep[a] = a == root || (keep[parent[a]] && low[a] < discovered[a]);
    for (int32_t i = 0; i < count; ++i) {
        if (keep[i])
            continue;
        discard(accepted_[i]);
        ++diag[Count::graph_trimmed];
    }
    compact_accepted();
}

// Anchors become the surviving evidence crossings; tracks left without a
// usable parameterization drop. Returns how many dropped.
inline int GraphLatticeGrower::rebuild_anchors()
{
    int dropped = 0;
    std::vector<Evidence> evidence;
    for (bool changed = true; changed;) {
        changed = false;
        for (const int32_t track : accepted_) {
            TrackUV& tuv = track_uv(track);
            if (!is_accepted(track) || tuv.gauge)
                continue;
            evidence = tuv.evidence;
            std::erase_if(evidence, [&](const Evidence& e) { return !is_accepted(e.partner); });
            std::stable_sort(evidence.begin(), evidence.end(),
                             [](const Evidence& a, const Evidence& b) { return a.s < b.s; });
            size_t kept = 0;
            for (const Evidence& e : evidence)
                if (!kept || !(e.s - evidence[kept - 1].s < 2.0))
                    evidence[kept++] = e;
            evidence.resize(kept);
            if (kept < (tuv.bootstrap ? 1u : 2u)) {
                discard(track);
                ++diag[Count::graph_no_evidence_drop];
                ++dropped;
                changed = true;
                continue;
            }
            tuv.evidence = evidence;
            tuv.anchors.clear();
            for (const Evidence& e : evidence)
                tuv.anchors.push_back({e.s, e.u, e.v});
        }
        compact_accepted();
    }
    return dropped;
}

// Per rail, every crossing with an accepted track of the other family: the
// track, the position on it and the rail's transverse coordinate there.
inline void GraphLatticeGrower::rail_crossers(std::vector<std::vector<Crosser>>& crossers)
{
    crossers.assign(tracks_.size(), {});
    for (const int32_t rail : accepted_) {
        const TrackUV& tuv = track_uv(rail);
        const auto [begin, end] = incident(rail);
        for (const Incidence* x = begin; x != end; ++x) {
            double u, v;
            if (is_accepted(x->partner) && tuv.uv_at(x->position, p_.extrap_limit, u, v))
                crossers[rail].push_back({x->partner,
                    track_uv(x->partner).cumulative.at(static_cast<size_t>(x->partner_local)),
                    tuv.family == 1 ? v : u});
        }
    }
}

// Tracks closing a quad T-R_i-W-R_j over the span (e_i, e_j), each with the
// arc interval of its own return path between the two rails.
inline void GraphLatticeGrower::span_witnesses(int32_t track, const Evidence& e_i, const Evidence& e_j,
    const std::vector<std::vector<Crosser>>& crossers, std::vector<Witness>& hits)
{
    hits.clear();
    if (e_i.partner == e_j.partner)
        return;
    const int family = track_uv(track).family;
    const double t_i = family == 0 ? e_i.v : e_i.u, t_j = family == 0 ? e_j.v : e_j.u;
    const double span = e_j.s - e_i.s;
    const double tol_arc = std::max(p_.pair_tol_abs, p_.pair_tol_frac * span);
    auto offset_ok = [&](double offset) {
        return p_.witness_min_offset <= std::abs(offset) && std::abs(offset) <= p_.witness_max_offset;
    };
    // The crossers of R_i at a usable offset, chained per track in order.
    struct Entry { double offset, s; int32_t next; };
    static thread_local std::vector<Entry> entries;
    entries.clear();
    std::vector<int32_t>&head = tally_, &tail = tally2_;
    const uint32_t round = new_round();
    for (const Crosser& w : crossers[e_i.partner]) {
        const double offset = w.q - t_i;
        if (w.track == track || !offset_ok(offset))
            continue;
        const auto at = static_cast<int32_t>(entries.size());
        entries.push_back({offset, w.s, -1});
        if (mark_[w.track] == round)
            entries[tail[w.track]].next = at;
        else
            mark_[w.track] = round, head[w.track] = at;
        tail[w.track] = at;
    }
    for (const Crosser& w : crossers[e_j.partner]) {
        const double offset = w.q - t_j;
        if (w.track == track || mark_[w.track] != round || !offset_ok(offset))
            continue;
        for (int32_t at = head[w.track]; at >= 0; at = entries[at].next) {
            const Entry& entry = entries[at];
            if (entry.offset * offset <= 0 || std::abs(entry.offset - offset) > p_.witness_shear_tol
                || std::abs(std::abs(w.s - entry.s) - span) > tol_arc)
                continue;
            mark_[w.track] = 0;  // one hit per witness
            hits.push_back({w.track, std::min(entry.s, w.s), std::max(entry.s, w.s)});
            break;
        }
    }
}

// Publish anchor neighborhoods plus cycle-corroborated spans. A span's
// witnesses only count while their own return intervals are covered by THEIR
// valid spans and anchor neighborhoods, so validity is a fixed point.
inline void GraphLatticeGrower::graph_spans()
{
    std::vector<std::vector<Crosser>> crossers;
    rail_crossers(crossers);
    tally_.resize(tracks_.size());
    tally2_.resize(tracks_.size());
    std::vector<std::vector<PublishedSpan>> spans(tracks_.size());
    for (const int32_t track : accepted_) {
        const TrackUV& tuv = track_uv(track);
        if (tuv.gauge)
            continue;
        for (size_t i = 1; i < tuv.evidence.size(); ++i) {
            const Evidence &e_i = tuv.evidence[i - 1], &e_j = tuv.evidence[i];
            PublishedSpan& span = spans[track].emplace_back(PublishedSpan{e_i.s, e_j.s, {}, false, false});
            span.blind = e_j.s - e_i.s <= p_.blind_gap;
            const bool too_long = e_j.s - e_i.s > p_.max_span;
            if (!span.blind && !too_long)
                span_witnesses(track, e_i, e_j, crossers, span.witnesses);
            if (too_long)
                ++diag[Count::graph_span_too_long];
            span.ok = !too_long && (span.blind || static_cast<int64_t>(span.witnesses.size()) >= p_.span_witnesses);
        }
    }
    // An anchor neighborhood counts always, or with anchor_corroborate only
    // on the seed or beside a valid span.
    auto anchor_counts = [&](const std::vector<PublishedSpan>& own, const TrackUV& tuv, size_t i) {
        return !p_.anchor_corroborate
            || (is_accepted(tuv.evidence[i].partner) && track_uv(tuv.evidence[i].partner).gauge)
            || (i > 0 && own[i - 1].ok) || (i < own.size() && own[i].ok);
    };
    std::vector<std::vector<Span>> covered(tracks_.size());
    auto rebuild_covered = [&] {
        for (const int32_t track : accepted_) {
            const TrackUV& tuv = track_uv(track);
            std::vector<Span>& out = covered[track];
            out.clear();
            if (tuv.gauge) {
                out.push_back({-1e18, 1e18});
                continue;
            }
            for (const PublishedSpan& span : spans[track])
                if (span.ok)
                    TrackUV::add_span(out, span.lo, span.hi);
            for (size_t i = 0; i < tuv.evidence.size(); ++i)
                if (anchor_counts(spans[track], tuv, i))
                    TrackUV::add_span(out, tuv.evidence[i].s - p_.anchor_reach,
                                      tuv.evidence[i].s + p_.anchor_reach);
        }
    };
    auto interval_covered = [&](const Witness& witness) {
        const double lo = witness.lo + p_.anchor_reach, hi = witness.hi - p_.anchor_reach;
        if (hi <= lo)
            return true;
        const std::vector<Span>& intervals = covered[witness.track];
        return std::any_of(intervals.begin(), intervals.end(),
                           [&](const Span& span) { return span.lo <= lo && hi <= span.hi; });
    };
    rebuild_covered();
    int iteration = 0;
    for (;; ++iteration) {
        bool changed = false;
        for (const int32_t track : accepted_) {
            for (PublishedSpan& span : spans[track]) {
                if (!span.ok || span.blind)
                    continue;
                if (std::count_if(span.witnesses.begin(), span.witnesses.end(), interval_covered)
                    < p_.span_witnesses) {
                    span.ok = false;
                    changed = true;
                }
            }
        }
        if (!changed)
            break;
        rebuild_covered();
        if (iteration == 24)
            break;
    }
    diag[Count::graph_fixpoint_iterations] = iteration + 1;
    for (const int32_t track : accepted_) {
        TrackUV& tuv = track_uv(track);
        if (tuv.gauge)
            continue;
        tuv.ok_spans.clear();
        for (const PublishedSpan& span : spans[track]) {
            ++diag[span.ok ? Count::graph_span_published : Count::graph_span_rejected];
            if (span.ok)
                tuv.add_ok_span(span.lo, span.hi);
        }
        for (size_t i = 0; i < tuv.evidence.size(); ++i) {
            if (anchor_counts(spans[track], tuv, i))
                tuv.add_ok_span(tuv.evidence[i].s - p_.anchor_reach, tuv.evidence[i].s + p_.anchor_reach);
            else
                ++diag[Count::graph_anchor_uncorroborated];
        }
    }
}

inline SurfacePoints GraphLatticeGrower::surface_points_arcs(double rast_extrap) const
{
    SurfacePoints out;
    size_t capacity = 0;
    for (const int32_t track : accepted_)
        capacity += track_uv(track).cumulative.size();
    out.uv.reserve(2 * capacity);
    out.xyz.reserve(3 * capacity);
    out.arcs.reserve(capacity);
    out.track_ids.reserve(capacity);
    for (const int32_t track : accepted_) {
        const TrackUV& tuv = track_uv(track);
        const int32_t* zyx = points(track);
        for (size_t i = 0; i < tuv.cumulative.size(); ++i, zyx += 3) {
            const double s = tuv.cumulative[i];
            double u, v;
            if (!tuv.in_ok_span(s) || !tuv.uv_at(s, rast_extrap, u, v) || !inside_uv_radius(u, v))
                continue;
            out.uv.insert(out.uv.end(), {u, v});
            out.xyz.insert(out.xyz.end(), {static_cast<double>(zyx[2]), static_cast<double>(zyx[1]),
                                           static_cast<double>(zyx[0])});
            out.arcs.push_back(s);
            out.track_ids.push_back(tracks_[track].row);
        }
    }
    return out;
}

// Judge one unpublished arc window against a local quadric fit of the
// trim-surviving surface; frontier: not enough kept points nearby to judge.
inline auto GraphLatticeGrower::window_on_surface(const TrackUV& tuv, const int32_t* zyx, double w_lo,
    double w_hi, const NeighborGrid& tree, double tol, double reach_uv, int min_neighbors) -> Verdict
{
    std::vector<std::array<double, 5>>& samples = samples_;
    samples.clear();
    double center[2] = {0.0, 0.0};
    const auto& cumulative = tuv.cumulative;
    for (auto at = std::lower_bound(cumulative.begin(), cumulative.end(), w_lo);
         at != cumulative.end() && *at <= w_hi; ++at) {
        double u, v;
        if (!tuv.uv_at(*at, 1.0e9, u, v) || !inside_uv_radius(u, v))
            continue;
        const int32_t* point = zyx + 3 * (at - cumulative.begin());
        samples.push_back({u, v, static_cast<double>(point[2]), static_cast<double>(point[1]),
                           static_cast<double>(point[0])});
        center[0] += u;
        center[1] += v;
    }
    if (samples.size() < 3)
        return Verdict::frontier;
    center[0] /= static_cast<double>(samples.size());
    center[1] /= static_cast<double>(samples.size());
    design_.clear();
    tree.in_ball(center[0], center[1], reach_uv, [&](double u, double v, const double* xyz) {
        auto& row = design_.emplace_back();
        QuadricFit::basis(u - center[0], v - center[1], row.data());
        std::copy_n(xyz, 3, row.data() + QuadricFit::kTerms);
    });
    if (static_cast<int64_t>(design_.size()) < min_neighbors)
        return Verdict::frontier;
    QuadricFit fit;
    fit.solve(design_);
    residuals_.clear();
    size_t far = 0;
    for (const auto& sample : samples) {
        double basis[QuadricFit::kTerms], squared = 0.0;
        QuadricFit::basis(sample[0] - center[0], sample[1] - center[1], basis);
        for (int c = 0; c < 3; ++c) {
            double predicted = 0.0;
            for (int k = 0; k < QuadricFit::kTerms; ++k)
                predicted += basis[k] * fit.coefficient[k][c];
            squared += (sample[2 + c] - predicted) * (sample[2 + c] - predicted);
        }
        residuals_.push_back(std::sqrt(squared));
        far += residuals_.back() > 1.5 * tol;
    }
    const auto middle = residuals_.begin() + static_cast<std::ptrdiff_t>(residuals_.size() / 2);
    std::nth_element(residuals_.begin(), middle, residuals_.end());
    double median = *middle;
    if (residuals_.size() % 2 == 0)
        median = (*std::max_element(residuals_.begin(), middle) + median) / 2.0;
    return median > tol || static_cast<double>(far) / static_cast<double>(residuals_.size()) > 0.34
        ? Verdict::fail : Verdict::pass;
}

// Second-chance publishing: every unpublished window and outward extension
// that lies on the trimmed surface. Returns the number published.
inline int GraphLatticeGrower::publish_consensus_gaps(const double* uv_kept, const double* xyz_kept,
    size_t count, double window, double tol, double reach_uv, int min_neighbors, double max_extend)
{
    if (!count)
        return 0;
    const NeighborGrid tree(uv_kept, xyz_kept, count, 0.2 * reach_uv);
    int published = 0;
    for (const int32_t track : accepted_) {
        TrackUV& tuv = track_uv(track);
        if (tuv.gauge || tuv.anchors.empty() || tuv.cumulative.empty())
            continue;
        const double total = tuv.cumulative.back();
        auto judge = [&](double lo, double hi) {
            return window_on_surface(tuv, points(track), lo, hi, tree, tol, reach_uv, min_neighbors);
        };
        // Interior gaps: a failing window skips ahead, the far side may pass.
        for (const Span& gap : tuv.ok_gaps()) {
            for (double cursor = gap.lo; cursor < gap.hi - 1.0;) {
                const double lo = cursor, hi = std::min(gap.hi, cursor + window);
                cursor = hi;
                const Verdict verdict = judge(lo, hi);
                if (verdict == Verdict::pass) {
                    tuv.add_ok_span(lo, hi);
                    ++published;
                    ++diag[Count::gap_window_published];
                } else if (verdict == Verdict::fail) {
                    ++diag[Count::gap_window_reject];
                }
            }
        }
        // Outward extensions stop at the first window that does not pass.
        for (const bool down : {true, false}) {
            if (tuv.ok_spans.empty())
                break;
            double edge = down ? tuv.ok_spans.front().lo : tuv.ok_spans.back().hi;
            for (double walked = 0.0; walked < max_extend; walked += window) {
                if (down ? edge <= 0.0 : edge >= total)
                    break;
                const double lo = down ? std::max(0.0, edge - window) : edge;
                const double hi = down ? edge : std::min(total, edge + window);
                if (judge(lo, hi) != Verdict::pass)
                    break;
                tuv.add_ok_span(lo, hi);
                ++published;
                edge = down ? lo : hi;
                ++diag[Count::end_window_published];
            }
        }
    }
    return published;
}

}  // namespace vc::grow
