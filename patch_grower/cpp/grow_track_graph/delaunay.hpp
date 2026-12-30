// Exact Delaunay triangulation of points in the plane, for rasterize().
//
// Points are inserted one by one and Lawson flips restore the Delaunay
// property. All decisions use exact signs, so the result is the Delaunay
// triangulation; it is unique except for four or more points on one circle.
// A vertex at infinity closes the convex hull: every hull edge carries a
// "ghost" triangle, which makes insertion outside the hull an ordinary case.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

namespace vc::grow {

struct UV { double u, v; };

// An exact sum of doubles, kept as nonoverlapping terms of growing magnitude
// (Shewchuk, "Adaptive Precision Floating-Point Arithmetic and Fast Robust
// Geometric Predicates", 1997). Needs IEEE arithmetic without contraction.
template <int Capacity>
struct Expansion {
    double term[Capacity];
    int size = 0;

    void add(double value)
    {
        int kept = 0;
        for (int i = 0; i < size; ++i) {
            const double sum = value + term[i], part = sum - value;
            const double tail = (value - (sum - part)) + (term[i] - part);
            if (tail != 0.0)
                term[kept++] = tail;
            value = sum;
        }
        if (value != 0.0)
            term[kept++] = value;
        size = kept;
    }
    void add_product(double a, double b)
    {
        constexpr double splitter = 134217729.0;  // 2^27 + 1
        const double a_high = splitter * a - (splitter * a - a), a_low = a - a_high;
        const double b_high = splitter * b - (splitter * b - b), b_low = b - b_high;
        const double product = a * b;
        add(a_low * b_low - (((product - a_high * b_high) - a_low * b_high) - a_high * b_low));
        add(product);
    }
    template <int M, int N>
    void add_product(const Expansion<M>& a, const Expansion<N>& b, double sign = 1.0)
    {
        for (int i = 0; i < a.size; ++i)
            for (int j = 0; j < b.size; ++j)
                add_product(sign * a.term[i], b.term[j]);
    }
    double sign() const { return size ? term[size - 1] : 0.0; }
};

inline Expansion<2> exact_difference(double a, double b)
{
    Expansion<2> out;
    out.add(a);
    out.add(-b);
    return out;
}

// Positive when a, b, c turn counterclockwise, zero when they are collinear.
inline double orientation(const UV& a, const UV& b, const UV& c)
{
    const double left = (a.u - c.u) * (b.v - c.v), right = (a.v - c.v) * (b.u - c.u);
    const double determinant = left - right;
    if (std::abs(determinant) >= 3.3306690738754716e-16 * (std::abs(left) + std::abs(right)))
        return determinant;
    Expansion<16> exact;
    exact.add_product(exact_difference(a.u, c.u), exact_difference(b.v, c.v));
    exact.add_product(exact_difference(a.v, c.v), exact_difference(b.u, c.u), -1.0);
    return exact.sign();
}

// Positive when d lies inside the circle through a, b, c (counterclockwise).
inline double in_circle(const UV& a, const UV& b, const UV& c, const UV& d)
{
    const double au = a.u - d.u, av = a.v - d.v, bu = b.u - d.u, bv = b.v - d.v;
    const double cu = c.u - d.u, cv = c.v - d.v;
    const double a2 = au * au + av * av, b2 = bu * bu + bv * bv, c2 = cu * cu + cv * cv;
    const double determinant = a2 * (bu * cv - cu * bv) + b2 * (cu * av - au * cv) + c2 * (au * bv - bu * av);
    const double size = (std::abs(bu * cv) + std::abs(cu * bv)) * a2
        + (std::abs(cu * av) + std::abs(au * cv)) * b2 + (std::abs(au * bv) + std::abs(bu * av)) * c2;
    if (std::abs(determinant) > 1.1102230246251577e-15 * size)
        return determinant;
    const std::array<const UV*, 3> corner{&a, &b, &c};
    Expansion<1536> exact;
    for (int i = 0; i < 3; ++i) {
        const UV &p = *corner[i], &q = *corner[(i + 1) % 3], &r = *corner[(i + 2) % 3];
        const auto pu = exact_difference(p.u, d.u), pv = exact_difference(p.v, d.v);
        Expansion<16> square, turn;
        square.add_product(pu, pu);
        square.add_product(pv, pv);
        turn.add_product(exact_difference(q.u, d.u), exact_difference(r.v, d.v));
        turn.add_product(exact_difference(r.u, d.u), exact_difference(q.v, d.v), -1.0);
        exact.add_product(square, turn);
    }
    return exact.sign();
}

// Counterclockwise vertex indices per triangle and, for the edge that starts
// at each vertex, the triangle on its other side (-1 outside the hull).
struct Triangles {
    std::vector<std::array<int32_t, 3>> vertices, neighbors;
};

class Delaunay {
public:
    // Empty when all points are collinear. Repeated points are used once.
    static Triangles triangulate(const double* uv, size_t count)
    {
        Delaunay mesh(uv, count);
        return mesh.build() ? mesh.triangles() : Triangles{};
    }

private:
    static constexpr int32_t kInfinite = -1;

    // Orders the points in rounds of growing size (random, for few flips),
    // each along a Hilbert curve (so that consecutive points are neighbors).
    Delaunay(const double* uv, size_t count) : order_(count), point_(count)
    {
        double lo[2] = {uv[0], uv[1]}, extent = 0.0;
        for (size_t i = 0; i < 2 * count; ++i)
            lo[i % 2] = std::min(lo[i % 2], uv[i]);
        for (size_t i = 0; i < 2 * count; ++i)
            extent = std::max(extent, uv[i] - lo[i % 2]);
        const double scale = extent > 0 ? 1023.0 / extent : 0.0;
        std::vector<uint64_t> key(count);
        for (size_t i = 0; i < count; ++i) {
            const uint64_t random = (i + 1) * 0x9E3779B97F4A7C15ull;
            const auto round = static_cast<uint64_t>(std::countl_zero(random | 1) / 2);
            key[i] = (31 - round) << 52
                | static_cast<uint64_t>(hilbert(static_cast<uint32_t>((uv[2 * i] - lo[0]) * scale),
                                                static_cast<uint32_t>((uv[2 * i + 1] - lo[1]) * scale))) << 32
                | i;
        }
        std::sort(key.begin(), key.end());
        for (size_t i = 0; i < count; ++i) {
            order_[i] = static_cast<int32_t>(key[i] & 0xFFFFFFFF);
            point_[i] = {uv[2 * order_[i]], uv[2 * order_[i] + 1]};
        }
    }

    static uint32_t hilbert(uint32_t x, uint32_t y)  // position on a 1024 x 1024 curve
    {
        uint32_t position = 0;
        for (uint32_t side = 512; side; side /= 2) {
            const bool right = x & side, up = y & side;
            position += side * side * ((3 * right) ^ up);
            if (!up) {
                if (right)
                    x = 1023 - x, y = 1023 - y;
                std::swap(x, y);
            }
        }
        return position;
    }

    // Edge e = 3 * t + k runs from vertex k to vertex k + 1 of triangle t.
    static int32_t next(int32_t e) { return e % 3 == 2 ? e - 2 : e + 1; }
    static int32_t previous(int32_t e) { return e % 3 == 0 ? e + 2 : e - 1; }
    void link(int32_t e, int32_t twin) { twin_[e] = twin, twin_[twin] = e; }
    bool is_ghost(int32_t t) const
    {
        return std::min({vertex_[3 * t], vertex_[3 * t + 1], vertex_[3 * t + 2]}) == kInfinite;
    }

    bool build()
    {
        const auto count = static_cast<int32_t>(point_.size());
        int32_t third = 2;
        while (third < count && orientation(point_[0], point_[1], point_[third]) == 0.0)
            ++third;
        if (third >= count)
            return false;
        std::swap(point_[2], point_[third]);
        std::swap(order_[2], order_[third]);
        if (orientation(point_[0], point_[1], point_[2]) < 0.0) {
            std::swap(point_[0], point_[1]);
            std::swap(order_[0], order_[1]);
        }
        vertex_.reserve(6 * point_.size());
        vertex_ = {0, 1, 2, 1, 0, kInfinite, 2, 1, kInfinite, 0, 2, kInfinite};
        twin_.reserve(6 * point_.size());
        twin_.resize(12);
        link(0, 3), link(1, 6), link(2, 9), link(4, 11), link(5, 7), link(8, 10);
        for (int32_t p = 3; p < count; ++p)
            insert(p);
        return true;
    }

    // The triangle that contains p, or a ghost whose hull edge p lies beyond.
    int32_t locate(const UV& p) const
    {
        int32_t t = last_, entered = -1;
        if (is_ghost(t)) {
            int32_t e = 3 * t;
            while (vertex_[e] == kInfinite || vertex_[next(e)] == kInfinite)
                ++e;
            entered = twin_[e];
            t = entered / 3;
            if (orientation(point_[vertex_[entered]], point_[vertex_[next(entered)]], p) < 0.0)
                return last_;
        }
        for (;;) {
            int32_t beyond = -1;
            for (int32_t e = 3 * t; e < 3 * t + 3 && beyond < 0; ++e)
                if (e != entered && orientation(point_[vertex_[e]], point_[vertex_[next(e)]], p) < 0.0)
                    beyond = e;
            if (beyond < 0)
                return t;
            entered = twin_[beyond];
            t = entered / 3;
            if (is_ghost(t))
                return t;
        }
    }

    // Does the circle through the triangle (x, y, p) contain d? A circle
    // through infinity is the half plane beyond the hull edge. Infinity lies
    // in the circle only when p sits on the hull edge (x, y).
    bool flips(int32_t x, int32_t y, int32_t p, int32_t d) const
    {
        if (d == kInfinite)
            return orientation(point_[x], point_[y], point_[p]) == 0.0;
        if (x == kInfinite)
            return orientation(point_[y], point_[p], point_[d]) > 0.0;
        if (y == kInfinite)
            return orientation(point_[p], point_[x], point_[d]) > 0.0;
        return in_circle(point_[x], point_[y], point_[p], point_[d]) > 0.0;
    }

    void insert(int32_t p)
    {
        const int32_t t = locate(point_[p]), e = 3 * t;
        const int32_t a = vertex_[e], b = vertex_[e + 1], c = vertex_[e + 2];
        for (const int32_t corner : {a, b, c})
            if (corner != kInfinite && point_[corner].u == point_[p].u && point_[corner].v == point_[p].v)
                return;
        // Split (a, b, c) into (a, b, p), (b, c, p) and (c, a, p).
        const auto f = static_cast<int32_t>(vertex_.size()), g = f + 3;
        const int32_t outside_bc = twin_[e + 1], outside_ca = twin_[e + 2];
        vertex_[e + 2] = p;
        vertex_.insert(vertex_.end(), {b, c, p, c, a, p});
        twin_.resize(vertex_.size());
        link(f, outside_bc), link(g, outside_ca);
        link(e + 1, f + 2), link(f + 1, g + 2), link(g + 1, e + 2);
        last_ = t;
        // p is the third vertex of every new triangle. Flip the edge opposite
        // to it until the circles are empty.
        stack_.assign({e, f, g});
        while (!stack_.empty()) {
            const int32_t xy = stack_.back(), yx = twin_[xy];
            stack_.pop_back();
            const int32_t xd = next(yx), dy = previous(yx), d = vertex_[dy], y = vertex_[xy + 1];
            if (!flips(vertex_[xy], y, p, d))
                continue;
            // (x, y, p) and (y, x, d) become (x, d, p) and (d, y, p).
            const int32_t other = yx - yx % 3;
            const int32_t outside_xd = twin_[xd], outside_dy = twin_[dy], outside_yp = twin_[xy + 1];
            vertex_[xy + 1] = d;
            vertex_[other] = d, vertex_[other + 1] = y, vertex_[other + 2] = p;
            link(xy, outside_xd), link(other, outside_dy), link(other + 1, outside_yp);
            link(xy + 1, other + 2);
            stack_.push_back(xy);
            stack_.push_back(other);
        }
    }

    Triangles triangles() const
    {
        const auto count = static_cast<int32_t>(vertex_.size() / 3);
        std::vector<int32_t> id(static_cast<size_t>(count), -1);
        int32_t kept = 0;
        for (int32_t t = 0; t < count; ++t)
            if (!is_ghost(t))
                id[t] = kept++;
        Triangles out;
        out.vertices.reserve(static_cast<size_t>(kept));
        out.neighbors.reserve(static_cast<size_t>(kept));
        for (int32_t t = 0; t < count; ++t) {
            if (id[t] < 0)
                continue;
            const int32_t e = 3 * t;
            out.vertices.push_back({order_[vertex_[e]], order_[vertex_[e + 1]], order_[vertex_[e + 2]]});
            out.neighbors.push_back({id[twin_[e] / 3], id[twin_[e + 1] / 3], id[twin_[e + 2] / 3]});
        }
        return out;
    }

    std::vector<int32_t> order_;  // insertion order -> input index
    std::vector<UV> point_;       // in insertion order
    std::vector<int32_t> vertex_, twin_, stack_;
    int32_t last_ = 0;
};

}  // namespace vc::grow
