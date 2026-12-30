// Exact track crossings from a packed .vctracks store, in little memory.
//
// Same result as villa's build_track_crossings.py (same events, same consolidation; that part is villa's
// rule, and the output was checked byte for byte). What differs is the search for voxels
// that two tracks share. villa sorts every point of every track by its voxel (32 bytes per point at
// the peak). A crossing needs a horizontal and a vertical track in one voxel, and horizontal tracks
// only live on a few z planes, so here only the points on those planes are looked at, one group of
// planes at a time, bucketed by z first. Memory: about 12 bytes per point of the current group.
//
// crossings STORE OUTDIR THREADS   writes raw arrays offsets/partners/self_local/partner_local/positions/clearances
#include "vc_object_store/TrackCrossings.hpp"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <thread>
#include <tuple>
#include <unistd.h>
#include <vector>
namespace tc = vc::track_crossings;
template <class T> struct Map {
    const T* p = nullptr; size_t n = 0;
    explicit Map(const std::string& path) {
        int f = open(path.c_str(), O_RDONLY); if (f < 0) throw std::runtime_error("cannot open " + path);
        struct stat s{}; fstat(f, &s); n = size_t(s.st_size) / sizeof(T);
        void* q = n ? mmap(nullptr, size_t(s.st_size), PROT_READ, MAP_SHARED, f, 0) : nullptr;
        close(f); if (q == MAP_FAILED) throw std::runtime_error("cannot map " + path);
        p = static_cast<const T*>(q);
    }
    std::span<const T> span() const { return {p, n}; }
};
template <class F> void threads(int n, F f) {
    std::vector<std::thread> t; for (int i = 0; i < n; ++i) t.emplace_back(f, i); for (auto& x : t) x.join();
}
template <class T> void put(const std::string& path, const std::vector<T>& v) {
    std::ofstream o(path, std::ios::binary); o.write(reinterpret_cast<const char*>(v.data()), std::streamsize(v.size() * sizeof(T)));
    if (!o) throw std::runtime_error("cannot write " + path);
}
int main(int argc, char** argv) try {
    if (argc != 4) { std::fprintf(stderr, "usage: crossings STORE OUTDIR THREADS\n"); return 2; }
    const std::string s = std::string(argv[1]) + "/", out = std::string(argv[2]) + "/"; const int nt = std::max(1, std::atoi(argv[3]));
    auto now = [t0 = std::chrono::steady_clock::now()] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    Map<int32_t> xyz(s + "coordinates.i32"); Map<int64_t> off(s + "offsets.i64"); Map<uint64_t> ids(s + "source_ids.u64"); Map<int8_t> fam(s + "family_codes.i8");
    const int64_t tracks = int64_t(fam.n), points = int64_t(xyz.n / 3);
    if (int64_t(off.n) != tracks + 1 || off.p[tracks] != points) throw std::runtime_error("store arrays do not match");
    if (points > int64_t(UINT32_MAX)) throw std::runtime_error("too many points for 32-bit rows");
    constexpr int32_t LIM = 1 << 20;
    // 1. planes that hold horizontal points, and how many points of either family lie on each z
    std::vector<std::vector<uint32_t>> ch(nt), cv(nt); std::atomic<int64_t> next{0}; std::atomic<bool> bad{false};
    threads(nt, [&](int t) {
        ch[t].assign(LIM, 0); cv[t].assign(LIM, 0);
        for (int64_t a; (a = next.fetch_add(4096)) < tracks;) for (int64_t k = a; k < std::min(tracks, a + 4096); ++k) {
            if (fam.p[k] < 0) continue; auto& c = fam.p[k] == 0 ? ch[t] : cv[t];
            for (int64_t i = off.p[k]; i < off.p[k + 1]; ++i) {
                const int32_t z = xyz.p[3 * i], y = xyz.p[3 * i + 1], x = xyz.p[3 * i + 2];
                if ((z | y | x) < 0 || z >= LIM || y >= LIM || x >= LIM) { bad = true; continue; }
                ++c[z];
            }
        }
    });
    if (bad) throw std::runtime_error("track coordinates must lie in [0, 2^20)");
    std::vector<uint64_t> on(LIM, 0); uint64_t use = 0;
    for (int32_t z = 0; z < LIM; ++z) { uint64_t h = 0, v = 0; for (int t = 0; t < nt; ++t) { h += ch[t][z]; v += cv[t][z]; } if (h && v) on[z] = h + v, use += h + v; }
    ch = {}; cv = {};
    std::printf("%lld tracks, %lld points, %llu on shared planes, %.1f s\n", (long long)tracks, (long long)points, (unsigned long long)use, now()); std::fflush(stdout);
    // 2. groups of planes, each at most `cap` points; within a plane sort by (y, x), then row
    struct Rec { uint64_t yx; uint32_t row, track; };
    const uint64_t cap = 96'000'000; tc::EventBuffer ev; const double cut = std::cos(30.0 * std::acos(-1.0) / 180.0);
    for (int32_t z0 = 0; z0 < LIM;) {
        while (z0 < LIM && !on[z0]) ++z0; if (z0 == LIM) break;
        int32_t z1 = z0; uint64_t n = 0; while (z1 < LIM && (n == 0 || n + on[z1] <= cap)) n += on[z1], ++z1;
        std::vector<uint64_t> start(size_t(z1 - z0) + 1, 0); for (int32_t z = z0; z < z1; ++z) start[size_t(z - z0) + 1] = start[size_t(z - z0)] + on[z];
        std::vector<Rec> rec(n); std::vector<std::atomic<uint64_t>> pos(size_t(z1 - z0)); for (size_t i = 0; i < pos.size(); ++i) pos[i] = start[i];
        next = 0;
        threads(nt, [&](int) {
            for (int64_t a; (a = next.fetch_add(4096)) < tracks;) for (int64_t k = a; k < std::min(tracks, a + 4096); ++k) {
                if (fam.p[k] < 0) continue;
                for (int64_t i = off.p[k]; i < off.p[k + 1]; ++i) {
                    const int32_t z = xyz.p[3 * i]; if (z < z0 || z >= z1 || !on[z]) continue;
                    rec[pos[size_t(z - z0)].fetch_add(1, std::memory_order_relaxed)] = {uint64_t(xyz.p[3 * i + 1]) << 20 | uint64_t(xyz.p[3 * i + 2]), uint32_t(i), uint32_t(k)};
                }
            }
        });
        const int32_t planes = z1 - z0; std::vector<std::vector<tc::Event>> found(static_cast<size_t>(planes)); std::atomic<int32_t> np{0};
        threads(nt, [&](int) {
            std::vector<std::pair<int32_t, int32_t>> u; std::vector<tc::Tangent> tan;
            for (int32_t q; (q = np.fetch_add(1)) < planes;) {
                Rec *a = rec.data() + start[size_t(q)], *b = rec.data() + start[size_t(q) + 1]; if (a == b) continue;
                std::sort(a, b, [](const Rec& l, const Rec& r) { return l.yx != r.yx ? l.yx < r.yx : l.row < r.row; });
                auto& e = found[size_t(q)];
                for (Rec* i = a; i < b;) {
                    Rec* j = i + 1; while (j < b && j->yx == i->yx) ++j;
                    if (j - i >= 2) {
                        u.clear(); // rows ascend, so tracks ascend and the first row of a track is its smallest index
                        for (Rec* r = i; r < j; ++r) if (u.empty() || u.back().first != int32_t(r->track)) u.emplace_back(int32_t(r->track), int32_t(int64_t(r->row) - off.p[r->track]));
                        if (u.size() >= 2) {
                            tan.clear(); for (auto& w : u) tan.push_back(tc::track_tangent(xyz.p, off.p, w.first, w.second, 12.0));
                            for (size_t f = 0; f < u.size(); ++f) if (tan[f].valid) for (size_t g = f + 1; g < u.size(); ++g) {
                                if (fam.p[u[f].first] == fam.p[u[g].first] || !tan[g].valid) continue;
                                const double d = tan[f].z * tan[g].z + tan[f].y * tan[g].y + tan[f].x * tan[g].x;
                                if (std::abs(d) > cut) continue;
                                e.push_back({u[f].first, u[g].first, u[f].second, u[g].second});
                            }
                        }
                    }
                    i = j;
                }
            }
        });
        std::vector<Rec>().swap(rec); size_t add = 0; for (auto& f : found) add += f.size(); ev.events.reserve(ev.events.size() + add);
        for (auto& f : found) { ev.events.insert(ev.events.end(), f.begin(), f.end()); std::vector<tc::Event>().swap(f); }
        std::printf("z %d..%d: %zu events, %.1f s\n", z0, z1 - 1, ev.events.size(), now()); std::fflush(stdout);
        z0 = z1;
    }
    // 3. consolidation: villa's rule (cluster nearby events of a pair, keep the one deepest inside both tracks), but with
    //    path lengths only at the events, instead of one double per point of the whole scroll.
    auto& E = ev.events; const size_t ne = E.size();
    {   // counting sort by first track, then each track's events by (second, locals), in parallel
        std::vector<uint64_t> at(size_t(tracks) + 1, 0); for (auto& e : E) ++at[size_t(e.first) + 1];
        for (int64_t k = 0; k < tracks; ++k) at[size_t(k) + 1] += at[size_t(k)];
        std::vector<tc::Event> S(ne); { auto cur = at; for (auto& e : E) S[cur[size_t(e.first)]++] = e; }
        E.swap(S); std::vector<tc::Event>().swap(S); next = 0;
        threads(nt, [&](int) { for (int64_t a; (a = next.fetch_add(4096)) < tracks;) for (int64_t k = a; k < std::min(tracks, a + 4096); ++k)
            std::sort(E.begin() + int64_t(at[size_t(k)]), E.begin() + int64_t(at[size_t(k) + 1]), [](const tc::Event& l, const tc::Event& r) {
                return std::tie(l.second, l.first_local, l.second_local) < std::tie(r.second, r.first_local, r.second_local); }); });
    }
    std::printf("events sorted, %.1f s\n", now()); std::fflush(stdout);
    // the middle event of every cluster
    struct Pick { int32_t first, second, fl, sl; double fp, sp, fe, se; bool pair; }; std::vector<Pick> pick; uint64_t accepted = 0;
    for (size_t i = 0; i < ne;) {
        size_t j = i + 1; const bool fresh = pick.empty() || pick.back().first != E[i].first || pick.back().second != E[i].second;
        while (j < ne && E[j].first == E[i].first && E[j].second == E[i].second && std::abs(E[j].first_local - E[j - 1].first_local) <= 4 && std::abs(E[j].second_local - E[j - 1].second_local) <= 4) ++j;
        const auto& m = E[i + (j - i) / 2]; pick.push_back({m.first, m.second, m.first_local, m.second_local, 0, 0, 0, 0, fresh}); ++accepted; i = j;
    }
    std::vector<tc::Event>().swap(E);
    {   // path length at each pick on both of its tracks: list the picks per track, walk each track once
        std::vector<uint32_t> at(size_t(tracks) + 1, 0); if (pick.size() * 2 > UINT32_MAX) throw std::runtime_error("too many crossings");
        for (auto& p : pick) ++at[size_t(p.first) + 1], ++at[size_t(p.second) + 1];
        for (int64_t k = 0; k < tracks; ++k) at[size_t(k) + 1] += at[size_t(k)];
        std::vector<uint32_t> who(pick.size() * 2); { auto cur = at; for (size_t i = 0; i < pick.size(); ++i) who[cur[size_t(pick[i].first)]++] = uint32_t(2 * i), who[cur[size_t(pick[i].second)]++] = uint32_t(2 * i + 1); }
        next = 0;
        threads(nt, [&](int) {
            std::vector<double> arc;
            for (int64_t a; (a = next.fetch_add(4096)) < tracks;) for (int64_t k = a; k < std::min(tracks, a + 4096); ++k) {
                if (at[size_t(k)] == at[size_t(k) + 1]) continue;
                const int64_t b = off.p[k], n = off.p[k + 1] - b; arc.resize(size_t(n)); arc[0] = 0.0; const int32_t* q = xyz.p + 3 * b;
                for (int64_t i = 1; i < n; ++i) {
                    const double dz = double(q[3 * i]) - q[3 * i - 3], dy = double(q[3 * i + 1]) - q[3 * i - 2], dx = double(q[3 * i + 2]) - q[3 * i - 1];
                    arc[size_t(i)] = arc[size_t(i) - 1] + std::sqrt(dz * dz + dy * dy + dx * dx);
                }
                for (uint32_t w = at[size_t(k)]; w < at[size_t(k) + 1]; ++w) {
                    auto& p = pick[who[w] / 2];
                    if (who[w] & 1) p.sp = arc[size_t(p.sl)], p.se = arc[size_t(n) - 1] - p.sp; else p.fp = arc[size_t(p.fl)], p.fe = arc[size_t(n) - 1] - p.fp;
                }
            }
        });
    }
    // best cluster of each pair: largest clearance, ties as in villa's tuple order
    size_t pairs = 0;
    for (size_t i = 0; i < pick.size();) {
        size_t j = i, best = i; auto key = [&](const Pick& p) { return std::make_tuple(std::min({p.fp, p.fe, p.sp, p.se}), p.fp, p.sp, p.fl, p.sl); };
        for (++j; j < pick.size() && !pick[j].pair; ++j) if (key(pick[j]) > key(pick[best])) best = j;
        pick[pairs++] = pick[best]; i = j;
    }
    pick.resize(pairs); std::printf("%zu pairs, %.1f s\n", pairs, now()); std::fflush(stdout);
    tc::Crossings c; c.accepted_events = accepted; c.offsets.assign(size_t(tracks) + 1, 0);
    for (auto& p : pick) ++c.offsets[size_t(p.first) + 1], ++c.offsets[size_t(p.second) + 1];
    for (int64_t k = 0; k < tracks; ++k) { c.paired_tracks += c.offsets[size_t(k) + 1] != 0; c.offsets[size_t(k) + 1] += c.offsets[size_t(k)]; }
    const size_t nr = size_t(c.offsets.back()); c.partners.resize(nr); c.self_local.resize(nr); c.partner_local.resize(nr); c.positions.resize(nr); c.clearances.resize(nr);
    { std::vector<int64_t> cur(c.offsets.begin(), c.offsets.end() - 1);
      for (auto& p : pick) { const double cl = std::min({p.fp, p.fe, p.sp, p.se}); size_t s1 = size_t(cur[size_t(p.first)]++), s2 = size_t(cur[size_t(p.second)]++);
        c.partners[s1] = p.second; c.self_local[s1] = p.fl; c.partner_local[s1] = p.sl; c.positions[s1] = p.fp; c.clearances[s1] = cl;
        c.partners[s2] = p.first; c.self_local[s2] = p.sl; c.partner_local[s2] = p.fl; c.positions[s2] = p.sp; c.clearances[s2] = cl; } }
    std::filesystem::create_directories(out);
    put(out + "offsets", c.offsets); put(out + "partners", c.partners); put(out + "self_local", c.self_local); put(out + "partner_local", c.partner_local); put(out + "positions", c.positions); put(out + "clearances", c.clearances);
    std::printf("%llu accepted events, %llu tracks have partners, %zu records, %.1f s\n", (unsigned long long)c.accepted_events, (unsigned long long)c.paired_tracks, c.partners.size(), now());
    return 0;
} catch (const std::exception& e) { std::fprintf(stderr, "error: %s\n", e.what()); return 1; }
