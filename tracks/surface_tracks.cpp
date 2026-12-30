// Surface tracks of thin slabs of a surface prediction, on the CPU and without Kimimaro.
//
// slab_tracks() does for one slab what extract_surface_tracks.py does with cc3d, Kimimaro and
// networkx. It keeps the bits of the slab, runs of set voxels and compact lists of filled cells
// instead of dense arrays, so empty space costs next to nothing:
//
//   label     6-connected pieces of the voxels: runs joined by union-find
//   pool      cells of ds^3 voxels take the largest label; pieces outside the size limits go
//   skeleton  TEASAR (Sato, Bitter, Bender, Kaufman, Nakajima 2000) on every 26-connected part:
//             depth, path length from a root, cheapest paths from the farthest cell left,
//             each path clearing the cells around it
//   tracks    the chains between ends and branchings, of 10 or more cells
//
// The path lengths come from a bucket queue one cell wide (Dial 1969; Denardo and Fox 1979), the
// cheapest paths from buckets plus a small heap for the bucket in use (Cherkassky, Goldberg and
// Silverstein 1999). Where several cells are equally good, the rule that gives Kimimaro's
// tracks most often is used; those rules were found by comparing outputs.

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

namespace nb = nanobind;

namespace {

static_assert(std::endian::native == std::endian::little, "rows are read as little-endian words");

constexpr uint32_t None = ~uint32_t(0);
constexpr uint32_t IdMask = (1u << 28) - 1;      // cell ids share a word with three flags
constexpr float Far = 1e9f;
constexpr int MinTrackCells = 10;

struct VoxelRun { uint32_t begin, end; };             // [begin, end) of one row
struct CellRun { uint32_t begin, end, label, row; };

// Disjoint sets of runs; the smallest member represents a set.
struct Sets {
    std::vector<uint32_t> parent;

    uint32_t find(uint32_t i)
    {
        while (parent[i] != i)
            i = parent[i] = parent[parent[i]];
        return i;
    }

    void join(uint32_t a, uint32_t b)
    {
        a = find(a);
        b = find(b);
        parent[std::max(a, b)] = std::min(a, b);
    }

    // Replace every entry by the number of its set, counted from `first` in order of appearance.
    uint32_t number(uint32_t first)
    {
        for (uint32_t i = 0; i < parent.size(); ++i)
            parent[i] = parent[i] == i ? first++ : parent[parent[i]];
        return first;
    }
};

// Join the runs [i, i_end) of one row with the runs [j, j_end) of another that they touch;
// reach 1 counts diagonal contact.
template <class Run, class Same>
void join_rows(Sets& sets, const std::vector<Run>& runs, uint32_t i, uint32_t i_end,
               uint32_t j, uint32_t j_end, uint32_t reach, Same same)
{
    for (; i < i_end; ++i) {
        while (j < j_end && runs[j].end + reach <= runs[i].begin)
            ++j;
        for (uint32_t k = j; k < j_end && runs[k].begin < runs[i].end + reach; ++k)
            if (same(i, k))
                sets.join(i, k);
    }
}

// The order in which Python iterates over a set of integer triples inserted one by one: CPython's
// tuple hash (after xxHash) and its open addressing.
std::vector<uint32_t> python_set_order(const std::vector<std::array<int, 3>>& items)
{
    auto hash = [&](uint32_t item) {
        constexpr uint64_t p1 = 11400714785074694791u, p2 = 14029467366897019727u,
                           p5 = 2870177450012600261u;
        uint64_t h = p5;
        for (int v : items[item])
            h = std::rotl(h + uint64_t(v) * p2, 31) * p1;
        return h + (3 ^ p5 ^ 3527539u);
    };
    std::vector<uint32_t> table(8, None);
    auto insert = [&](std::vector<uint32_t>& slots, uint32_t item) {
        const uint64_t mask = slots.size() - 1;
        uint64_t perturb = hash(item), i = perturb & mask;
        for (;;) {
            for (uint64_t j = i; j <= (i + 9 <= mask ? i + 9 : i); ++j) {
                if (slots[j] == None) {
                    slots[j] = item;
                    return;
                }
            }
            perturb >>= 5;
            i = (i * 5 + 1 + perturb) & mask;
        }
    };
    auto drop_free = [](std::vector<uint32_t>& slots) { std::erase(slots, None); };
    for (uint32_t item = 0; item < items.size(); ++item) {
        insert(table, item);
        const size_t used = item + 1;
        if (used * 5 >= (table.size() - 1) * 3) {
            std::vector<uint32_t> larger(std::bit_ceil(used * (used > 50000 ? 2 : 4) + 1), None);
            drop_free(table);
            for (uint32_t kept : table)
                insert(larger, kept);
            table.swap(larger);
        }
    }
    drop_free(table);
    return table;
}

// Monotone priority queue of the path search: a bucket per unit of cost, and a heap for the
// bucket in use. Every cell enters once.
class CostQueue {
public:
    void reset(size_t cells)
    {
        if (next_.size() < cells)
            next_.resize(cells);
        used_.fill(0);
        heap_.clear();
        bucket_ = 0;
    }

    void push(uint32_t cell, float cost)
    {
        const uint32_t bucket = uint32_t(cost);
        if (bucket <= bucket_) {
            heap_.push_back(key(cell, cost));
            std::push_heap(heap_.begin(), heap_.end(), std::greater<>());
            return;
        }
        const uint32_t slot = bucket % Slots;
        uint64_t& word = used_[slot / 64];
        const uint64_t bit = uint64_t(1) << (slot % 64);
        next_[cell] = word & bit ? head_[slot] : None;
        head_[slot] = cell;
        word |= bit;
    }

    // The cheapest cell, the lowest id among equals. Never called on an empty queue: the
    // skeleton is reached first.
    uint32_t pop(const std::vector<float>& cost)
    {
        while (heap_.empty()) {
            ++bucket_;
            const uint32_t slot = bucket_ % Slots;
            const uint64_t rest = used_[slot / 64] >> (slot % 64);
            if (rest == 0) {
                bucket_ += 63 - slot % 64;
                continue;
            }
            const uint32_t skip = uint32_t(std::countr_zero(rest));
            bucket_ += skip;
            used_[(slot + skip) / 64] &= ~(uint64_t(1) << ((slot + skip) % 64));
            for (uint32_t cell = head_[slot + skip]; cell != None; cell = next_[cell])
                heap_.push_back(key(cell, cost[cell]));
            std::make_heap(heap_.begin(), heap_.end(), std::greater<>());
        }
        std::pop_heap(heap_.begin(), heap_.end(), std::greater<>());
        const uint32_t cell = uint32_t(heap_.back());
        heap_.pop_back();
        return cell;
    }

private:
    static constexpr uint32_t Slots = 8192;      // more than the largest cost of one cell, 5001

    // costs are not negative, so their bit patterns sort like the numbers
    static uint64_t key(uint32_t cell, float cost)
    {
        return uint64_t(std::bit_cast<uint32_t>(cost)) << 32 | cell;
    }

    std::vector<uint64_t> heap_;
    std::vector<uint32_t> next_;
    std::array<uint32_t, Slots> head_;
    std::array<uint64_t, Slots / 64> used_;
    uint32_t bucket_ = 0;
};

// Axes: t is the thin one, r counts rows, c runs along a row. h slabs have (t, r, c) = (z, y, x),
// vy slabs (y, z, x), vx slabs (x, z, y).
enum Family : int { H = 0, VY = 1, VX = 2 };

struct SlabInput {
    const uint8_t* bits;                         // [t][r][stride], bit c of a row in byte c / 8
    size_t stride;
    std::array<int, 3> size;                     // t, r, c in voxels
    Family family;
    int ds;                                      // voxels per cell along each axis
    int64_t min_cells, max_cells;                // keep min <= cells of a piece < max
    double margin;                               // a path clears depth + margin voxels around it
    std::array<int, 3> offset;                   // z, y, x of the first voxel
};

class SlabTracer {
public:
    std::vector<int32_t> points;                 // z, y, x of the track vertices
    std::vector<int64_t> offsets;
    double label_share = 1;                      // of the time of run(): the steps before the skeletons

    void run(const SlabInput& input)
    {
        in_ = input;
        axis_ = in_.family == H ? std::array{0, 1, 2} : in_.family == VY ? std::array{1, 0, 2}
                                                                          : std::array{1, 2, 0};
        for (int a = 0; a < 3; ++a)
            size_[a] = in_.size[a] / in_.ds;
        points.clear();
        offsets.assign(1, 0);
        label_share = 1;
        clear2_.clear();
        if (size_[0] == 0 || size_[1] == 0 || size_[2] == 0)
            return;
        const auto start = std::chrono::steady_clock::now();
        label_voxels();
        pool_labels();
        split_parts();
        const auto labelled = std::chrono::steady_clock::now();
        prepare_parts();
        for (size_t p = 0; p + 1 < part_start_.size(); ++p)
            if (part_start_[p] < part_start_[p + 1])
                trace_part({parts_.data() + part_start_[p], parts_.data() + part_start_[p + 1]});
        const std::chrono::duration<double> label = labelled - start;
        label_share = label / std::max(std::chrono::duration<double>(std::chrono::steady_clock::now() - start),
                                       std::chrono::duration<double>(1e-9));
    }

private:
    // ---------------------------------------------------------------- the slab

    void label_voxels()
    {
        const int nt = in_.size[0], nr = in_.size[1], nc = in_.size[2];
        const size_t bytes = size_t(nc + 7) / 8, words = size_t(nc + 63) / 64;
        std::vector<uint64_t> row(words, 0);
        voxel_runs_.clear();
        voxel_row_.assign(1, 0);
        labels_.parent.clear();
        auto always = [](uint32_t, uint32_t) { return true; };
        for (int r = 0; r < nr; ++r) {
            for (int t = 0; t < nt; ++t) {
                std::memcpy(row.data(), in_.bits + (size_t(t) * nr + r) * in_.stride, bytes);
                if (nc % 64)
                    row.back() &= (uint64_t(1) << (nc % 64)) - 1;
                uint64_t before = 0;
                bool open = false;
                for (size_t k = 0; k < words; ++k) {
                    // bits that differ from the bit before them open or close a run
                    for (uint64_t edge = row[k] ^ (row[k] << 1 | before); edge; edge &= edge - 1) {
                        const uint32_t c = uint32_t(k * 64 + std::countr_zero(edge));
                        if (open)
                            voxel_runs_.back().end = c;
                        else
                            voxel_runs_.push_back({c, uint32_t(nc)});
                        open = !open;
                    }
                    before = row[k] >> 63;
                }
                const uint32_t begin = voxel_row_.back(), end = uint32_t(voxel_runs_.size());
                for (uint32_t i = begin; i < end; ++i)
                    labels_.parent.push_back(i);
                voxel_row_.push_back(end);
                const size_t here = voxel_row_.size() - 2;
                if (t > 0)
                    join_rows(labels_, voxel_runs_, begin, end, voxel_row_[here - 1], begin, 0, always);
                if (r > 0)
                    join_rows(labels_, voxel_runs_, begin, end, voxel_row_[here - nt],
                              voxel_row_[here - nt + 1], 0, always);
            }
        }
        // Labels count from 1; larger means a later first voxel in z, y, x order.
        first_voxel_.assign(labels_.number(1), std::numeric_limits<int64_t>::max());
        first_voxel_[0] = -1;
        const int64_t ny = in_.size[axis_[1]], nx = in_.size[axis_[2]];
        for (int r = 0; r < nr; ++r) {
            for (int t = 0; t < nt; ++t) {
                const size_t here = size_t(r) * nt + t;
                for (uint32_t i = voxel_row_[here]; i < voxel_row_[here + 1]; ++i) {
                    const std::array<int64_t, 3> at{t, r, int64_t(voxel_runs_[i].begin)};
                    int64_t& first = first_voxel_[labels_.parent[i]];
                    first = std::min(first, (at[axis_[0]] * ny + at[axis_[1]]) * nx + at[axis_[2]]);
                }
            }
        }
    }

    // Runs of cells of one label, with the largest label of the voxels of a cell.
    void pool_labels()
    {
        const int ds = in_.ds, nt = in_.size[0], cells = size_[2];
        std::vector<uint32_t> label(cells, 0), cell_of(in_.size[2] + 1);
        for (size_t c = 0; c < cell_of.size(); ++c)
            cell_of[c] = uint32_t(c / ds);
        std::vector<uint64_t> filled(cells / 64 + 1, 0);
        count_.assign(first_voxel_.size(), 0);
        cell_runs_.clear();
        for (int row = 0; row < size_[1] * size_[0]; ++row) {
            const int r0 = row / size_[0] * ds, t0 = row % size_[0] * ds;
            for (int r = r0; r < r0 + ds; ++r) {
                const size_t here = size_t(r) * nt + t0;
                for (uint32_t i = voxel_row_[here]; i < voxel_row_[here + ds]; ++i) {
                    const uint32_t mine = labels_.parent[i];
                    const uint32_t begin = cell_of[voxel_runs_[i].begin];
                    const uint32_t end = std::min(cell_of[voxel_runs_[i].end - 1] + 1, uint32_t(cells));
                    for (uint32_t c = begin; c < end; ++c) {
                        if (label[c] != mine && first_voxel_[mine] > first_voxel_[label[c]])
                            label[c] = mine;
                        filled[c / 64] |= uint64_t(1) << (c % 64);
                    }
                }
            }
            const size_t row_begin = cell_runs_.size();
            for (size_t k = 0; k < filled.size(); ++k) {
                for (; filled[k]; filled[k] &= filled[k] - 1) {
                    const uint32_t c = uint32_t(k * 64 + std::countr_zero(filled[k]));
                    if (cell_runs_.size() > row_begin && cell_runs_.back().end == c
                        && cell_runs_.back().label == label[c])
                        ++cell_runs_.back().end;
                    else
                        cell_runs_.push_back({c, c + 1, label[c], uint32_t(row)});
                    ++count_[label[c]];
                    label[c] = 0;
                }
            }
        }
        std::erase_if(cell_runs_, [&](const CellRun& run) {
            return count_[run.label] < in_.min_cells || count_[run.label] >= in_.max_cells;
        });
    }

    // Group the runs by 26-connected part; parts of fewer than min_cells cells keep no runs.
    void split_parts()
    {
        const int nT = size_[0], rows = size_[1] * nT;
        std::vector<uint32_t> start(rows + 1, 0);
        Sets sets;
        for (const CellRun& run : cell_runs_) {
            ++start[run.row + 1];
            sets.parent.push_back(uint32_t(sets.parent.size()));
        }
        for (int row = 0; row < rows; ++row)
            start[row + 1] += start[row];
        auto same = [&](uint32_t i, uint32_t k) { return cell_runs_[i].label == cell_runs_[k].label; };
        for (int row = 0; row < rows; ++row) {
            const int t = row % nT;
            auto join = [&](int other) {
                if (other >= 0)
                    join_rows(sets, cell_runs_, start[row], start[row + 1], start[other],
                              start[other + 1], 1, same);
            };
            if (t > 0)
                join(row - 1);
            for (int u = std::max(t - 1, 0); u < std::min(t + 2, nT); ++u)
                join(row - t - nT + u);
        }
        const uint32_t parts = sets.number(0);
        std::vector<int64_t> cells(parts, 0);
        std::vector<uint32_t> at(parts + 1, 0);
        for (size_t i = 0; i < cell_runs_.size(); ++i)
            cells[sets.parent[i]] += cell_runs_[i].end - cell_runs_[i].begin;
        for (size_t i = 0; i < cell_runs_.size(); ++i)
            at[sets.parent[i] + 1] += cells[sets.parent[i]] >= in_.min_cells;
        for (uint32_t p = 0; p < parts; ++p)
            at[p + 1] += at[p];
        part_start_ = at;
        parts_.resize(at[parts]);
        for (size_t i = 0; i < cell_runs_.size(); ++i)
            if (cells[sets.parent[i]] >= in_.min_cells)
                parts_[at[sets.parent[i]]++] = cell_runs_[i];
    }

    // ---------------------------------------------------------------- one part

    struct PartRuns { const CellRun *first, *last; };

    void prepare_parts()
    {
        // Links to the neighbouring rows: r - 1 and r + 1 in the own layer, then the three
        // rows of the other layer, or of the layers below and above.
        links_ = size_[0] == 1 ? 2 : size_[0] == 2 ? 5 : 8;
        for (int k = 0; k < links_; ++k) {
            const int steps = k < 2 ? 1 : 1 + std::abs((k - 2) % 3 - 1);
            straight_[k] = std::sqrt(float(steps));
            diagonal_[k] = std::sqrt(float(steps + 1));
        }
        // One bit per cell that is still valid; a free word before every row lets windows
        // around the first and last columns read zeros.
        row_words_ = size_[2] / 64 + 2;
        valid_.assign(size_t(size_[0]) * size_[1] * row_words_ + 2, 0);
        if (valid_.size() * 64 > None)
            throw std::invalid_argument("the slab is too large");
        for (int m = 0; m < 1024; ++m)
            isqrt_[m] = uint8_t(std::sqrt(double(m)));
    }

    // The row a link leads to: its layer and row steps from a cell in layer t.
    std::pair<int, int> link_step(int link, int t) const
    {
        if (link < 2)
            return {0, 2 * link - 1};
        return {size_[0] == 2 ? 1 - 2 * t : link < 5 ? -1 : 1, (link - 2) % 3 - 1};
    }

    // f(neighbour, length of the step) for the up to 26 neighbours of a cell.
    template <class F>
    void each_neighbour(uint32_t cell, F&& f) const
    {
        if (sides_[cell] & 1)
            f(cell - 1, 1.f);
        if (sides_[cell] & 2)
            f(cell + 1, 1.f);
        const uint32_t* link = &link_[size_t(cell) * links_];
        for (int k = 0; k < links_; ++k) {
            uint32_t id = link[k] & IdMask;
            if (link[k] >> 28 & 1)
                f(id++, diagonal_[k]);
            if (link[k] >> 28 & 2)
                f(id++, straight_[k]);
            if (link[k] >> 28 & 4)
                f(id, diagonal_[k]);
        }
    }

    // The neighbour straight along a link, or None.
    uint32_t along(uint32_t cell, int k) const
    {
        const uint32_t link = link_[size_t(cell) * links_ + k];
        return link >> 28 & 2 ? (link & IdMask) + (link >> 28 & 1) : None;
    }

    std::array<int, 3> zyx(uint32_t cell) const
    {
        return {at_[axis_[0]][cell], at_[axis_[1]][cell], at_[axis_[2]][cell]};
    }

    bool is_valid(uint32_t cell) const { return valid_[bit_[cell] / 64] >> (bit_[cell] % 64) & 1; }

    void trace_part(PartRuns part)
    {
        load_cells(part);
        measure_depth();
        find_border_targets();
        uint32_t root;
        if (targets_.empty()) {
            // no border: the cell farthest from the first one in x, y, z order
            uint32_t first = 0;
            for (uint32_t i = 1; i < cells_; ++i) {
                const auto a = zyx(i), b = zyx(first);
                if (std::array{a[2], a[1], a[0]} < std::array{b[2], b[1], b[0]})
                    first = i;
            }
            measure_length(first);
            root = uint32_t(std::max_element(length_.begin(), length_.end()) - length_.begin());
        } else {
            root = targets_.front();
        }
        measure_length(root);
        set_costs(root);
        parent_.assign(cells_, None);
        walked_.assign(cells_, 0);
        walk_ = 0;
        children_.assign(cells_, 0);
        skeleton_.assign(1, root);
        for (size_t k = 1; k < targets_.size(); ++k)
            add_path(targets_[k]);
        size_t level = level_end_.size();
        for (uint32_t cell; (cell = farthest_valid(level)) != None;)
            add_path(cell);
        write_tracks(root);
    }

    void load_cells(PartRuns part)
    {
        const int nT = size_[0];
        const int row0 = int(part.first->row) / nT * nT;
        const int rows = int(part.last[-1].row) / nT * nT + nT - row0;
        runs_.assign(part.first, part.last);
        run_id_.clear();
        row_start_.assign(rows + 1, 0);
        cells_ = 0;
        for (const CellRun& run : runs_) {
            run_id_.push_back(cells_);
            cells_ += run.end - run.begin;
            ++row_start_[run.row - row0 + 1];
        }
        for (int row = 0; row < rows; ++row)
            row_start_[row + 1] += row_start_[row];
        for (auto& at : at_)
            at.resize(cells_);
        bit_.resize(cells_);
        sides_.resize(cells_);
        low_ = {nT, row0 / nT, size_[2]};
        high_ = {0, int(part.last[-1].row) / nT, 0};
        link_.assign(size_t(cells_) * links_, 0);
        for (size_t q = 0; q < runs_.size(); ++q) {
            const CellRun& run = runs_[q];
            const int t = int(run.row) % nT, r = int(run.row) / nT;
            const uint32_t id = run_id_[q], length = run.end - run.begin;
            const size_t word = (size_t(t) * size_[1] + r) * row_words_ + 1;
            for (uint32_t i = 0; i < length; ++i) {
                at_[0][id + i] = t;
                at_[1][id + i] = r;
                at_[2][id + i] = int(run.begin + i);
                bit_[id + i] = uint32_t(word * 64 + run.begin + i);
                sides_[id + i] = 3;
                valid_[bit_[id + i] / 64] |= uint64_t(1) << (bit_[id + i] % 64);
            }
            sides_[id] &= 2;
            sides_[id + length - 1] &= 1;
            low_[0] = std::min(low_[0], t);
            high_[0] = std::max(high_[0], t);
            low_[2] = std::min(low_[2], int(run.begin));
            high_[2] = std::max(high_[2], int(run.end) - 1);
            for (int k = 0; k < links_; ++k) {
                const auto [dt, dr] = link_step(k, t);
                const int other = int(run.row) - row0 + dr * nT + dt;
                if (t + dt < 0 || t + dt >= nT || other < 0 || other >= rows)
                    continue;
                for (uint32_t j = row_start_[other]; j < row_start_[other + 1]; ++j) {
                    if (runs_[j].end < run.begin)
                        continue;
                    if (runs_[j].begin > run.end)
                        break;
                    link_runs(run, id, runs_[j], run_id_[j], k);
                }
            }
        }
    }

    // Link the cells of a run to the cells at c - 1, c and c + 1 of a run in link k's row: the id
    // of the first of them, and which of the three exist.
    void link_runs(const CellRun& run, uint32_t id, const CellRun& other, uint32_t other_id, int k)
    {
        const uint32_t begin = std::max(run.begin, other.begin ? other.begin - 1 : 0);
        const uint32_t end = std::min(run.end, other.end + 1);
        for (uint32_t c = begin; c < end; ++c) {
            uint32_t seen = 7;
            if (c < other.begin + 1)
                seen &= c + 1 == other.begin ? 4u : 6u;
            if (c + 1 >= other.end)
                seen &= c == other.end ? 1u : 3u;
            uint32_t& link = link_[size_t(id + c - run.begin) * links_ + k];
            if (link == 0)
                link = other_id + (c > other.begin ? c - 1 - other.begin : 0);
            link |= seen << 28;
        }
    }

    // Squared distances, in cells, to the nearest cell outside the part. The array's edge is no
    // boundary for depth2_, but it is one for flat2_, the distance within the cell's layer.
    void measure_depth()
    {
        const bool whole = int64_t(cells_) == int64_t(size_[0]) * size_[1] * size_[2];
        const bool at_edge = low_[1] == 0 || high_[1] == size_[1] - 1 || low_[2] == 0
                             || high_[2] == size_[2] - 1;
        flat2_.resize(cells_);
        depth2_.resize(cells_);
        measure_layers(true, flat2_);
        if (at_edge && !whole)
            measure_layers(false, depth2_);
        else
            depth2_ = flat2_;
        if (size_[0] > 1) {
            const int below = 3, above = size_[0] == 2 ? 3 : 6;
            layer2_ = depth2_;
            for (uint32_t i = 0; i < cells_; ++i) {
                const int t = at_[0][i];
                int best = layer2_[i];
                for (int side = -1; side <= 1; side += 2) {
                    uint32_t cell = i;
                    for (int s = 1; s * s < best; ++s) {
                        const int u = t + side * s;
                        if (u < 0 || u >= size_[0]) {
                            if (whole)
                                best = s * s;
                            break;
                        }
                        cell = along(cell, side < 0 ? below : above);
                        best = std::min(best, s * s + (cell == None ? 0 : layer2_[cell]));
                        if (cell == None)
                            break;
                    }
                }
                depth2_[i] = best;
            }
        }
        deepest2_ = *std::max_element(depth2_.begin(), depth2_.end());
    }

    // Exact squared distances within the layers: along the rows first, then across them.
    void measure_layers(bool edge_counts, std::vector<int>& out)
    {
        constexpr int Open = 1 << 14;            // nothing outside on this side
        side_.resize(cells_);
        uint32_t i = 0;
        for (const CellRun& run : runs_) {
            const int left = edge_counts || run.begin > 0 ? 1 : Open;
            const int right = edge_counts || int(run.end) < size_[2] ? 1 : Open;
            const int length = int(run.end - run.begin);
            for (int c = 0; c < length; ++c)
                side_[i + c] = std::min(left + c, right + length - 1 - c);
            i += length;
        }
        for (uint32_t cell = 0; cell < cells_; ++cell) {
            int best = side_[cell] * side_[cell];
            for (int k = 0; k < 2; ++k) {
                uint32_t other = cell;
                for (int s = 1; s * s < best; ++s) {
                    other = along(other, k);
                    if (other == None) {
                        const int r = at_[1][cell] + (2 * k - 1) * s;
                        if (edge_counts || (r >= 0 && r < size_[1]))
                            best = s * s;
                        break;
                    }
                    best = std::min(best, s * s + side_[other] * side_[other]);
                }
            }
            out[cell] = best;
        }
    }

    // Paths start at the deepest cell of every patch the part has on a face of the slab, so that
    // tracks run to the border. The first target becomes the root.
    void find_border_targets()
    {
        targets_.clear();
        auto sorted = size_;
        std::sort(sorted.begin(), sorted.end());
        if (sorted[1] == 1)
            return;
        std::vector<std::array<int, 3>> found;
        std::vector<uint32_t> found_cell;
        for (int face = 0; face < 6; ++face) {
            const int a = axis_[2 - face / 2];                   // the faces of x, then y, then z
            const int side = face % 2 ? size_[a] - 1 : 0;
            if ((face % 2 && size_[a] == 1) || low_[a] > side || high_[a] < side)
                continue;
            std::vector<std::pair<std::array<int, 3>, uint32_t>> picks;
            if (a == 0 && size_[0] == 1) {
                patch_.resize(cells_);
                for (uint32_t i = 0; i < cells_; ++i)
                    patch_[i] = i;
                picks.push_back(deepest_of_patch(a));
            } else {
                seen_.assign(cells_, 0);
                for (uint32_t i = 0; i < cells_; ++i) {
                    if (at_[a][i] != side || seen_[i])
                        continue;
                    patch_.assign(1, i);
                    seen_[i] = 1;
                    for (size_t k = 0; k < patch_.size(); ++k)
                        each_neighbour(patch_[k], [&](uint32_t j, float) {
                            if (at_[a][j] == side && !seen_[j]) {
                                seen_[j] = 1;
                                patch_.push_back(j);
                            }
                        });
                    picks.push_back(deepest_of_patch(a));
                }
            }
            std::sort(picks.begin(), picks.end());
            for (const auto& [place, cell] : picks) {
                if (std::find(found.begin(), found.end(), place) == found.end()) {
                    found.push_back(place);
                    found_cell.push_back(cell);
                }
            }
        }
        // Kimimaro takes its targets from the end of a Python set of (z, y, x). The order is
        // arbitrary, but the first one becomes the root and so decides many paths.
        for (uint32_t k : python_set_order(found))
            targets_.push_back(found_cell[k]);
        std::reverse(targets_.begin(), targets_.end());
    }

    // The cell of patch_ deepest within its face, where the array's edge counts as outside. Among
    // equals the one nearest to the centroid, taken to the next whole cell towards the middle of
    // the face, and then the last in y, x, z order.
    std::pair<std::array<int, 3>, uint32_t> deepest_of_patch(int face_axis)
    {
        std::array<int, 3> centre{};
        for (int a = 0; a < 3; ++a) {
            int64_t sum = 0;
            const int64_t n = int64_t(patch_.size());
            for (uint32_t i : patch_)
                sum += at_[a][i];
            centre[a] = int(sum / n) + (a != face_axis && 2 * sum < size_[a] * n);
        }
        uint32_t best = None;
        std::array<int64_t, 5> best_rank{};
        for (uint32_t i : patch_) {
            const int64_t depth = face_axis == 0 ? flat2_[i] : depth_in_face(i, face_axis);
            if (best != None && depth < best_rank[0])
                continue;
            int64_t away = 0;
            for (int a = 0; a < 3; ++a)
                away += int64_t(at_[a][i] - centre[a]) * (at_[a][i] - centre[a]);
            const auto [z, y, x] = zyx(i);
            const std::array<int64_t, 5> rank{depth, -away, y, x, z};
            if (best == None || rank > best_rank) {
                best = i;
                best_rank = rank;
            }
        }
        return {zyx(best), best};
    }

    // Squared distance to the outside within a face across the rows, by trying the cells around: such
    // a face is only as wide as the slab is thick.
    int depth_in_face(uint32_t cell, int face_axis) const
    {
        const int across = face_axis == 1 ? 2 : 1, reach = size_[0];
        int best = reach * reach;
        for (int dt = -reach; dt <= reach; ++dt) {
            for (int d = -reach; d <= reach; ++d) {
                std::array<int, 3> at{at_[0][cell] + dt, at_[1][cell], at_[2][cell]};
                at[across] += d;
                bool inside = true;
                for (int a = 0; a < 3; ++a)
                    inside = inside && at[a] >= 0 && at[a] < size_[a];
                if (inside) {
                    const size_t word = (size_t(at[0]) * size_[1] + at[1]) * row_words_ + 1 + at[2] / 64;
                    inside = valid_[word] >> (at[2] % 64) & 1;
                }
                if (!inside)
                    best = std::min(best, dt * dt + d * d);
            }
        }
        return best;
    }

    // Path lengths from a cell, in cells. No step is shorter than 1, so all cells of a bucket of
    // width 1 are final once it is reached. Leaves the cells in by_length_, bucket after bucket.
    void measure_length(uint32_t from)
    {
        length_.assign(cells_, Far);
        by_length_.clear();
        level_end_.clear();
        for (auto& bucket : buckets_)
            bucket.clear();
        length_[from] = 0;
        buckets_[0].push_back(from);
        for (int level = 0; by_length_.size() < cells_; ++level) {
            std::vector<uint32_t>& bucket = buckets_[level % 3];
            for (uint32_t cell : bucket) {
                const float length = length_[cell];
                if (int(length) != level)
                    continue;                    // a shorter way was found meanwhile
                by_length_.push_back(cell);
                each_neighbour(cell, [&](uint32_t other, float step) {
                    const float reached = length + step;
                    if (reached < length_[other]) {
                        if (int(reached) != int(length_[other]))
                            buckets_[int(reached) % 3].push_back(other);
                        length_[other] = reached;
                    }
                });
            }
            bucket.clear();
            level_end_.push_back(by_length_.size());
        }
    }

    // Cost of stepping onto a cell: high near the surface of the part, low along its middle.
    void set_costs(uint32_t root)
    {
        const float longest = *std::max_element(length_.begin(), length_.end());
        const float deepest = std::sqrt(float(deepest2_)) * float(in_.ds);
        const float per_depth = 1.f / float(std::pow(double(deepest), 1.01));
        const float per_length = longest > 0 ? 1.f / longest : 0.f;
        cost_.resize(cells_);
        for (uint32_t i = 0; i < cells_; ++i) {
            float shallow = 1.f - std::sqrt(float(depth2_[i])) * float(in_.ds) * per_depth;
            for (int k = 0; k < 4; ++k)
                shallow *= shallow;
            cost_[i] = 5000.f * shallow + length_[i] * per_length;
        }
        cost_[root] = 0;                         // 0 marks the skeleton
        spent_.assign(cells_, Far);
        from_.resize(cells_);
        while (int(clear2_.size()) <= deepest2_) {
            // the largest squared distance, in cells, below depth + margin
            const double radius = double(std::sqrt(float(clear2_.size())) * float(in_.ds)) + in_.margin;
            const double cell2 = double(in_.ds) * in_.ds;
            int limit = int(radius * radius / cell2) + 1;
            while (limit * cell2 >= radius * radius)
                --limit;
            clear2_.push_back(limit);
        }
    }

    // The valid cell farthest from the root, from the last bucket that still has one.
    uint32_t farthest_valid(size_t& level)
    {
        while (level > 0) {
            const size_t begin = level > 1 ? level_end_[level - 2] : 0;
            size_t end = begin;
            uint32_t best = None;
            for (size_t k = begin; k < level_end_[level - 1]; ++k) {
                const uint32_t cell = by_length_[k];
                if (!is_valid(cell))
                    continue;
                by_length_[end++] = cell;
                if (best == None || length_[cell] > length_[best]
                    || (length_[cell] == length_[best] && cell < best))
                    best = cell;
            }
            level_end_[level - 1] = end;
            if (best != None)
                return best;
            --level;
        }
        return None;
    }

    // Add the cheapest path from a cell to the skeleton and clear the cells around it.
    void add_path(uint32_t start)
    {
        path_.clear();
        if (cost_[start] != 0) {
            uint32_t cell = cheapest_way(start);
            const uint32_t joint = skeleton_neighbour(cell);
            path_.push_back(joint);
            uint32_t up = joint;
            for (;; cell = from_[cell]) {
                parent_[cell] = up;
                ++children_[up];
                path_.push_back(cell);
                skeleton_.push_back(cell);
                up = cell;
                if (cell == start)
                    break;
            }
            for (uint32_t i : reached_)
                spent_[i] = Far;
        } else {
            path_.push_back(start);
        }
        // Every path cell that was still valid clears the valid cells near it; all of them see the
        // cells as they were before this path.
        cleared_.clear();
        for (uint32_t i : path_) {
            cost_[i] = 0;
            if (is_valid(i) && !clear_window(i))
                clear_by_walking(i);
        }
        for (const auto& [bit, mask] : cleared_) {
            valid_[bit / 64] &= ~(mask << (bit % 64));
            valid_[bit / 64 + 1] &= ~(mask >> 1 >> (63 - bit % 64));
        }
    }

    // Dijkstra's search from a cell; returns the first cell, by cost, next to the skeleton. The cost
    // belongs to the cell stepped on, so the first way that reaches a cell is its cheapest.
    uint32_t cheapest_way(uint32_t start)
    {
        queue_.reset(cells_);
        spent_[start] = 0;
        reached_.assign(1, start);
        queue_.push(start, 0);
        for (;;) {
            const uint32_t cell = queue_.pop(spent_);
            const float spent = spent_[cell];
            bool at_skeleton = false;
            each_neighbour(cell, [&](uint32_t other, float) {
                if (cost_[other] == 0) {
                    at_skeleton = true;
                } else if (spent_[other] == Far) {
                    spent_[other] = spent + cost_[other];
                    from_[other] = cell;
                    reached_.push_back(other);
                    queue_.push(other, spent_[other]);
                }
            });
            if (at_skeleton)
                return cell;
        }
    }

    // The skeleton cell a path joins: the nearest neighbour; among equals a step along z before y
    // before x, a diagonal in zy before yx before zx, and the lower coordinate first.
    uint32_t skeleton_neighbour(uint32_t cell) const
    {
        static constexpr std::array<int, 8> Order{0, 2, 1, 4, 0, 5, 3, 6};    // by the axes that move: z 4, y 2, x 1
        uint32_t best = None;
        int best_rank = 0;
        const auto here = zyx(cell);
        each_neighbour(cell, [&](uint32_t other, float) {
            if (cost_[other] != 0)
                return;
            const auto there = zyx(other);
            int moves = 0, up = 0;
            for (int a = 0; a < 3; ++a) {
                moves = 2 * moves + (there[a] != here[a]);
                up = 2 * up + (there[a] > here[a]);
            }
            const int rank = Order[moves] * 8 + up;
            if (best == None || rank < best_rank) {
                best = other;
                best_rank = rank;
            }
        });
        return best;
    }

    // Record the valid cells closer to a path cell than its depth plus the margin, 64 columns of a row at
    // a time. Only the usual case is accepted, where these cells are plainly connected: one run per
    // row that touches the run one row nearer to the path cell, or in the layer nearer to it.
    bool clear_window(uint32_t cell)
    {
        const int limit = clear2_[depth2_[cell]];
        if (limit >= int(isqrt_.size()))
            return false;
        const size_t before = cleared_.size();
        const int t = at_[0][cell], r = at_[1][cell], reach = isqrt_[limit];
        const size_t corner = bit_[cell] - 32;   // the window's first column, in the cell's row
        std::array<std::array<uint64_t, 64>, 2> rows;
        for (int side = -1; side <= 1; side += 2) {
            for (int dt = side < 0 ? 0 : 1; dt <= reach && t + side * dt >= 0 && t + side * dt < size_[0]; ++dt) {
                const int width = isqrt_[limit - dt * dt];
                const int first = std::max(-width, -r), last = std::min(width, size_[1] - 1 - r);
                std::array<uint64_t, 64>& here = rows[dt % 2];
                here.fill(0);
                for (int dr = first; dr <= last; ++dr) {
                    const size_t bit = corner + (ptrdiff_t(side * dt) * size_[1] + dr) * ptrdiff_t(row_words_ * 64);
                    const int half = isqrt_[limit - dt * dt - dr * dr];
                    const uint64_t disc = ((uint64_t(2) << (2 * half)) - 1) << (32 - half);
                    here[dr + 32] = disc & (valid_[bit / 64] >> (bit % 64)
                                            | valid_[bit / 64 + 1] << 1 << (63 - bit % 64));
                    if (here[dr + 32])
                        cleared_.push_back({bit, here[dr + 32]});
                }
                for (int dr = first; dr <= last; ++dr) {
                    const uint64_t cells = here[dr + 32];
                    const uint64_t nearer = dt > 0 ? rows[1 - dt % 2][dr + 32]
                                            : dr == 0 ? cells : here[dr + (dr < 0 ? 33 : 31)];
                    const bool one_run = (cells & (cells + (cells & -cells))) == 0;
                    if (cells && !(one_run && cells & (nearer | nearer << 1 | nearer >> 1))) {
                        cleared_.resize(before);
                        return false;
                    }
                }
            }
        }
        return true;
    }

    // The same for any size and shape: the valid cells that a walk over valid cells reaches from the
    // path cell without leaving the ball.
    void clear_by_walking(uint32_t start)
    {
        const int limit = clear2_[depth2_[start]];
        ++walk_;
        walked_[start] = walk_;
        stack_.assign(1, start);
        while (!stack_.empty()) {
            const uint32_t cell = stack_.back();
            stack_.pop_back();
            cleared_.push_back({bit_[cell], 1});
            each_neighbour(cell, [&](uint32_t other, float) {
                if (walked_[other] == walk_ || !is_valid(other))
                    return;
                int away = 0;
                for (const auto& at : at_)
                    away += (at[other] - at[start]) * (at[other] - at[start]);
                if (away <= limit) {
                    walked_[other] = walk_;
                    stack_.push_back(other);
                }
            });
        }
    }

    // The skeleton of a part is a tree with links towards the root. A track runs from one end or
    // branching to the next.
    void write_tracks(uint32_t root)
    {
        auto inner = [&](uint32_t cell) { return children_[cell] == (cell == root ? 2 : 1); };
        std::vector<uint32_t>& chain = path_;
        std::vector<uint32_t> half;              // of the track that passes through an inner root
        for (uint32_t end : skeleton_) {
            if (end == root || inner(end))
                continue;
            chain.assign(1, end);
            do
                chain.push_back(parent_[chain.back()]);
            while (chain.back() != root && inner(chain.back()));
            if (chain.back() == root && inner(root)) {
                if (half.empty()) {
                    half = chain;
                    continue;
                }
                chain.insert(chain.end(), half.rbegin() + 1, half.rend());
            }
            if (int(chain.size()) < MinTrackCells)
                continue;
            // villa's tracks start at the end with the smaller z, y, x (98 of 100 do), and its patch grower counts on
            // neighbours that run the same way: with random directions the patches lose a third of their area.
            if (zyx(chain.back()) < zyx(chain.front()))
                std::reverse(chain.begin(), chain.end());
            for (uint32_t cell : chain) {
                const auto place = zyx(cell);
                for (int a = 0; a < 3; ++a)
                    points.push_back(place[a] * in_.ds + in_.offset[a]);
            }
            offsets.push_back(int64_t(points.size() / 3));
        }
    }

    SlabInput in_{};
    std::array<int, 3> axis_{};                  // which of t, r, c is z, y, x
    std::array<int, 3> size_{};                  // t, r, c in cells

    // the slab
    std::vector<VoxelRun> voxel_runs_;           // by r, then t, then c
    std::vector<uint32_t> voxel_row_;
    Sets labels_;
    std::vector<int64_t> first_voxel_, count_;   // by label
    std::vector<CellRun> cell_runs_, parts_;
    std::vector<uint32_t> part_start_;

    // the links between cells
    int links_ = 0;
    std::array<float, 8> straight_{}, diagonal_{};
    size_t row_words_ = 0;
    std::vector<uint64_t> valid_;
    std::array<uint8_t, 1024> isqrt_{};
    std::vector<int> clear2_;                    // by squared depth

    // one part
    std::vector<CellRun> runs_;
    std::vector<uint32_t> run_id_, row_start_;
    uint32_t cells_ = 0;
    std::array<int, 3> low_{}, high_{};
    std::array<std::vector<int>, 3> at_;         // t, r, c of a cell
    std::vector<uint32_t> bit_, link_;
    std::vector<uint8_t> sides_, seen_, children_;
    std::vector<int> side_, flat2_, layer2_, depth2_;
    int deepest2_ = 0;
    std::vector<uint32_t> targets_, patch_, by_length_, parent_, from_, skeleton_, path_, reached_, stack_, walked_;
    uint32_t walk_ = 0;
    std::vector<size_t> level_end_;
    std::array<std::vector<uint32_t>, 3> buckets_;
    std::vector<float> length_, cost_, spent_;
    std::vector<std::pair<size_t, uint64_t>> cleared_;
    CostQueue queue_;
};

template <class T>
nb::ndarray<nb::numpy, T> to_numpy(std::vector<T>&& values, std::initializer_list<size_t> shape)
{
    auto* kept = new std::vector<T>(std::move(values));
    nb::capsule owner(kept, [](void* p) noexcept { delete static_cast<std::vector<T>*>(p); });
    return nb::ndarray<nb::numpy, T>(kept->data(), shape, owner);
}

Family family_of(const std::string& name)
{
    if (name != "h" && name != "vy" && name != "vx")
        throw std::invalid_argument("family must be h, vy or vx");
    return name == "h" ? H : name == "vy" ? VY : VX;
}

// Set bit `bit + i` of a row for every voxel i above zero.
void pack_row(const uint8_t* voxel, ptrdiff_t step, ptrdiff_t count, uint8_t* row, size_t bit)
{
    constexpr uint64_t Low7 = 0x7f7f7f7f7f7f7f7fu, Ones = 0x0101010101010101u;
    for (; count > 0; count -= 8, voxel += 8 * step, bit += 8) {
        uint64_t eight = 0;
        if (step == 1 && count >= 8)
            std::memcpy(&eight, voxel, 8);
        else
            for (ptrdiff_t i = 0; i < std::min<ptrdiff_t>(count, 8); ++i)
                eight |= uint64_t(voxel[i * step]) << (8 * i);
        if (eight == 0)
            continue;
        // a 1 in every byte above zero; the product brings the eight of them together
        const uint64_t set = (((eight & Low7) + Low7) | eight) >> 7 & Ones;
        const uint32_t bits = uint32_t(set * 0x0102040810204080u >> 56) << (bit % 8);
        row[bit / 8] |= uint8_t(bits);
        if (bits >> 8)
            row[bit / 8 + 1] |= uint8_t(bits >> 8);
    }
}

using Bits = nb::ndarray<nb::numpy, const uint8_t, nb::ndim<3>, nb::c_contig>;
using Slab = nb::ndarray<nb::numpy, uint8_t, nb::ndim<3>, nb::c_contig>;
using Chunk = nb::ndarray<nb::numpy, const uint8_t, nb::ndim<3>>;

// Copy a chunk of the volume, as bits, into the slabs it touches. Plane 0 of slab k is plane
// first[k] of the chunk, and the chunk starts at `row` and `column` of the slabs.
void pack_chunk(const Chunk& chunk, const std::string& family, const std::vector<int64_t>& first,
                const std::vector<Slab>& slabs, size_t row, size_t column)
{
    const Family kind = family_of(family);
    const std::array<int, 3> axis = kind == H ? std::array{0, 1, 2} : kind == VY ? std::array{1, 0, 2}
                                                                                 : std::array{2, 0, 1};
    const auto size = [&](int a) { return int64_t(chunk.shape(axis[a])); };
    const auto step = [&](int a) { return ptrdiff_t(chunk.stride(axis[a])); };
    if (first.size() != slabs.size())
        throw std::invalid_argument("one first plane per slab is needed");
    for (const Slab& slab : slabs)
        if (row + size(1) > slab.shape(1) || column + size(2) > slab.shape(2) * 8)
            throw std::invalid_argument("the chunk does not fit into the slab");
    nb::gil_scoped_release release;
    for (int64_t r = 0; r < size(1); ++r) {
        for (size_t k = 0; k < slabs.size(); ++k) {
            const int64_t end = std::min(int64_t(slabs[k].shape(0)), size(0) - first[k]);
            for (int64_t t = std::max<int64_t>(0, -first[k]); t < end; ++t)
                pack_row(chunk.data() + (first[k] + t) * step(0) + r * step(1), step(2), size(2),
                         slabs[k].data() + (t * slabs[k].shape(1) + row + r) * slabs[k].shape(2), column);
        }
    }
}

// The tracks of a slab given as bits [t][r][byte]: their points (z, y, x), where each track
// starts, and the share of the time that went into labelling, before the skeletons.
auto slab_tracks(const Bits& bits, int columns, const std::string& family, std::array<int, 3> offset,
                 int downsample_factor, int64_t dust_threshold, int64_t max_area_threshold, double margin)
{
    if (downsample_factor < 1 || columns < 0 || size_t(columns) > bits.shape(2) * 8)
        throw std::invalid_argument("bits, columns and downsample_factor do not fit together");
    const int64_t cell = int64_t(downsample_factor) * downsample_factor * downsample_factor;
    const SlabInput input{
        bits.data(), bits.shape(2), {int(bits.shape(0)), int(bits.shape(1)), columns},
        family_of(family), downsample_factor,
        std::max<int64_t>(1, dust_threshold / cell), std::clamp<int64_t>(max_area_threshold / cell, 1, IdMask),
        margin, offset};
    static thread_local SlabTracer tracer;       // keeps its memory for the next slab
    {
        nb::gil_scoped_release release;
        tracer.run(input);
    }
    const size_t points = tracer.points.size() / 3, tracks = tracer.offsets.size();
    return std::tuple(to_numpy(std::move(tracer.points), {points, 3}),
                      to_numpy(std::move(tracer.offsets), {tracks}), tracer.label_share);
}

}  // namespace

NB_MODULE(surface_tracks, m)
{
    m.def("pack_chunk", &pack_chunk, nb::arg("chunk"), nb::arg("family"), nb::arg("first"),
          nb::arg("slabs"), nb::arg("row"), nb::arg("column"));
    m.def("slab_tracks", &slab_tracks, nb::arg("bits"), nb::arg("columns"), nb::arg("family"),
          nb::arg("offset"), nb::arg("downsample_factor"), nb::arg("dust_threshold"),
          nb::arg("max_area_threshold"), nb::arg("margin") = 2.0);
}
