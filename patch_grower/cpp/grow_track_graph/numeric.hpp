// The numpy and scipy.ndimage primitives grow_track_graph.py uses. Sums are
// formed in the order the libraries form them, so results are bit-identical.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <utility>
#include <vector>

namespace vc::grow {

inline constexpr double kUnbounded = std::numeric_limits<double>::infinity();

// numpy.arange(start, stop, step) for positive steps.
struct Arange {
    double start, delta;
    int64_t size;
    Arange(double first, double stop, double step)
        : start(first), delta((first + step) - first),
          size(std::max<int64_t>(0, static_cast<int64_t>(std::ceil((stop - first) / step)))) {}
    double operator[](int64_t i) const
    {
        return i == 0 ? start : start + static_cast<double>(i) * delta;
    }
};

// numpy.percentile(sorted values, 100 * q), linear interpolation.
inline double quantile(const std::vector<double>& sorted, double q)
{
    const double at = static_cast<double>(sorted.size() - 1) * q, below = std::floor(at);
    const auto i = static_cast<size_t>(below);
    const double a = sorted[i], b = sorted[std::min(i + 1, sorted.size() - 1)], t = at - below;
    return t >= 0.5 ? b - (b - a) * (1 - t) : a + (b - a) * t;
}

// 2-D filters on images of doubles, border mode "reflect":
// d c b a | a b c d | d c b a.

struct Shape {
    int64_t rows = 0, columns = 0;
    size_t size() const { return static_cast<size_t>(rows * columns); }
};

inline int64_t reflect(int64_t i, int64_t n)
{
    const int64_t period = 2 * n;
    i %= period;
    if (i < 0)
        i += period;
    return i < n ? i : period - 1 - i;
}

// Two doubles: the vector register every 64-bit target has (SSE2, NEON).
typedef double Pair __attribute__((vector_size(16)));

// scipy's correlate1d with a symmetric kernel: values i in [begin, end) of
// left[0] * w[0] + (left[r] + right[r]) * w[r] + ... + (left[1] + right[1]) * w[1].
inline void correlate(const double* const* left, const double* const* right, const double* weights,
                      int64_t radius, int64_t begin, int64_t end, double* out)
{
    const auto load = [](const double* from) {
        Pair pair;
        std::memcpy(&pair, from, sizeof pair);
        return pair;
    };
    int64_t i = begin;
    for (; i + 8 <= end; i += 8, out += 8) {
        Pair sum[4];
        for (int k = 0; k < 4; ++k)
            sum[k] = load(left[0] + i + 2 * k) * weights[0];
        for (int64_t j = radius; j > 0; --j)
            for (int k = 0; k < 4; ++k)
                sum[k] += (load(left[j] + i + 2 * k) + load(right[j] + i + 2 * k)) * weights[j];
        std::memcpy(out, sum, sizeof sum);
    }
    for (; i < end; ++i) {
        double sum = left[0][i] * weights[0];
        for (int64_t j = radius; j > 0; --j)
            sum += (left[j][i] + right[j][i]) * weights[j];
        *out++ = sum;
    }
}

// gaussian_filter with the kernel weights[distance], on images that hold
// `channels` values per cell.
class GaussianFilter {
public:
    explicit GaussianFilter(std::vector<double> weights)
        : weights_(std::move(weights)), radius_(static_cast<int64_t>(weights_.size()) - 1),
          left_(weights_.size()), right_(weights_.size()) {}

    void apply(const double* in, double* out, Shape shape, int64_t channels)
    {
        for (int64_t row = 0; row < shape.rows; ++row) {
            down(in, shape, channels, row, 0, shape.columns);
            along(0, shape.columns, out + row * shape.columns * channels);
        }
    }

    // The pass down the columns for one row, as far as the pass along the row
    // needs it for the cells [begin, end).
    void down(const double* in, Shape shape, int64_t channels, int64_t row, int64_t begin, int64_t end)
    {
        channels_ = channels;
        line_.resize(static_cast<size_t>((shape.columns + 2 * radius_) * channels));
        double* line = line_.data() + radius_ * channels;
        const int64_t stride = shape.columns * channels;
        for (int64_t j = 0; j <= radius_; ++j) {
            left_[static_cast<size_t>(j)] = in + stride * reflect(row - j, shape.rows);
            right_[static_cast<size_t>(j)] = in + stride * reflect(row + j, shape.rows);
        }
        const int64_t from = std::max<int64_t>(0, begin - radius_), to = std::min(shape.columns, end + radius_);
        correlate(left_.data(), right_.data(), weights_.data(), radius_, from * channels, to * channels,
                  line + from * channels);
        const auto mirror = [&](int64_t c) {
            std::copy_n(line + reflect(c, shape.columns) * channels, channels, line + c * channels);
        };
        for (int64_t c = begin - radius_; c < 0; ++c)
            mirror(c);
        for (int64_t c = shape.columns; c < end + radius_; ++c)
            mirror(c);
        for (int64_t j = 0; j <= radius_; ++j) {
            left_[static_cast<size_t>(j)] = line - j * channels;
            right_[static_cast<size_t>(j)] = line + j * channels;
        }
    }

    // The pass along the row that `down` prepared, for the cells [begin, end).
    void along(int64_t begin, int64_t end, double* out) const
    {
        correlate(left_.data(), right_.data(), weights_.data(), radius_, begin * channels_, end * channels_, out);
    }

private:
    std::vector<double> weights_, line_;
    int64_t radius_, channels_ = 1;
    std::vector<const double*> left_, right_;  // the inputs at distance j to both sides
};

// uniform_filter(size=3): a running sum along each axis.
inline void uniform_filter3(double* image, Shape shape)
{
    const int64_t rows = shape.rows, columns = shape.columns;
    std::vector<double> previous(image, image + columns), sum(static_cast<size_t>(columns)), leaving = previous;
    auto at = [&](int64_t row) { return image + columns * std::min(row, rows - 1); };
    // Down the columns: `leaving` is the unfiltered row that drops out next.
    for (int64_t c = 0; c < columns; ++c)
        sum[c] = 0.0 + previous[c] + previous[c] + at(1)[c];
    std::vector<double> current(static_cast<size_t>(columns));
    for (int64_t row = 0; row < rows; ++row) {
        double* line = image + columns * row;
        std::copy_n(line, columns, current.data());
        if (row > 0) {
            const double* entering = row + 1 < rows ? at(row + 1) : current.data();
            for (int64_t c = 0; c < columns; ++c)
                sum[c] += entering[c] - leaving[c];
            leaving = previous;
        }
        for (int64_t c = 0; c < columns; ++c)
            line[c] = sum[c] / 3.0;
        previous = current;
    }
    // Along the rows.
    for (int64_t row = 0; row < rows; ++row) {
        double* line = image + columns * row;
        double before = line[0], here = line[0];
        double running = 0.0 + line[0] + line[0] + line[std::min<int64_t>(1, columns - 1)];
        for (int64_t c = 0; c < columns; ++c) {
            const double unfiltered = line[c];
            if (c > 0) {
                running += line[std::min(c + 1, columns - 1)] - before;
                before = here;
            }
            here = unfiltered;
            line[c] = running / 3.0;
        }
    }
}

}  // namespace vc::grow
