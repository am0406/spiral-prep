// scipy.sparse.linalg.lsqr for the systems of refine_uv, ported from scipy so
// that it takes the same steps and stops at the same iteration.
//
// LSQR stops at a tolerance of 1e-6, so its result depends on the rounding of
// its vector norms. numpy takes those from its BLAS; the two norms per
// iteration are therefore asked of numpy itself, which keeps the refined UV
// identical to the Python version on every machine.
//
// The original Fortran code was written by C. C. Paige and M. A. Saunders as
// described in "LSQR: An algorithm for sparse linear equations and sparse
// least squares", TOMS 8(1), 43-71 (1982), translated to Python by Jeffery
// Kline with contributions by Mridul Aanjaneya and Bob Myhill, and adapted for
// SciPy by Stefan van der Walt. It is licensed under the following BSD license:
//
// Copyright (c) 2006, Systems Optimization Laboratory
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//
//     * Redistributions in binary form must reproduce the above
//       copyright notice, this list of conditions and the following
//       disclaimer in the documentation and/or other materials provided
//       with the distribution.
//
//     * Neither the name of Stanford University nor the names of its
//       contributors may be used to endorse or promote products derived
//       from this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
// "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
// LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
// A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
// OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
// SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
// LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
// DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
// THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
// OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <vector>

namespace vc::grow {

// A work vector in numpy-owned memory with numpy's own dot product.
struct NumpyVector {
    double* data;
    size_t size;
    std::function<double()> dot;
    double norm() const { return std::sqrt(dot()); }
};

// One least-squares row weight * (x[plus] - x[minus]) = weight * target.
struct Difference { int32_t plus, minus; double weight, target; };

// lsqr(A, b) with scipy's defaults, for A = the rows above followed by
// stay_weight * identity.
class DifferenceLsqr {
public:
    DifferenceLsqr(const std::vector<Difference>& rows, double stay, const NumpyVector& u,
                   const NumpyVector& v)
        : rows_(rows), stay_(stay), u_(u), v_(v) {}

    // u holds b on entry.
    std::vector<double> solve()
    {
        constexpr double eps = std::numeric_limits<double>::epsilon();
        constexpr double atol = 1e-6, btol = 1e-6, ctol = 1 / 1e8;
        const size_t m = u_.size, n = v_.size;
        std::vector<double> x(n, 0.0), w(n), product(std::max(m, n));
        const double bnorm = u_.norm();
        double beta = bnorm, alfa = 0.0;
        std::fill_n(v_.data, n, 0.0);
        if (beta > 0) {
            scale(u_, 1 / beta);
            rmatvec(v_.data);
            alfa = v_.norm();
        }
        if (alfa > 0)
            scale(v_, 1 / alfa);
        std::copy_n(v_.data, n, w.data());
        double rhobar = alfa, phibar = beta;
        if (alfa * beta == 0)
            return x;
        double anorm = 0, ddnorm = 0, xxnorm = 0, z = 0, cs2 = -1, sn2 = 0;
        for (size_t iteration = 1; iteration <= 2 * n; ++iteration) {
            matvec(product.data());
            for (size_t i = 0; i < m; ++i)
                u_.data[i] = product[i] - alfa * u_.data[i];
            beta = u_.norm();
            if (beta > 0) {
                scale(u_, 1 / beta);
                anorm = std::sqrt(anorm * anorm + alfa * alfa + beta * beta);
                rmatvec(product.data());
                for (size_t i = 0; i < n; ++i)
                    v_.data[i] = product[i] - beta * v_.data[i];
                alfa = v_.norm();
                if (alfa > 0)
                    scale(v_, 1 / alfa);
            }
            double cs, sn, rho;
            sym_ortho(rhobar, beta, cs, sn, rho);
            const double theta = sn * alfa, phi = cs * phibar;
            rhobar = -cs * alfa;
            phibar = sn * phibar;
            const double tau = sn * phi, t1 = phi / rho, t2 = -theta / rho, t3 = 1 / rho;
            // ddnorm only feeds the limit on the condition number, which the
            // stay rows keep far away: a plain sum will do.
            for (size_t i = 0; i < n; ++i) {
                ddnorm += t3 * w[i] * (t3 * w[i]);
                x[i] += t1 * w[i];
                w[i] = v_.data[i] + t2 * w[i];
            }
            const double delta = sn2 * rho, gambar = -cs2 * rho, rhs = phi - delta * z;
            const double zbar = rhs / gambar, xnorm = std::sqrt(xxnorm + zbar * zbar);
            const double gamma = std::sqrt(gambar * gambar + theta * theta);
            cs2 = gambar / gamma;
            sn2 = theta / gamma;
            z = rhs / gamma;
            xxnorm += z * z;
            const double acond = anorm * std::sqrt(ddnorm), rnorm = std::sqrt(phibar * phibar);
            const double arnorm = alfa * std::abs(tau);
            const double test1 = rnorm / bnorm, test2 = arnorm / (anorm * rnorm + eps);
            const double test3 = 1 / (acond + eps), t4 = test1 / (1 + anorm * xnorm / bnorm);
            const double rtol = btol + atol * anorm * xnorm / bnorm;
            if (1 + test3 <= 1 || 1 + test2 <= 1 || 1 + t4 <= 1 || test3 <= ctol || test2 <= atol
                || test1 <= rtol)
                break;
        }
        return x;
    }

private:
    static void scale(const NumpyVector& vector, double factor)
    {
        for (size_t i = 0; i < vector.size; ++i)
            vector.data[i] = factor * vector.data[i];
    }
    static double sign(double value) { return value > 0 ? 1.0 : value < 0 ? -1.0 : 0.0; }
    static void sym_ortho(double a, double b, double& c, double& s, double& r)
    {
        if (b == 0) {
            c = sign(a), s = 0, r = std::abs(a);
        } else if (a == 0) {
            c = 0, s = sign(b), r = std::abs(b);
        } else if (std::abs(b) > std::abs(a)) {
            const double tau = a / b;
            s = sign(b) / std::sqrt(1 + tau * tau), c = s * tau, r = b / s;
        } else {
            const double tau = b / a;
            c = sign(a) / std::sqrt(1 + tau * tau), s = c * tau, r = a / c;
        }
    }
    void matvec(double* out) const
    {
        for (size_t i = 0; i < rows_.size(); ++i)
            out[i] = rows_[i].weight * v_.data[rows_[i].plus] + -rows_[i].weight * v_.data[rows_[i].minus];
        for (size_t i = 0; i < v_.size; ++i)
            out[rows_.size() + i] = stay_ * v_.data[i];
    }
    void rmatvec(double* out) const
    {
        std::fill_n(out, v_.size, 0.0);
        for (size_t i = 0; i < rows_.size(); ++i) {
            out[rows_[i].plus] += rows_[i].weight * u_.data[i];
            out[rows_[i].minus] += -rows_[i].weight * u_.data[i];
        }
        for (size_t i = 0; i < v_.size; ++i)
            out[i] += stay_ * u_.data[rows_.size() + i];
    }

    const std::vector<Difference>& rows_;
    double stay_;
    const NumpyVector &u_, &v_;
};

}  // namespace vc::grow
