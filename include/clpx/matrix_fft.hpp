#pragma once

#include "matrix.hpp"

namespace TFHEpp {

// Cache the two transforms of each operand. Recombine signed products
// before torus conversion, so no intermediate needs a signed decoder.
// Budget numerical error for the accumulated spectra as well as CLPX noise.
template <class P, bool Strassen = true>
std::vector<TRLWE<P>> CLPXSquareMatrixFFT(
    std::span<const TRLWE<P>> a, std::span<const TRLWE<P>> b,
    std::size_t n, const relinKeyFFT<P> &key)
{
    static_assert(P::k == 1 && std::is_same_v<typename P::T, uint64_t>);
    if (!n || (Strassen && n % 2) || a.size() / n != n || a.size() % n ||
        b.size() != a.size())
        throw std::invalid_argument("Invalid CLPX square matrix dimensions");
    using Pair = TRLWEInFD<P>;
    using Triple = std::array<PolynomialInFD<P>, 3>;
    std::vector<Pair> x(a.size()), y(b.size());
    for (std::size_t i = 0; i < a.size(); ++i)
        for (int j = 0; j < 2; ++j) {
            TwistIFFT<P>(x[i][j], a[i][j]);
            TwistIFFT<P>(y[i][j], b[i][j]);
        }
    std::vector<TRLWE<P>> result(a.size());
    auto mac = [](Triple &t, const Pair &l, const Pair &r) {
        FMAInFD<P::n>(t[0], l[0], r[1]);
        FMAInFD<P::n>(t[0], l[1], r[0]);
        FMAInFD<P::n>(t[1], l[1], r[1]);
        FMAInFD<P::n>(t[2], l[0], r[0]);
    };
    auto finish = [&](std::size_t index, const Triple &t) {
        TRLWE3<P> scaled;
        for (int j = 0; j < 3; ++j)
            TwistFFTrescaleCLPX<P>(scaled[j], t[j]);
        Relinearization<P>(result[index], scaled, key);
    };
    constexpr int blocks = Strassen ? 2 : 1;
    const auto h = n / blocks;
    for (std::size_t i = 0; i < h; ++i)
        for (std::size_t j = 0; j < h; ++j) {
            if constexpr (!Strassen) {
                Triple t{};
                for (std::size_t k = 0; k < n; ++k)
                    mac(t, x[i*n+k], y[k*n+j]);
                finish(i*n+j, t);
            }
            else {
                // Signed one-based quadrant indices in row-major order.
                // Each row gives the two operands and destinations of M1..M7.
                struct Step { int a1, a2, b1, b2, c1, c2; };
                constexpr Step steps[] = {
                    {1, 4, 1, 4, 1, 4}, {3, 4, 1, 0, 3, -4},
                    {1, 0, 2, -4, 2, 4}, {4, 0, 3, -1, 1, 3},
                    {1, 2, 4, 0, -1, 2}, {3, -1, 1, 2, 4, 0},
                    {2, -4, 3, 4, 1, 0}};
                const std::size_t offset[] = {0, h, n*h, n*h+h};
                auto operand = [&](Pair &buf, const Pair *base, int p, int q)
                    -> const Pair & {
                    const auto &u = base[offset[p-1]];
                    if (!q) return u;
                    const auto &v = base[offset[std::abs(q)-1]];
                    for (int c = 0; c < 2; ++c)
                        for (std::size_t f = 0; f < P::n; ++f)
                            buf[c][f] = u[c][f] + (q > 0 ? v[c][f] : -v[c][f]);
                    return buf;
                };
                std::array<Triple, 4> sums{};
                for (auto s : steps) {
                    Triple t{};
                    Pair l, r;
                    for (std::size_t k = 0; k < h; ++k)
                        mac(t, operand(l, &x[i*n+k], s.a1, s.a2),
                               operand(r, &y[k*n+j], s.b1, s.b2));
                    for (int dest : {s.c1, s.c2}) {
                        if (!dest) continue;
                        auto &out = sums[std::abs(dest)-1];
                        for (int c = 0; c < 3; ++c)
                            for (std::size_t f = 0; f < P::n; ++f)
                                out[c][f] += dest > 0 ? t[c][f] : -t[c][f];
                    }
                }
                for (int c = 0; c < 4; ++c)
                    finish(i*n+j+offset[c], sums[c]);
            }
        }
    return result;
}

}  // namespace TFHEpp
