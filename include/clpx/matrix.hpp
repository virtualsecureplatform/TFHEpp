#pragma once

#include <span>
#include <stdexcept>
#include <vector>

#include "bfv/bfv++.hpp"
#include "bfv-clpx.hpp"

namespace TFHEpp {

// Row-major A (rows x inner) and B (inner x cols), already packed under
// the same CLPX key. The result stays in CLPX. Budget width and noise
// for a sum of inner products at each position before switching back.
template <class P>
std::vector<TRLWE<P>> CLPXMatrixMultiply(
    std::span<const TRLWE<P>> a, std::span<const TRLWE<P>> b,
    std::size_t rows, std::size_t inner, std::size_t cols,
    const relinKeyFFT<P> &key)
{
    std::vector<TRLWE<P>> result;
    if (!rows || !cols || !inner ||
        a.size() / inner != rows || a.size() % inner ||
        b.size() / inner != cols || b.size() % inner ||
        rows > result.max_size() / cols)
        throw std::invalid_argument("Inconsistent CLPX matrix dimensions");
    result.resize(rows * cols);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            CLPXProductAccumulator<P> sum;
            for (std::size_t k = 0; k < inner; ++k)
                sum.add_product(a[i * inner + k], b[k * cols + j]);
            sum.relinearize(result[i * cols + j], key);
        }
    }
    return result;
}

}  // namespace TFHEpp
