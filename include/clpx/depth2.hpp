#pragma once

#include <stdexcept>

#include "bfv-clpx.hpp"
#include "params/SS2CLPX.hpp"

#ifdef TFHEPP_HAS_CLPX_PARAMS
namespace TFHEpp {

namespace detail {
template <class Rotation>
inline void convertCLPXDepth2(
    TRLWE<CLPXDepth2lvl2param>& result,
    const std::vector<TLWE<lvl1param>>& input,
    const AnnihilateKey<CLPXDepth2lvl2param>& ahk,
    const KeySwitchingKey<lvl1hparam>& ik,
    const BootstrappingKeyFFT<Rotation>& bk)
{
    using Ring = CLPXDepth2lvl2param;
    using R = typename Rotation::targetP;
    constexpr std::array<unsigned, 8> last{3, 7, 11, 15, 19, 23, 27, 30};
    static_assert(R::n % last.size() == 0);
    if (input.empty() || input.size() > Ring::n - last.back())
        throw std::invalid_argument(
            "Expected CLPX bits fitting the 31-place window");

    // Lane ending at j returns +/-2^(-j-3). Adding the public offset
    // and shifting by j-k gives the unsigned bit times 2^(-k-2).
    static constexpr auto table = [last] {
        Polynomial<R> lut{};
        for (std::size_t j = 0; j < R::n; ++j)
            lut[j] = typename R::T{1} << (61 - last[j % last.size()]);
        return lut;
    }();
    std::vector<TLWE<Ring>> coefficients(input.size() + last.back());
    for (std::size_t i = 0; i < input.size(); ++i) {
        TLWE<lvlhalfparam> switched;
        IdentityKeySwitch<lvl1hparam>(switched, input[i], ik);
        std::array<TLWE<R>, last.size()> lanes;
        GateBootstrappingManyLUT<Rotation, last.size()>(lanes, switched, bk,
                                                        table);
        unsigned start = 0;
        for (std::size_t l = 0; l < last.size(); ++l) {
            lanes[l].back() += table[l];
            for (unsigned j = start; j <= last[l]; ++j) {
                auto& dst = coefficients[i + j];
                for (std::size_t k = 0; k < dst.size(); ++k)
                    dst[k] -= lanes[l][k] << (last[l] - j);
            }
            start = last[l] + 1;
        }
    }
    TLWE2TRLWEPacking<Ring>(result, coefficients, ahk);
}

}  // namespace detail

// Ordinary little-endian +/-1/8 Boolean ciphertexts. One eight-output
// rotation per bit covers seven four-place groups and one three-place group.
// The large rotation key is separate so existing EvalKey archives stay valid.
inline void TLWES2CLPXDepth2(
    TRLWE<CLPXDepth2lvl2param>& result,
    const std::vector<TLWE<lvl1param>>& input,
    const AnnihilateKey<CLPXDepth2lvl2param>& ahk,
    const KeySwitchingKey<lvl1hparam>& ik,
    const BootstrappingKeyFFT<CLPXDepth2lvlh2param>& bk)
{
    detail::convertCLPXDepth2<CLPXDepth2lvlh2param>(result, input, ahk, ik, bk);
}

}  // namespace TFHEpp
#endif
