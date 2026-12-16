#pragma once

#include <memory>

#include "depth2.hpp"
#include "tfhe/evalkeygens.hpp"

#ifdef TFHEPP_HAS_CLPX_PARAMS
namespace TFHEpp {
namespace detail {

// Keep the nine five-bit mask digits and both 32-bit key limbs unchanged.
// Only the primary body decomposition and its gadget weights differ.
struct CLPXBody40Ring : CLPXDepth2BRlvl2param {
    static constexpr std::array<unsigned, l> widths{5, 5, 5, 5, 4, 4, 4, 4, 4};
};

struct CLPXBody40Rotation : CLPXDepth2lvlh2param {
    using targetP = CLPXBody40Ring;
};

}  // namespace detail

template <>
inline constexpr bool
    bootstraps_to_independent_chain_v<detail::CLPXBody40Rotation> = true;

template <>
constexpr auto hgen<detail::CLPXBody40Ring, false>()
{
    using R = detail::CLPXBody40Ring;
    std::array<R::T, R::l> weights{};
    unsigned shift = std::numeric_limits<R::T>::digits;
    for (unsigned i = 0; i < R::l; ++i) {
        shift -= R::widths[i];
        weights[i] = R::T{1} << shift;
    }
    return weights;
}

template <>
inline void Decomposition<detail::CLPXBody40Ring>(
    DecomposedPolynomial<detail::CLPXBody40Ring>& digits,
    const Polynomial<detail::CLPXBody40Ring>& x)
{
    using R = detail::CLPXBody40Ring;
    constexpr auto weights = hgen<R, false>();
    static_assert(weights.back() == (R::T{1} << 24));
    // Center each field and round once at the least significant weight.
    constexpr auto offset = [weights] {
        R::T value = weights.back() / 2;
        for (unsigned i = 0; i < R::l; ++i)
            value += weights[i] << (R::widths[i] - 1);
        return value;
    }();
    unsigned shift = std::numeric_limits<R::T>::digits;
    for (unsigned i = 0; i < R::l; ++i) {
        shift -= R::widths[i];
        const R::T base = R::T{1} << R::widths[i];
        for (unsigned j = 0; j < R::n; ++j)
            digits[i][j] = (((x[j] + offset) >> shift) & (base - 1)) - base / 2;
    }
}

// The raw FFT array has the same type as the uniform key despite the
// different weights. Keep it private to prevent accidental interchange.
class CLPXDepth2Body40Key {
    using Rotation = detail::CLPXBody40Rotation;
    using KeyArray = BootstrappingKeyFFT<Rotation>;
    std::unique_ptr<KeyArray> key;

public:
    explicit CLPXDepth2Body40Key(const SecretKey& sk)
        : key(std::make_unique_for_overwrite<KeyArray>())
    {
        bkfftgen<Rotation>(*key, sk);
    }

    friend void TLWES2CLPXDepth2Body40(
        TRLWE<CLPXDepth2lvl2param>&, const std::vector<TLWE<lvl1param>>&,
        const AnnihilateKey<CLPXDepth2lvl2param>&,
        const KeySwitchingKey<lvl1hparam>&, const CLPXDepth2Body40Key&);
};

inline void TLWES2CLPXDepth2Body40(
    TRLWE<CLPXDepth2lvl2param>& result,
    const std::vector<TLWE<lvl1param>>& input,
    const AnnihilateKey<CLPXDepth2lvl2param>& ahk,
    const KeySwitchingKey<lvl1hparam>& ik, const CLPXDepth2Body40Key& bk)
{
    detail::convertCLPXDepth2<detail::CLPXBody40Rotation>(
        result, input, ahk, ik, *bk.key);
}

}  // namespace TFHEpp
#endif
