#pragma once

#if defined(TFHEPP_ENABLE_CLPX_RADIX4) && TFHEPP_ENABLE_CLPX_RADIX4

#include <stdexcept>
#include "bfv-clpx.hpp"

namespace TFHEpp {

// Little-endian pairs with signed amplitudes 1/16 (low) and 1/8 (high).
// This is a distinct input format. Ordinary +/-1/8 low bits do not work.
template <class Switch, class Rotation>
auto CLPXRadix4Lanes(const TLWE<typename Switch::domainP> &low,
                     const TLWE<typename Switch::domainP> &high,
                     const EvalKey &ek)
{
    using In = typename Switch::domainP;
    using Out = typename Rotation::targetP;
    using Word = typename Out::T;
    static_assert(std::is_same_v<typename Switch::targetP, typename Rotation::domainP>);
    static_assert(Out::n % 16 == 0);
    constexpr int bits = std::numeric_limits<Word>::digits;
    static_assert(bits >= 27);
    // After adding 1/4 the four centers are (2d+1)/16 for d=0..3.
    TLWE<In> pair;
    for (std::size_t k = 0; k < pair.size(); ++k) pair[k] = low[k] + high[k];
    pair.back() += typename In::T(1) << (std::numeric_limits<typename In::T>::digits-2);
    TLWE<typename Switch::targetP> input;
    IdentityKeySwitch<Switch>(input, pair, ek.getiksk<Switch>());
    static constexpr auto table = [] {
        Polynomial<Out> tv{};
        for (std::size_t j = 0; j < Out::n; ++j)
            tv[j] = Word(4*j/Out::n) << (bits-25+6*(j%4));
        return tv;
    }();
    std::array<TLWE<Out>, 4> out;
    GateBootstrappingManyLUT<Rotation, 4>(out, input, ek.getbkfft<Rotation>(), table);
    return out;
}

// Encode M(X) = sum_i d_i X^(2i) with a 24-place truncated CLPX scale.
// M(2) is the intended integer although the coefficients may exceed one.
template <class Switch, class Rotation, class Ring>
void TLWESRadix4ToCLPX(TRLWE<Ring> &result,
                       const std::vector<TLWE<typename Switch::domainP>> &input,
                       const AnnihilateKey<Ring> &ahk, const EvalKey &ek)
{
    static_assert(Ring::plain_modulus == 2);
    static_assert(std::is_same_v<TLWE<Ring>, TLWE<typename Rotation::targetP>>);
    if (input.empty() || input.size()%2 || input.size() > Ring::n-22)
        throw std::invalid_argument("Expected complete CLPX pairs fitting the ring");
    std::vector<TLWE<Ring>> coefficients(input.size()+22);
    for (std::size_t i = 0; i < input.size(); i += 2) {
        const auto lanes = CLPXRadix4Lanes<Switch, Rotation>(input[i], input[i+1], ek);
        for (int l = 0; l < 4; ++l)
            for (int shift = 0; shift < 6; ++shift) {
                auto &dst = coefficients[i+23-6*l-shift];
                for (std::size_t k = 0; k < dst.size(); ++k)
                    dst[k] -= lanes[l][k] << shift;
            }
    }
    TLWE2TRLWEPacking<Ring>(result, coefficients, ahk);
}

}  // namespace TFHEpp

#endif  // TFHEPP_ENABLE_CLPX_RADIX4
