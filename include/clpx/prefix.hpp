#pragma once

#include <stdexcept>
#include "bfv-clpx.hpp"

namespace TFHEpp {

namespace detail {

template <unsigned Depth, class HighToMid, class MidToLow, class Bootstrap>
void clpxPrefixFeedback(
    std::vector<TLWE<typename Bootstrap::targetP>> &bits,
    const TRLWE<typename HighToMid::domainP> &value, const EvalKey &ek)
{
    using High = typename HighToMid::domainP;
    using Mid = typename Bootstrap::targetP;
    using Word = typename Mid::T;
    static_assert(std::is_same_v<Mid, typename HighToMid::targetP>);
    static_assert(std::is_same_v<Mid, typename MidToLow::domainP>);
    static_assert(std::is_same_v<typename MidToLow::targetP, typename Bootstrap::domainP>);
    static_assert(Depth == 1 || Depth == 2);
    static_assert(Mid::μ == Word(1) << (std::numeric_limits<Word>::digits - 3));
    constexpr Word amplitude = Word(Mid::μ) >> (Depth - 1);
    if (bits.size() > High::n)
        throw std::invalid_argument("CLPX prefix exceeds ring dimension");
    if (bits.empty()) return;
    Polynomial<Mid> sign;
    sign.fill(Word(0) - amplitude);
    TLWE<High> coefficient;
    TLWE<Mid> centered;
    TLWE<typename Bootstrap::domainP> input;
    for (std::size_t i = 0; i < bits.size(); ++i) {
        SampleExtractIndex<High>(coefficient, value, i);
        for (auto &v : coefficient) v = -(v << 1);
        IdentityKeySwitch<HighToMid>(centered, coefficient, ek.getiksk<HighToMid>());
        // A missing lower bit is a public zero (negative amplitude).
        for (unsigned lag = 1; lag <= Depth; ++lag) {
            const unsigned shift = Depth - lag;
            if (i < lag)
                centered.back() += amplitude << shift;
            else
                for (std::size_t j = 0; j < centered.size(); ++j)
                    centered[j] -= bits[i-lag][j] << shift;
        }
        IdentityKeySwitch<MidToLow>(input, centered, ek.getiksk<MidToLow>());
        GateBootstrappingTLWE2TLWEFFT<Bootstrap>(
            bits[i], input, ek.getbkfft<Bootstrap>(), sign);
    }
    // Keep unscaled feedback until the final sign decision.
    if constexpr (Depth == 2)
        for (auto &bit : bits)
            for (auto &word : bit) word <<= 1;
}

}  // namespace detail

// Return little-endian TFHE bits for a CLPX phase encoding
// -S/2^(i+2) modulo 1/2 at coefficient i. The sign decision has
// radius 1/8 after centering, including twice the CLPX phase error.
template <class HighToMid, class MidToLow, class Bootstrap>
void CLPXPrefixToTLWES(
    std::vector<TLWE<typename Bootstrap::targetP>> &bits,
    const TRLWE<typename HighToMid::domainP> &value, const EvalKey &ek)
{
    detail::clpxPrefixFeedback<1, HighToMid, MidToLow, Bootstrap>(bits, value, ek);
}

// Center on two preceding bits at internal amplitude 1/16. The decision
// radius is 3/16. Restoring +/-1/8 doubles the fresh output error.
template <class HighToMid, class MidToLow, class Bootstrap>
void CLPXPrefixTwoBitFeedbackToTLWES(
    std::vector<TLWE<typename Bootstrap::targetP>> &bits,
    const TRLWE<typename HighToMid::domainP> &value, const EvalKey &ek)
{
    detail::clpxPrefixFeedback<2, HighToMid, MidToLow, Bootstrap>(bits, value, ek);
}

}  // namespace TFHEpp
