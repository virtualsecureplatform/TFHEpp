#pragma once

#include <stdexcept>

#include "bfv-clpx.hpp"

namespace TFHEpp {

// Re-encode the low 'width' bits of a binary CLPX integer in CLPX.
// Each rotation supplies the packing weights and the next sign correction.
// The packing ring and the rotation must use the same lvl2 secret.
template <class HighToMid, class MidToLow, class Rotation, class Ring,
          unsigned Places = 24>
void CLPXRefresh(TRLWE<Ring>& out, const TRLWE<Ring>& value, std::size_t width,
                 const AnnihilateKey<Ring>& ahk, const EvalKey& ek)
{
    using High = typename HighToMid::domainP;
    using Mid = typename HighToMid::targetP;
    using Rot = typename Rotation::targetP;
    using Word = typename Ring::T;
    static_assert(std::is_same_v<Mid, typename MidToLow::domainP>);
    static_assert(
        std::is_same_v<typename MidToLow::targetP, typename Rotation::domainP>);
    static_assert(std::is_same_v<TRLWE<High>, TRLWE<Ring>>);
    static_assert(std::is_same_v<TRLWE<Rot>, TRLWE<Ring>>);
    static_assert(Ring::plain_modulus == 2 && Ring::n >= Places &&
                  Ring::n % 8 == 0);
    static_assert(Places == 24 || Places == 26);
    constexpr unsigned digits = std::numeric_limits<Word>::digits;
    constexpr unsigned extra = Places - 24;
    if (!width || width > Ring::n - Places + 1)
        throw std::invalid_argument("CLPX refresh window exceeds the ring");
    // Lane l covers j = Places-1-3*l-min(l,extra) down to its group end.
    static constexpr auto table = [] {
        Polynomial<Rot> tv{};
        for (unsigned k = 0; k < Ring::n; ++k) {
            const unsigned l = k % 8;
            tv[k] = Word(1) << (digits - Places - 2 + 3 * l +
                                std::min(l, Places - 24u));
        }
        return tv;
    }();
    std::vector<TLWE<Ring>> packed(width + Places - 1);
    std::array<TLWE<Rot>, 8> lanes;
    TLWE<High> raw;
    TLWE<Mid> mid;
    TLWE<typename Rotation::domainP> input;
    for (std::size_t i = 0; i < width; ++i) {
        SampleExtractIndex<High>(raw, value, i);
        // The final lane is +1/32 for zero and -1/32 for one.
        // Four times this phase subtracts the preceding signed Boolean.
        for (std::size_t k = 0; k < raw.size(); ++k)
            raw[k] = -(raw[k] << 1) + (i ? (lanes[7][k] << 2) : 0);
        if (!i) raw.back() += Word(1) << (digits - 3);
        IdentityKeySwitch<HighToMid>(mid, raw, ek.getiksk<HighToMid>());
        IdentityKeySwitch<MidToLow>(input, mid, ek.getiksk<MidToLow>());
        GateBootstrappingManyLUT<Rotation, 8>(lanes, input,
                                              ek.getbkfft<Rotation>(), table);
        for (unsigned l = 0; l < 8; ++l) {
            const auto j = Places - 1 - 3 * l - std::min(l, Places - 24u);
            for (unsigned r = 0; r < 3u + (l < extra); ++r) {
                auto& dst = packed[i + j - r];
                for (std::size_t k = 0; k < dst.size(); ++k)
                    dst[k] += lanes[l][k] << r;
                dst.back() -= table[l] << r;
            }
        }
    }
    TLWE2TRLWEPacking<Ring>(out, packed, ahk);
}

}  // namespace TFHEpp
