#pragma once

#include <cstdint>
#include <limits>

#include "../../params.hpp"

// The CLPX scheme-switching parameters require the modular-Gaussian lvl2param
// layout provided by the default 128-bit and block-binary parameter families.
#ifdef TFHEPP_HAS_CLPX_PARAMS

namespace TFHEpp {

// Parameters for the TFHE-to-CLPX scheme-switching setting of Nagai et al.
// The CLPX radix/base is fixed to 2.  Three base-2^13 decomposition levels
// reduce the row count relative to four base-2^9 levels, reducing
// the cost and size of the scheme-switch bootstrapping key by one quarter.
struct SS2CLPXlvl2param : lvl2param {
    static constexpr std::uint32_t l = 3;
    static constexpr std::uint32_t lₐ = l;
    static constexpr std::uint32_t Bgbit = 13;
    static constexpr std::uint32_t Bgₐbit = Bgbit;
    static constexpr std::uint32_t Bg = 1 << Bgbit;
    static constexpr std::uint32_t Bgₐ = 1 << Bgₐbit;
    static constexpr std::uint32_t plain_modulus = 2;
    static constexpr double Δ =
        static_cast<double>(static_cast<T>(1)
                            << (std::numeric_limits<T>::digits - 1));
};

struct SS2CLPXlvl02param {
    using domainP = lvl0param;
    using targetP = SS2CLPXlvl2param;
#ifdef USE_KEY_BUNDLE
    static constexpr std::uint32_t Addends = 2;
#else
    static constexpr std::uint32_t Addends = 1;
#endif
};

struct SS2CLPXlvlh2param {
    using domainP = lvlhalfparam;
    using targetP = SS2CLPXlvl2param;
#ifdef USE_KEY_BUNDLE
    static constexpr std::uint32_t Addends = 2;
#else
    static constexpr std::uint32_t Addends = 1;
#endif
};

// Reverse and shared-key lvl2 PBS output parameters.  The ring, secret
// distribution, fresh noise, and number of gadget rows are unchanged from
// lvl2param.  Bgbit=10 balances gadget and decomposition noise for the
// basebit=4 HomDecomp path.
struct CLPX2TFHElvl2param : lvl2param {
    static constexpr std::uint32_t l = 4;
    static constexpr std::uint32_t lₐ = l;
    static constexpr std::uint32_t Bgbit = 10;
    static constexpr std::uint32_t Bgₐbit = Bgbit;
    static constexpr std::uint32_t Bg = 1 << Bgbit;
    static constexpr std::uint32_t Bgₐ = 1 << Bgₐbit;
};

struct CLPX2TFHElvlh2param {
    using domainP = lvlhalfparam;
    using targetP = CLPX2TFHElvl2param;
#ifdef USE_KEY_BUNDLE
    static constexpr std::uint32_t Addends = 2;
#else
    static constexpr std::uint32_t Addends = 1;
#endif
};

// Separate packing and relinearization parameters for unrefreshed depth two.
struct CLPXDepth2lvl2param : SS2CLPXlvl2param {
    static constexpr std::uint32_t l = 8, lₐ = l;
    static constexpr std::uint32_t Bgbit = 6, Bgₐbit = Bgbit;
    static constexpr std::uint32_t Bg = 1u << Bgbit, Bgₐ = Bg;
};

// Only the blind rotation splits each key row into two signed limbs.
struct CLPXDepth2BRlvl2param : lvl2param {
    static constexpr std::uint32_t l = 9, lₐ = l;
    static constexpr std::uint32_t Bgbit = 5, Bgₐbit = Bgbit;
    static constexpr std::uint32_t Bg = 1u << Bgbit, Bgₐ = Bg;
    static constexpr std::uint32_t l̅ = 2, l̅ₐ = l̅;
    static constexpr std::uint32_t B̅gbit = 32, B̅gₐbit = B̅gbit;
    static constexpr bool round_dd = true;
};

struct CLPXDepth2lvlh2param : CLPX2TFHElvlh2param {
    using targetP = CLPXDepth2BRlvl2param;
};

struct SS2CLPXlvl22param {
    static constexpr std::uint32_t t = lvl22param::t;
    static constexpr std::uint32_t basebit = lvl22param::basebit;
    static constexpr ErrorDistribution errordist = lvl22param::errordist;
    static const inline double α = SS2CLPXlvl2param::α;
    using domainP = SS2CLPXlvl2param;
    using targetP = SS2CLPXlvl2param;
};

}  // namespace TFHEpp

#endif  // TFHEPP_HAS_CLPX_PARAMS
