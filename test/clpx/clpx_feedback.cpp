#include <tfhe++.hpp>
#include <clpx/prefix.hpp>
#include <cmath>
#include <iostream>

#ifdef TFHEPP_HAS_CLPX_PARAMS
using namespace TFHEpp;
using P = lvl2param;
using Bits = std::vector<TLWE<lvl1param>>;

int main()
{
    SecretKey sk;
    EvalKey ek;
    ek.emplaceiksk<lvl21param>(sk);
    ek.emplaceiksk<lvl1hparam>(sk);
    ek.emplacebkfft<lvlh1param>(sk);
    const auto high = sk.key.getIndependent<P>();
    const auto low = sk.key.getIndependent<lvl1param>();
    TRLWE<P> ct{};
    Bits bits;
    auto convert = [&] {
        CLPXPrefixTwoBitFeedbackToTLWES<lvl21param, lvl1hparam, lvlh1param>(bits, ct, ek);
    };
    convert();
    bits.resize(P::n + 1);
    try {
        convert();
        return 2;
    }
    catch (const std::invalid_argument &) {}

    // Inject +/-5/64 before encryption. After doubling, the perturbation
    // exceeds 1/8 but remains 1/32 inside the two-bit decision margin.
    for (uint64_t value : {0u, 0xffffu, 0x96c3u}) {
        for (int direction : {-1, 1}) {
            Polynomial<P> phase{};
            for (int i = 0; i < 16; ++i)
                phase[i] = -(value << (62-i)) + (uint64_t(i%2) << 63)
                           + uint64_t(direction*5) * (uint64_t(1) << 58);
            trlweSymEncrypt<P>(ct, phase, high);
            for (int width : {1, 2, 16}) {
                bits.resize(width);
                convert();
                for (int i = 0; i < width; ++i) {
                    const bool bit = (value >> i) & 1;
                    if (tlweSymDecrypt<lvl1param>(bits[i], low) != bit) return 3;
                    const auto actual = tlweSymPhase<lvl1param>(bits[i], low);
                    const auto delta = std::remainder(
                        std::ldexp(static_cast<double>(actual), -32)
                        - (bit ? .125 : -.125), 1.);
                    if (std::abs(delta) >= 1./32) return 4;
                }
            }
            std::cout << "value=" << value << " offset=" << direction*5 << "/64\n";
        }
    }
    std::cout << "Passed\n";
}
#else
int main() {}
#endif
