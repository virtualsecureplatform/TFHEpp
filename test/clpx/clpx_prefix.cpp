#include <tfhe++.hpp>
#include <clpx/prefix.hpp>
#include <chrono>
#include <iostream>
#include <random>
#include <string>

#ifdef TFHEPP_HAS_CLPX_PARAMS
using namespace TFHEpp;
using P = SS2CLPXlvl2param;
using BK = CLPX2TFHElvlh2param;
using Bits = std::vector<TLWE<lvl1param>>;
using Clock = std::chrono::steady_clock;

int main(int argc, char **argv)
{
    const bool compare = argc == 2 && std::string(argv[1]) == "compare";
    if (argc > 1 && !compare) return 2;
    SecretKey sk;
    EvalKey ek;
    ek.emplaceiksk<lvl1hparam>(sk);
    ek.emplaceiksk<lvl21param>(sk);
    if (compare) ek.emplaceiksk<lvl2hparam>(sk);
    ek.emplacebkfft<lvlh1param>(sk);
    ek.emplacebkfft<BK>(sk);
    const auto high = sk.key.getIndependent<lvl2param>();
    const auto low = sk.key.getIndependent<lvl1param>();
    AnnihilateKey<P> ahk;
    annihilatekeygen<P>(ahk, high);
    const auto rk = relinKeyFFTgen<P>(high);
    auto convert = [&](TRLWE<P> &out, uint64_t value) {
        std::vector<uint8_t> bits(64);
        for (int i = 0; i < 64; ++i) bits[i] = (value >> i) & 1;
        Bits c;
        bootsSymEncrypt<lvl1param>(c, bits, low);
        TLWES2CLPXIKS<lvl1hparam, SS2CLPXlvlh2param, SS2CLPXlvl22param,
                      8, 2, 24, BK>(out, c, ahk, ek);
    };
    TRLWE<P> x, y, product{};
    auto prefix = [&](Bits &out) {
        CLPXPrefixToTLWES<lvl21param, lvl1hparam, lvlh1param>(out, product, ek);
    };
    Bits out;
    prefix(out);
    out.resize(P::n+1);
    try {
        prefix(out);
        return 3;
    }
    catch (const std::invalid_argument &) {}
    std::mt19937_64 rng(66526);
    for (int trial = 0; trial < (compare ? 2 : 1); ++trial) {
        const uint64_t a = trial ? rng() : UINT64_MAX;
        const uint64_t b = trial ? rng() : UINT64_MAX;
        const auto expected = static_cast<unsigned __int128>(a)*b;
        convert(x, a);
        convert(y, b);
        CLPXMult<P>(product, x, y, rk);
        auto paired = [&]() {
            CLPX2TLWESIKSanybit<lvl1hparam, lvl21param, lvlh1param, BK, lvl2hparam,
                                9, 2, true>(out, product, ek, sk);
        };
        out.resize(1);
        prefix(out);
        if (tlweSymDecrypt<lvl1param>(out[0], low) != (expected & 1)) return 4;
        if (compare) paired();
        out.resize(128);
        for (int pos = 0; pos < (compare ? 2 : 1); ++pos) {
            const bool use_prefix = pos == trial;
            const auto start = Clock::now();
            if (use_prefix) prefix(out);
            else paired();
            const auto seconds = std::chrono::duration<double>(Clock::now()-start);
            long double ss = 0, peak = 0;
            for (int i = 0; i < 128; ++i) {
                const bool bit = (expected >> i) & 1;
                if (tlweSymDecrypt<lvl1param>(out[i], low) != bit) return 5;
                const auto phase = tlweSymPhase<lvl1param>(out[i], low);
                const auto error = std::remainder(
                    std::ldexp(static_cast<long double>(phase), -32)
                    - (bit ? 0.125L : -0.125L), 1.L);
                ss += error * error;
                peak = std::max(peak, std::abs(error));
            }
            std::cout << "trial=" << trial << " prefix=" << use_prefix
                      << " seconds=" << seconds.count() << " rms=" << std::sqrt(ss/128)
                      << " peak=" << peak << std::endl;
        }
    }
    std::cout << "Passed" << std::endl;
}
#else
int main() {}
#endif
