#include <tfhe++.hpp>
#include <clpx/radix4.hpp>
#include <clpx/prefix.hpp>
#include <chrono>
#include <iostream>
#include <random>
#include <string>

#ifdef TFHEPP_HAS_CLPX_PARAMS
using namespace TFHEpp;
using Ring = SS2CLPXlvl2param;
using BK = CLPX2TFHElvlh2param;
using Bits = std::vector<TLWE<lvl1param>>;
using Clock = std::chrono::steady_clock;

int main(int argc, char **argv)
{
    const bool compare = argc == 2 && std::string(argv[1]) == "compare";
    const bool gates = argc == 2 && std::string(argv[1]) == "gates";
    if (argc > 1 && !compare && !gates) return 2;
    SecretKey sk;
    EvalKey ek;
    ek.emplaceiksk<lvl1hparam>(sk);
    ek.emplaceiksk<lvl21param>(sk);
    ek.emplacebkfft<lvlh1param>(sk);
    ek.emplacebkfft<BK>(sk);
    const auto high = sk.key.getIndependent<lvl2param>();
    const auto low = sk.key.getIndependent<lvl1param>();
    AnnihilateKey<Ring> ahk;
    annihilatekeygen<Ring>(ahk, high);
    const auto rk = relinKeyFFTgen<Ring>(high);
    auto encrypt = [&](uint64_t v, bool paired) {
        Bits bits(64);
        for (int i = 0; i < 64; ++i) {
            const uint32_t amp = lvl1param::μ >> (paired && i%2 == 0);
            tlweSymEncrypt<lvl1param>(bits[i], (v>>i)&1 ? amp : -amp, low);
        }
        return bits;
    };
    TRLWE<Ring> x, y, product;
    if (gates) {
        // Configure the preceding AND gates to emit the required amplitudes.
        // Check every pair and its combined input error before conversion.
        long double square = 0, maximum = 0;
        auto produce = [&](auto &dst, uint64_t a, uint64_t b) {
            const auto left = encrypt(a, false), right = encrypt(b, false);
            Bits bits(64);
            for (int i = 0; i < 64; i += 2) {
                HomAND<lvl1hparam, lvlh1param, lvl1param::μ/2>(
                    bits[i], left[i], right[i], ek);
                HomAND<lvl1hparam, lvlh1param, lvl1param::μ>(
                    bits[i+1], left[i+1], right[i+1], ek);
                const auto phase = tlweSymPhase<lvl1param>(bits[i], low)
                                   + tlweSymPhase<lvl1param>(bits[i+1], low);
                const int digit = ((a & b) >> i) & 3;
                const auto err = std::remainder(std::ldexp(static_cast<long double>(phase), -32)
                                                 - (2*digit-3)/16.L, 1.L);
                square += err*err;
                maximum = std::max(maximum, std::abs(err));
            }
            TLWESRadix4ToCLPX<lvl1hparam, BK, Ring>(dst, bits, ahk, ek);
            return a & b;
        };
        const auto a = produce(x, 0xf7f7f7f7f7f7f7f7ULL, 0xececececececececULL);
        const auto b = produce(y, 0xbbbbbbbbbbbbbbbbULL, 0xddddddddddddddddULL);
        if (maximum >= 1.L/16) return 6;
        CLPXMult<Ring>(product, x, y, rk);
        Bits output(128);
        CLPXPrefixToTLWES<lvl21param, lvl1hparam, lvlh1param>(output, product, ek);
        const auto expected = static_cast<unsigned __int128>(a)*b;
        for (int i = 0; i < 128; ++i)
            if (tlweSymDecrypt<lvl1param>(output[i], low) != ((expected>>i)&1)) return 7;
        std::cout << "pairs=64 rms=" << std::sqrt(square/64) << " peak=" << maximum
                  << std::endl << "Passed" << std::endl;
        return 0;
    }
    for (int n : {0, 1, 63, 2048}) {
        try {
            TLWESRadix4ToCLPX<lvl1hparam, BK, Ring>(x, Bits(n), ahk, ek);
            return 3;
        }
        catch (const std::invalid_argument &) {}
    }
    const auto probe = encrypt(0xe4e4e4e4e4e4e4e4ULL, true);
    long double ss = 0, peak = 0;
    for (int i = 0; i < 32; ++i) {
        const auto lanes = CLPXRadix4Lanes<lvl1hparam, BK>(probe[2*i], probe[2*i+1], ek);
        for (int l = 0; l < 4; ++l) {
            const auto phase = tlweSymPhase<Ring>(lanes[l], high);
            const auto target = uint64_t(i%4) << (39+6*l);
            const auto err = std::ldexp(static_cast<long double>(int64_t(phase-target)), -64);
            ss += err*err;
            peak = std::max(peak, std::abs(err));
        }
    }
    std::cout << "samples=128 rms=" << std::sqrt(ss/128) << " peak=" << peak << std::endl;
    if (peak > 1.e-6) return 4;
    std::mt19937_64 rng(66526);
    for (int trial = 0; trial < (compare ? 2 : 1); ++trial) {
        const uint64_t a = trial ? rng() : UINT64_MAX;
        const uint64_t b = trial ? rng() : UINT64_MAX;
        const auto expected = static_cast<unsigned __int128>(a)*b;
        for (int pos = 0; pos < (compare ? 2 : 1); ++pos) {
            const bool paired = pos == trial;
            auto convert = [&](auto &dst, const Bits &src) {
                if (paired) TLWESRadix4ToCLPX<lvl1hparam, BK, Ring>(dst, src, ahk, ek);
                else TLWES2CLPXIKS<lvl1hparam, SS2CLPXlvlh2param, SS2CLPXlvl22param,
                                   8, 2, 24, BK>(dst, src, ahk, ek);
            };
            const auto left = encrypt(a, paired), right = encrypt(b, paired);
            Bits output(128);
            const auto start = Clock::now();
            convert(x, left);
            convert(y, right);
            const auto forward = Clock::now();
            CLPXMult<Ring>(product, x, y, rk);
            CLPXPrefixToTLWES<lvl21param, lvl1hparam, lvlh1param>(output, product, ek);
            const auto end = Clock::now();
            for (int i = 0; i < 128; ++i)
                if (tlweSymDecrypt<lvl1param>(output[i], low) != ((expected>>i)&1)) return 5;
            std::cout << "trial=" << trial << " radix4=" << paired
                      << " forward=" << std::chrono::duration<double>(forward-start).count()
                      << " total=" << std::chrono::duration<double>(end-start).count()
                      << std::endl;
        }
    }
    std::cout << "Passed" << std::endl;
}
#else
int main() {}
#endif
