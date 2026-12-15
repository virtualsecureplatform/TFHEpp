#include <tfhe++.hpp>
#include <bit>
#include <boost/multiprecision/cpp_int.hpp>
#include <cmath>
#include <iostream>
#include <random>
#include <string>

#ifdef TFHEPP_HAS_CLPX_PARAMS
using namespace TFHEpp;
using P = SS2CLPXlvl2param;
using Int = boost::multiprecision::cpp_int;
using BK = CLPX2TFHElvlh2param;

int main(int argc, char **argv)
{
    const std::string mode = argc == 1 ? "max" : argv[1];
    if (argc > 2 || (mode != "random" && mode != "max" && mode != "reuse"))
        return 2;
    SecretKey sk;
    EvalKey ek;
    ek.emplaceiksk<lvl1hparam>(sk);
    ek.emplaceiksk<lvl21param>(sk);
    ek.emplaceiksk<lvl2hparam>(sk);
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
        std::vector<TLWE<lvl1param>> c;
        bootsSymEncrypt<lvl1param>(c, bits, low);
        TLWES2CLPXIKS<lvl1hparam, SS2CLPXlvlh2param, SS2CLPXlvl22param,
                      8, 2, 24, BK>(out, c, ahk, ek);
    };

    std::mt19937_64 rng(66526);
    CLPXProductAccumulator<P> sum;
    TRLWE<P> x, y, result, first;
    Int expected = 0;
    for (unsigned m = 1; m <= 8; ++m) {
        const uint64_t a = mode == "random" ? rng() : UINT64_MAX;
        const uint64_t b = mode == "random" ? rng() : UINT64_MAX;
        if (m == 1 || mode != "reuse") {
            convert(x, a);
            convert(y, b);
        }
        expected += Int(a) * b;
        sum.add_product(x, y);
        if (!std::has_single_bit(m)) continue;

        // Checkpoint only. The dot product needs just the final read.
        sum.relinearize(result, rk);
        if (m == 1) {
            CLPXMult<P>(first, x, y, rk);
            if (first != result) return 3;
        }
        const int width = 128 + std::bit_width(m - 1);
        const auto digits = clpxSymIntDecrypt<P>(result, high);
        Int decoded = 0;
        for (int i = width - 1; i >= 0; --i) decoded = 2 * decoded + digits[i];
        const Int mask = (Int(1) << width) - 1;
        if (expected > mask || (decoded & mask) != expected) return 4;

        const auto phase = trlwePhase<P>(result, high);
        long double ss = 0, peak = 0;
        for (int i = 0; i < width; ++i) {
            const Int prefix = expected & ((Int(1) << (i + 1)) - 1);
            const auto err = std::remainder(
                std::ldexp(static_cast<long double>(phase[i]), -64) +
                std::ldexp(prefix.convert_to<long double>(), -i - 2), 0.5L);
            ss += err * err;
            peak = std::max(peak, std::abs(err));
        }
        std::cout << mode << " terms=" << m << " width=" << width
                  << " rms=" << std::sqrt(ss / width) << " peak=" << peak
                  << std::endl;
    }

    std::vector<TLWE<lvl1param>> out(131);
    CLPX2TLWESIKSanybit<lvl1hparam, lvl21param, lvlh1param, BK, lvl2hparam,
                        9, 2, true>(out, result, ek, sk);
    Int actual = 0;
    for (size_t i = 0; i < out.size(); ++i)
        if (tlweSymDecrypt<lvl1param>(out[i], low)) actual |= Int(1) << i;
    std::cout << "expected=" << expected << " actual=" << actual << std::endl;
    if (actual != expected) return 5;
    std::cout << "Passed" << std::endl;
}
#else
int main() {}
#endif
