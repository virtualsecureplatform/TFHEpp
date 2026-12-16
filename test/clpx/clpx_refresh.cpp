#include <boost/multiprecision/cpp_int.hpp>
#include <clpx/prefix.hpp>
#include <clpx/refresh.hpp>
#include <cmath>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <tfhe++.hpp>

#ifdef TFHEPP_HAS_CLPX_PARAMS
using namespace TFHEpp;
using P = SS2CLPXlvl2param;
using BK = CLPX2TFHElvlh2param;
using Int = boost::multiprecision::cpp_int;
using Bits = std::vector<TLWE<lvl1param>>;

constexpr unsigned places = 24;
int main(int argc, char** argv)
{
    const bool longer = argc == 2 && std::string(argv[1]) == "long";
    if (argc > 1 && !longer) return 1;
    SecretKey sk;
    EvalKey ek;
    ek.emplaceiksk<lvl1hparam>(sk);
    ek.emplaceiksk<lvl21param>(sk);
    ek.emplacebkfft<lvlh1param>(sk);
    ek.emplacebkfft<BK>(sk);
    const auto high = sk.key.getIndependent<lvl2param>();
    const auto low = sk.key.getIndependent<lvl1param>();
    AnnihilateKey<P> ahk;
    annihilatekeygen<P>(ahk, high);
    const auto rk = relinKeyFFTgen<P>(high);
    constexpr int cases = 4;
    std::mt19937_64 rng(66526);
    std::vector<uint64_t> values(cases * 4);
    for (auto& v : values) v = rng();
    for (int i = 0; i < 4; i++) values[i] = UINT64_MAX;
    if (longer) {
        for (int i = 4; i < 8; i++) values[i] = UINT64_MAX;
    }
    else {
        values[4] = 0;
        values[5] = 1;
        values[6] = UINT64_MAX;
    }
    std::vector<Bits> inputs(values.size());
    for (size_t i = 0; i < values.size(); ++i) {
        std::vector<uint8_t> bits(64);
        for (int j = 0; j < 64; j++) bits[j] = (values[i] >> j) & 1;
        bootsSymEncrypt<lvl1param>(inputs[i], bits, low);
    }
    std::vector<TRLWE<P>> x(values.size());
    auto refresh = [&](auto& ct, int width) {
        CLPXRefresh<lvl21param, lvl1hparam, BK, P, places>(ct, ct, width, ahk,
                                                           ek);
    };
    for (int width : {0, int(P::n) - int(places) + 2}) {
        try {
            refresh(x[0], width);
            return 2;
        }
        catch (const std::invalid_argument&) {
        }
    }
#pragma omp parallel for schedule(static)
    for (int i = 0; i < cases * 4; ++i) {
        TLWES2CLPXIKS<lvl1hparam, SS2CLPXlvlh2param, SS2CLPXlvl22param, 8, 2,
                      24, BK>(x[i], inputs[i], ahk, ek);
    }
    // Share the refreshed two-factor results across the short tests.
    // The long test uses a strictly left-associated eight-factor chain.
    const int jobs = longer ? 2 : cases * 3;
    std::vector<TRLWE<P>> pairs(cases * 2);
    if (!longer) {
#pragma omp parallel for schedule(static)
        for (int i = 0; i < cases * 2; ++i) {
            CLPXMult<P>(pairs[i], x[2 * i], x[2 * i + 1], rk);
            refresh(pairs[i], 128);
        }
    }
    std::vector<std::string> logs(jobs);
    int failures = 0;
#pragma omp parallel for schedule(dynamic) reduction(+ : failures)
    for (int t = 0; t < jobs; t++) {
        const int i = longer ? t * 8 : t / 3 * 4, mode = longer ? 3 : t % 3;
        TRLWE<P> result;
        const int factors = longer ? 8 : (mode == 0 ? 3 : 4);
        Int exact = 1;
        for (int j = 0; j < factors; j++) exact *= values[i + j];
        if (mode == 1) {
            CLPXMult<P>(result, pairs[i / 2], pairs[i / 2 + 1], rk);
        }
        else {
            TRLWE<P> operand = longer ? x[i] : pairs[i / 2];
            for (int j = longer ? 1 : 2; j < factors; j++) {
                CLPXMult<P>(result, operand, x[i + j], rk);
                if (j + 1 < factors)
                    CLPXRefresh<lvl21param, lvl1hparam, BK, P, places>(
                        operand, result, 64 * (j + 1), ahk, ek);
            }
        }
        const int width = 64 * factors;
        const auto digits = clpxSymIntDecrypt<P>(result, high);
        const auto phase = trlwePhase<P>(result, high);
        Int decoded = 0;
        long double ss = 0, peak = 0;
        for (int j = width - 1; j >= 0; --j) {
            decoded = 2 * decoded + digits[j];
            const Int prefix = exact & ((Int(1) << (j + 1)) - 1);
            const auto err = std::remainder(
                std::ldexp((long double)phase[j], -64) +
                    std::ldexp(prefix.convert_to<long double>(), -j - 2),
                0.5L);
            ss += err * err;
            peak = std::max(peak, std::abs(err));
        }
        Bits out(width);
        CLPXPrefixToTLWES<lvl21param, lvl1hparam, lvlh1param>(out, result, ek);
        Int actual = 0;
        for (int j = 0; j < width; j++)
            if (tlweSymDecrypt<lvl1param>(out[j], low)) actual |= Int(1) << j;
        const bool decoded_ok = (decoded & ((Int(1) << width) - 1)) == exact;
        if (!decoded_ok || actual != exact) ++failures;
        std::ostringstream log;
        log << "case=" << (longer ? t : i / 4) << " mode=" << mode
            << " width=" << width << " rms=" << std::sqrt(ss / width)
            << " peak=" << peak << " decoded=" << decoded_ok
            << " expected=" << exact << " actual=" << actual;
        logs[t] = log.str();
    }
    for (auto& s : logs) std::cout << s << std::endl;
    if (failures) return 3;
    std::cout << "Passed" << std::endl;
}
#else
int main() {}
#endif
