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
using Bits = std::vector<TLWE<lvl1param>>;

int main(int argc, char **argv)
{
    // Default to a small rectangular regression. Pass 8 for the paper run.
    if (argc > 2 || (argc == 2 && std::string(argv[1]) != "8")) return 2;
    const int rows = argc == 2 ? 8 : 2;
    const int inner = argc == 2 ? 8 : 3;
    const int cols = argc == 2 ? 8 : 2;
    const int width = 128 + std::bit_width(unsigned(inner - 1));
    const int left = rows * inner, right = inner * cols;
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

    std::mt19937_64 rng(66526);
    std::vector<uint64_t> a(left), b(right);
    for (auto &x : a) x = rng();
    for (auto &x : b) x = rng();
    // Exercise the maximum sum, a zero row and a column selecting A[:,0].
    for (int k = 0; k < inner; ++k) {
        a[k] = b[k * cols] = UINT64_MAX;
        if (rows > 2) a[inner + k] = 0;
        b[k * cols + 1] = k == 0;
    }
    std::vector<Bits> inputs(left + right);
    for (int i = 0; i < left + right; ++i) {
        const auto value = i < left ? a[i] : b[i - left];
        std::vector<uint8_t> bits(64);
        for (int j = 0; j < 64; ++j) bits[j] = (value >> j) & 1;
        bootsSymEncrypt<lvl1param>(inputs[i], bits, low);
    }
    std::vector<TRLWE<P>> x(left), y(right);
    std::cout << "rows=" << rows << " inner=" << inner << " cols=" << cols
              << " width=" << width << std::endl;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < left + right; ++i) {
        auto &out = i < left ? x[i] : y[i - left];
        TLWES2CLPXIKS<lvl1hparam, SS2CLPXlvlh2param, SS2CLPXlvl22param,
                      8, 2, 24, BK>(out, inputs[i], ahk, ek);
    }
    std::cout << "packed=" << left + right << std::endl;
    const auto result = CLPXMatrixMultiply<P>(x, y, rows, inner, cols, rk);
    std::vector<Int> expected(rows * cols);
    long double ss = 0, peak = 0;
    for (int i = 0; i < rows * cols; ++i) {
        Int &ref = expected[i];
        for (int k = 0; k < inner; ++k)
            ref += Int(a[i / cols * inner + k]) * b[k * cols + i % cols];
        const auto digits = clpxSymIntDecrypt<P>(result[i], high);
        Int decoded = 0;
        for (int j = width - 1; j >= 0; --j) decoded = 2 * decoded + digits[j];
        const Int mask = (Int(1) << width) - 1;
        if (ref > mask || (decoded & mask) != ref) return 3;
        const auto phase = trlwePhase<P>(result[i], high);
        for (int j = 0; j < width; ++j) {
            const Int prefix = ref & ((Int(1) << (j + 1)) - 1);
            const auto err = std::remainder(
                std::ldexp(static_cast<long double>(phase[j]), -64) +
                std::ldexp(prefix.convert_to<long double>(), -j - 2), 0.5L);
            ss += err * err;
            peak = std::max(peak, std::abs(err));
        }
    }
    std::cout << "products=" << rows * inner * cols << " sums=" << rows * cols
              << " rms=" << std::sqrt(ss / (rows * cols * width))
              << " peak=" << peak << std::endl;
    std::vector<Bits> outputs(rows * cols, Bits(width));
#pragma omp parallel for schedule(static)
    for (int i = 0; i < rows * cols; ++i) {
        CLPX2TLWESIKSanybit<lvl1hparam, lvl21param, lvlh1param, BK, lvl2hparam,
                            9, 2, true>(outputs[i], result[i], ek, sk);
    }
    for (int i = 0; i < rows * cols; ++i) {
        Int actual = 0;
        for (int j = 0; j < width; ++j)
            if (tlweSymDecrypt<lvl1param>(outputs[i][j], low)) actual |= Int(1) << j;
        std::cout << "row=" << i / cols << " col=" << i % cols
                  << " expected=" << expected[i] << " actual=" << actual << std::endl;
        if (actual != expected[i]) return 4;
    }
    std::cout << "Passed" << std::endl;
}
#else
int main() {}
#endif
