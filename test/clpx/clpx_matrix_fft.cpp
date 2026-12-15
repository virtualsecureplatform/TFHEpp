#include <tfhe++.hpp>
#include <clpx/matrix_fft.hpp>
#include <boost/multiprecision/cpp_int.hpp>
#include <chrono>
#include <iostream>
#include <random>

#ifdef TFHEPP_HAS_CLPX_PARAMS
using namespace TFHEpp;
using P = SS2CLPXlvl2param;
using Int = boost::multiprecision::cpp_int;

int main()
{
    constexpr int n = 8, width = 131;
    SecretKey sk;
    const auto key = sk.key.getIndependent<lvl2param>();
    const auto rk = relinKeyFFTgen<P>(key);
    std::mt19937_64 rng(66526);
    std::vector<uint64_t> a(n*n), b(n*n);
    std::vector<TRLWE<P>> x(n*n), y(n*n);
    for (auto &v : a) v = rng();
    for (auto &v : b) v = rng();
    for (int k = 0; k < n; ++k) {
        a[k] = b[k*n] = UINT64_MAX;
        a[n+k] = 0;
        b[k*n+1] = k == 0;
    }
    for (int i = 0; i < n*n; ++i) {
        x[i] = clpxSymIntEncrypt<P>(EncodeHatEncoderP<P>(a[i]), key);
        y[i] = clpxSymIntEncrypt<P>(EncodeHatEncoderP<P>(b[i]), key);
    }
    for (int order : {0, 1, 2, 3}) {
        try {
            CLPXSquareMatrixFFT<P>(x, y, order, rk);
            return 2;
        }
        catch (const std::invalid_argument &) {}
    }

    // Warm up once, then run all six permutations on identical ciphertexts.
    using Clock = std::chrono::steady_clock;
    std::array<int, 3> order{0, 1, 2};
    std::vector<Polynomial<P>> baseline(n*n);
    const Int mask = (Int(1) << width) - 1;
    for (int trial = -1; trial < 6; ++trial) {
        for (int mode : order) {
            const auto start = Clock::now();
            const auto result = mode == 0 ? CLPXMatrixMultiply<P>(x, y, n, n, n, rk)
                : mode == 1 ? CLPXSquareMatrixFFT<P, false>(x, y, n, rk)
                            : CLPXSquareMatrixFFT<P>(x, y, n, rk);
            const auto ms = std::chrono::duration<double, std::milli>(Clock::now()-start);
            long double delta = 0;
            for (int i = 0; i < n*n; ++i) {
                Int expected = 0, decoded = 0;
                for (int k = 0; k < n; ++k)
                    expected += Int(a[i/n*n+k]) * b[k*n+i%n];
                const auto digits = clpxSymIntDecrypt<P>(result[i], key);
                for (int j = width-1; j >= 0; --j) decoded = 2*decoded + digits[j];
                if ((decoded & mask) != expected) return 3;
                const auto phase = trlwePhase<P>(result[i], key);
                if (trial == -1 && mode == 0) baseline[i] = phase;
                for (std::size_t j = 0; j < P::n; ++j)
                    delta = std::max(delta, std::abs(std::ldexp(static_cast<long double>(
                        static_cast<int64_t>(phase[j]-baseline[i][j])), -64)));
            }
            std::cout << "trial=" << trial << " mode=" << mode << " ms=" << ms.count()
                      << " delta=" << delta << std::endl;
        }
        if (trial >= 0) std::next_permutation(order.begin(), order.end());
    }
    std::cout << "Passed" << std::endl;
}
#else
int main() {}
#endif
