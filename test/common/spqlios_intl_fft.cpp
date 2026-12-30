// SPDX-License-Identifier: Apache-2.0
#include "fft_processor_spqlios_intl.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <complex>
#include <cstdio>
#include <numbers>
#include <random>
#include <vector>

int main()
{
    std::mt19937 random(739);
    for (int n = 16; n <= 32768; n *= 2) {
        FFT_Processor_Spqlios_Intl fft(n);
        std::vector<uint32_t> input(n), recovered(n);
        std::vector<double> spectrum(n);
        for (auto &coefficient : input) coefficient = random();

        fft.execute_reverse_torus32(spectrum.data(), input.data());
        // Compare against evaluations at the represented roots of X^n + 1.
        // A round trip alone could miss matching permutations in both FFTs.
        const long double tolerance = 1e-12L * 0x1p31L * std::sqrt(n);
        for (int k = 0; k < n / 2; k += std::max(1, n / 128)) {
            std::complex<long double> expected{};
            for (int j = 0; j < n; ++j) {
                const long double angle = std::numbers::pi_v<long double>
                                          * (4 * k + 1) * j / n;
                expected += static_cast<long double>(std::bit_cast<int32_t>(input[j]))
                            * std::complex<long double>(std::cos(angle), std::sin(angle));
            }
            const std::complex<long double> actual(spectrum[2 * k], spectrum[2 * k + 1]);
            if (!(std::abs(actual - expected) <= tolerance)) {
                std::fprintf(stderr, "FFT mismatch at degree %d, bin %d\n", n, k);
                return 1;
            }
        }

        fft.execute_direct_torus32(recovered.data(), spectrum.data());
        for (int j = 0; j < n; ++j) {
            const int32_t error = std::bit_cast<int32_t>(recovered[j] - input[j]);
            if (error < -1 || error > 1) {
                std::fprintf(stderr, "Round-trip mismatch at degree %d, coefficient %d\n", n, j);
                return 1;
            }
        }
    }
}
