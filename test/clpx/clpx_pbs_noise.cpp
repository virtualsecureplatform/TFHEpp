// Measure refreshed output error separately from address quantization.
// Each run generates fresh keys. The reference uses the actual rounded
// rotation, so the input error is never counted as output noise.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <tfhe++.hpp>

namespace {
using namespace TFHEpp;
using H = lvlhalfparam;
using Shared = CLPX2TFHElvlh2param;
using High = Shared::targetP;

template<class B, unsigned lanes>
void measure(const char* name, const Polynomial<typename B::targetP>& table,
             const SecretKey& sk, EvalKey& ek)
{
    using P = typename B::targetP;
    constexpr unsigned count = 64;
    constexpr unsigned modulus = 2 * P::n;
    static_assert(BlindRotationModulus<B> == modulus);
    const auto half = sk.key.getIndependent<H>();
    const auto high = sk.key.getIndependent<lvl2param>();
    long double sum = 0, peak = 0;
    for (unsigned i = 0; i < count; ++i) {
        TLWE<H> input;
        // Sweep the torus for reverse tables and alternate Boolean signs
        // for forward tables. Each mask is freshly sampled.
        const uint32_t message = lanes == 1 ? (2 * i + 1) << 25
                                            : (i % 2 ? H::μ : -H::μ);
        tlweSymEncrypt<H>(input, message, half);
        ModswitchTLWE<H> rounded;
        BRModSwitch<B, lanes>(rounded, input);
        unsigned rotation = rounded[H::n];
        for (unsigned j = 0; j < H::n; ++j)
            rotation += rounded[j] * half[j];
        std::array<TLWE<P>, lanes> out;
        GateBootstrappingManyLUT<B, lanes>(out, input, ek.getbkfft<B>(), table);
        for (unsigned j = 0; j < lanes; ++j) {
            const auto index = (j - rotation) % modulus;
            const auto value = table[index % P::n];
            const auto expected = index < P::n ? value : -value;
            const auto delta = tlweSymPhase<P>(out[j], high) - expected;
            const long double error = std::ldexp(static_cast<long double>(
                static_cast<int64_t>(delta)), -64);
            sum += error * error;
            peak = std::max(peak, std::abs(error));
        }
    }
    std::cout << name << " samples=" << count * lanes
              << " rms=" << std::sqrt(sum / (count * lanes))
              << " peak=" << peak << std::endl;
}
}  // namespace

int main()
{
    using namespace TFHEpp;
    SecretKey sk;
    EvalKey ek;
    ek.emplacebkfft<SS2CLPXlvlh2param>(sk);
    ek.emplacebkfft<Shared>(sk);
    Polynomial<High> four{}, eight{}, ramp{}, scaled{}, digit{}, carry{};
    constexpr unsigned n = High::n;
    for (unsigned i = 0; i < n; ++i) {
        four[i] = 1ULL << (38 + (i % 4) * 6);
        eight[i] = 1ULL << (38 + (i % 8) * 3);
        ramp[i] = uint64_t(i) << (63 - High::nbit);
        scaled[i] = (ramp[i] + 5) / 10;
        const unsigned j = (10 * i + n / 2) / n;
        digit[i] = uint64_t(std::min(j, 10 - j)) << 44;
        const unsigned r = 4 * i / n;
        carry[i] = uint64_t(std::min(r, 4 - r)) << 44;
    }
    std::cout << std::scientific << std::setprecision(9);
    measure<SS2CLPXlvlh2param, 4>("original", four, sk, ek);
    measure<SS2CLPXlvlh2param, 8>("eight", eight, sk, ek);
    measure<Shared, 8>("shared", eight, sk, ek);
    measure<Shared, 1>("ramp", ramp, sk, ek);
    measure<Shared, 1>("scaled", scaled, sk, ek);
    measure<Shared, 1>("digit", digit, sk, ek);
    measure<Shared, 1>("carry", carry, sk, ek);
}
