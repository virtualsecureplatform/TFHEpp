#include <boost/multiprecision/cpp_int.hpp>
#include <clpx/depth2_body40.hpp>
#include <clpx/prefix.hpp>
#include <iostream>
#include <random>
#include <tfhe++.hpp>

#ifdef TFHEPP_HAS_CLPX_PARAMS
using namespace TFHEpp;
using Ring = CLPXDepth2lvl2param;
using Rotation = CLPXDepth2lvlh2param;
using R = Rotation::targetP;
using Mixed = TFHEpp::detail::CLPXBody40Rotation;
static_assert(bootstraps_to_independent_chain_v<Mixed>);
static_assert(sizeof(BootstrappingKeyFFT<Mixed>) ==
              sizeof(BootstrappingKeyFFT<Rotation>));
static_assert(!std::is_convertible_v<BootstrappingKeyFFT<Rotation>,
                                     CLPXDepth2Body40Key>);
using Bits = std::vector<TLWE<lvl1param>>;
using Int = boost::multiprecision::cpp_int;

static_assert(bootstraps_to_independent_chain_v<Rotation>);
static_assert(R::l == 9 && R::Bgbit == 5 && R::l̅ * R::B̅gbit == 64);
static_assert(Ring::l == 8 && Ring::Bgbit == 6 && Ring::l̅ == 1);

// Compare both components to exact negacyclic products before any decryption.
// A high-limb error can be too small to change the decoded bits.
template <class R>
static bool exactExternalProduct()
{
    std::mt19937_64 rng(66526);
    TRLWE<R> input, expected{}, actual;
    for (auto& poly : input)
        for (auto& x : poly) x = rng();
    TRGSW<R> split;
    for (int k = 0; k < 2; ++k) {
        DecomposedPolynomial<R> digits;
        if (k == 0)
            NonceDecomposition<R>(digits, input[k]);
        else
            Decomposition<R>(digits, input[k]);
        const auto h = k ? hgen<R, false>() : hgen<R, true>();
        for (unsigned n = 0; n < R::n; ++n) {
            uint64_t sum = 0;
            for (unsigned i = 0; i < R::l; ++i) sum += digits[i][n] * h[i];
            if (sum != ((input[k][n] + h.back() / 2) & -h.back())) return false;
        }
        for (int i = 0; i < R::l; ++i) {
            TRLWE<R> row;
            for (int m = 0; m < 2; ++m) {
                for (auto& x : row[m]) x = rng();
                Polynomial<R> tmp;
                PolyMulNaive<R>(tmp, row[m], digits[i]);
                for (int n = 0; n < R::n; ++n) expected[m][n] += tmp[n];
            }
            std::array<TRLWE<R>, 2> limbs;
            TRLWEBaseBbarDecompose<R>(limbs, row);
            for (int j = 0; j < 2; ++j)
                split[2 * (k * R::l + i) + j] = limbs[j];
        }
    }
    TRGSWFFT<R> fft;
    ApplyFFT2trgsw<R>(fft, split);
    ExternalProduct<R>(actual, input, fft);
    return actual == expected;
}

template <class Switch, class KeyType>
static int checkProducts(const SecretKey& sk, Switch convert, const KeyType& bk)
{
    EvalKey ek;
    ek.emplaceiksk<lvl1hparam>(sk);
    ek.emplaceiksk<lvl21param>(sk);
    ek.emplacebkfft<lvlh1param>(sk);
    const auto low = sk.key.getIndependent<lvl1param>();
    const auto high = sk.key.getIndependent<lvl2param>();
    AnnihilateKey<Ring> ahk;
    annihilatekeygen<Ring>(ahk, high);
    const auto rk = relinKeyFFTgen<Ring>(high);
    const auto& ik = ek.getiksk<lvl1hparam>();
    for (size_t size : {0u, Ring::n - 29}) {
        TRLWE<Ring> output;
        try {
            convert(output, Bits(size), ahk, ik, bk);
            return 2;
        }
        catch (const std::invalid_argument&) {
        }
    }
    const std::array<uint64_t, 4> values{UINT64_MAX, 0xaaaaaaaaaaaaaaaaULL,
                                         0x81e29d3c514879abULL, UINT64_MAX};
    std::array<Bits, 4> inputs;
    std::array<TRLWE<Ring>, 4> x;
    for (size_t i = 0; i < values.size(); ++i) {
        std::vector<uint8_t> bits(64);
        for (int j = 0; j < 64; ++j) bits[j] = (values[i] >> j) & 1;
        bootsSymEncrypt<lvl1param>(inputs[i], bits, low);
    }
#pragma omp parallel for schedule(static)
    for (int i = 0; i < 4; ++i) convert(x[i], inputs[i], ahk, ik, bk);

    TRLWE<Ring> ab, cd, abc, abcd;
    CLPXMult<Ring>(ab, x[0], x[1], rk);
    CLPXMult<Ring>(cd, x[2], x[3], rk);
    CLPXMult<Ring>(abc, ab, x[2], rk);
    CLPXMult<Ring>(abcd, ab, cd, rk);
    auto check = [&](const TRLWE<Ring>& product, int width,
                     const Int& expected) {
        Bits out(width);
        CLPXPrefixTwoBitFeedbackToTLWES<lvl21param, lvl1hparam, lvlh1param>(
            out, product, ek);
        Int actual = 0;
        for (int i = 0; i < width; ++i)
            if (tlweSymDecrypt<lvl1param>(out[i], low)) actual |= Int(1) << i;
        return actual == expected;
    };
    const Int pair = Int(values[0]) * values[1];
    const Int triple = pair * values[2];
    if (!check(ab, 128, pair) || !check(abc, 192, triple) ||
        !check(abcd, 256, triple * values[3]))
        return 3;
    return 0;
}

int main()
{
    using Body = Mixed::targetP;
    static_assert(hgen<Body, true>() == hgen<R, true>());
    static_assert(hgen<Body, false>().back() == (1ULL << 24));
    if (!exactExternalProduct<R>() || !exactExternalProduct<Body>()) {
        std::cerr << "Decomposition or split external product mismatch\n";
        return 1;
    }
    SecretKey sk;
    {
        auto bk = std::make_unique_for_overwrite<BootstrappingKeyFFT<Rotation>>();
        bkfftgen<Rotation>(*bk, sk);
        if (int err = checkProducts(sk, TLWES2CLPXDepth2, *bk)) return err;
    }
    const CLPXDepth2Body40Key mixed(sk);
    if (int err = checkProducts(sk, TLWES2CLPXDepth2Body40, mixed)) return err;
    std::cout
        << "Passed both digit layouts and 128/192/256-bit CLPX products\n";
}
#else
int main() {}
#endif
