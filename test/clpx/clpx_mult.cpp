#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <tfhe++.hpp>

namespace {

using Clock = std::chrono::steady_clock;

template <class P, int validbit>
typename P::T decode_digits(const std::array<int, P::n>& digits)
{
    return TFHEpp::decodeHatEncoderInt2T<P, validbit, P::n>(digits);
}

template <class P, int validbit>
unsigned __int128 decode_digits_u128(const std::array<int, P::n>& digits)
{
    return TFHEpp::decodeHatEncoderInt2U128<P, validbit, P::n>(digits);
}

std::string to_string_u128(unsigned __int128 value)
{
    if (value == 0) return "0";
    std::string result;
    while (value != 0) {
        result.insert(result.begin(), static_cast<char>('0' + value % 10));
        value /= 10;
    }
    return result;
}

double elapsed_ms(const Clock::time_point start, const Clock::time_point end)
{
    return std::chrono::duration<double, std::milli>(end - start).count();
}

template <class P, int validbit>
bool check_digits(const std::array<int, P::n>& digits,
                  const typename P::T expected, const char* label)
{
    const auto decoded = decode_digits<P, validbit>(digits);
    if (decoded != expected) {
        std::cerr << label << " decoded as "
                  << static_cast<std::uint64_t>(decoded) << ", expected "
                  << static_cast<std::uint64_t>(expected) << "; first digits:";
        for (int i = 0; i < validbit; i++) std::cerr << ' ' << digits[i];
        std::cerr << std::endl;
        return false;
    }
    return true;
}

template <class P, int validbit>
bool check_digits_u128(const std::array<int, P::n>& digits,
                       const unsigned __int128 expected, const char* label)
{
    const auto decoded = decode_digits_u128<P, validbit>(digits);
    if (decoded != expected) {
        std::cerr << label << " decoded as " << to_string_u128(decoded)
                  << ", expected " << to_string_u128(expected)
                  << "; first digits:";
        for (int i = 0; i < validbit; i++) std::cerr << ' ' << digits[i];
        std::cerr << std::endl;
        return false;
    }
    return true;
}

template <class P, int validbit>
bool check_clpx_roundtrip(const typename P::T value, const TFHEpp::Key<P>& key)
{
    const auto poly = TFHEpp::EncodeHatEncoderP<P>(value);
    const auto ct = TFHEpp::clpxSymIntEncrypt<P>(poly, key);
    const auto digits = TFHEpp::clpxSymIntDecrypt<P>(ct, key);
    return check_digits<P, validbit>(digits, value, "CLPX roundtrip");
}

template <class P, int validbit>
bool check_clpx_mult(const typename P::T lhs, const typename P::T rhs,
                     const TFHEpp::Key<P>& key,
                     const TFHEpp::relinKeyFFT<P>& relinkeyfft)
{
    const auto lhs_poly = TFHEpp::EncodeHatEncoderP<P>(lhs);
    const auto rhs_poly = TFHEpp::EncodeHatEncoderP<P>(rhs);
    const auto lhs_ct = TFHEpp::clpxSymIntEncrypt<P>(lhs_poly, key);
    const auto rhs_ct = TFHEpp::clpxSymIntEncrypt<P>(rhs_poly, key);

    TFHEpp::TRLWE<P> product_ct;
    TFHEpp::CLPXMult<P>(product_ct, lhs_ct, rhs_ct, relinkeyfft);

    const auto product_digits = TFHEpp::clpxSymIntDecrypt<P>(product_ct, key);
    return check_digits<P, validbit>(product_digits, lhs * rhs, "CLPXMult");
}

template <class iksP, int validbit>
auto encrypt_bits(std::uint64_t value, const TFHEpp::SecretKey& sk)
{
    std::vector<uint8_t> digits(validbit);
    for (int i = 0; i < validbit; i++)
        digits[i] = static_cast<uint8_t>((value >> i) & 1);
    std::vector<TFHEpp::TLWE<typename iksP::domainP>> tlwes;
    TFHEpp::bootsSymEncrypt<typename iksP::domainP>(
        tlwes, digits, sk.key.getIndependent<typename iksP::domainP>());
    return tlwes;
}

template <class iksP, class bkP, class sskP, int num_multi, int shift, int w,
          int validbit>
bool switch_tlwes_to_clpx(
    typename bkP::targetP::T value,
    TFHEpp::TRLWE<typename bkP::targetP>& switched, const TFHEpp::SecretKey& sk,
    TFHEpp::EvalKey& ek,
    const TFHEpp::AnnihilateKey<typename bkP::targetP>& ahk)
{
    const auto tlwes = encrypt_bits<iksP, validbit>(value, sk);
    if (tlwes.size() != validbit) return false;
    TFHEpp::TLWES2CLPXIKS<iksP, bkP, sskP, num_multi, shift, w>(switched, tlwes,
                                                                ahk, ek);
    return true;
}

template <int validbit>
bool check_switched_clpx_mult(
    const typename TFHEpp::SS2CLPXlvl2param::T lhs_value,
    const typename TFHEpp::SS2CLPXlvl2param::T rhs_value,
    const TFHEpp::SecretKey& sk, TFHEpp::EvalKey& ek,
    const TFHEpp::AnnihilateKey<TFHEpp::SS2CLPXlvl2param>& ahk,
    const TFHEpp::Key<TFHEpp::SS2CLPXlvl2param>& key,
    const TFHEpp::relinKeyFFT<TFHEpp::SS2CLPXlvl2param>& relinkeyfft)
{
    using iksP = TFHEpp::lvl1hparam;
    using bkP = TFHEpp::SS2CLPXlvlh2param;
    using sskP = TFHEpp::SS2CLPXlvl22param;
    using P = TFHEpp::SS2CLPXlvl2param;
    constexpr int lutnum = 4;
    constexpr int shiftnum = 5;
    constexpr int shift = shiftnum - 1;
    constexpr int w = 20;

    TFHEpp::TRLWE<P> lhs_ct;
    TFHEpp::TRLWE<P> rhs_ct;
    if (!switch_tlwes_to_clpx<iksP, bkP, sskP, lutnum, shift, w, validbit>(
            lhs_value, lhs_ct, sk, ek, ahk))
        return false;
    if (!switch_tlwes_to_clpx<iksP, bkP, sskP, lutnum, shift, w, validbit>(
            rhs_value, rhs_ct, sk, ek, ahk))
        return false;

    const auto lhs_digits = TFHEpp::clpxSymIntDecrypt<P>(lhs_ct, key);
    if (!check_digits<P, validbit>(lhs_digits, lhs_value, "TLWES2CLPXIKS lhs"))
        return false;
    const auto rhs_digits = TFHEpp::clpxSymIntDecrypt<P>(rhs_ct, key);
    if (!check_digits<P, validbit>(rhs_digits, rhs_value, "TLWES2CLPXIKS rhs"))
        return false;

    TFHEpp::TRLWE<P> product_ct;
    TFHEpp::CLPXMult<P>(product_ct, lhs_ct, rhs_ct, relinkeyfft);

    const auto product_digits = TFHEpp::clpxSymIntDecrypt<P>(product_ct, key);
    const auto product_expected = static_cast<unsigned __int128>(lhs_value) *
                                  static_cast<unsigned __int128>(rhs_value);
    return check_digits_u128<P, validbit * 2>(product_digits, product_expected,
                                              "TLWES2CLPXIKS + CLPXMult");
}

template <int w = 20, int digit_bits = 4, bool paired = false, bool shared = false>
bool check_switched_clpx_mult_with_runtime(
    const typename TFHEpp::SS2CLPXlvl2param::T lhs_value,
    const typename TFHEpp::SS2CLPXlvl2param::T rhs_value,
    const TFHEpp::SecretKey& sk, TFHEpp::EvalKey& ek,
    const TFHEpp::AnnihilateKey<TFHEpp::SS2CLPXlvl2param>& ahk,
    const TFHEpp::Key<TFHEpp::SS2CLPXlvl2param>& key,
    const TFHEpp::relinKeyFFT<TFHEpp::SS2CLPXlvl2param>& relinkeyfft,
    bool benchmark = false)
{
    using iksP = TFHEpp::lvl1hparam;
    using bkP = TFHEpp::SS2CLPXlvlh2param;
    using sskP = TFHEpp::SS2CLPXlvl22param;
    using P = TFHEpp::SS2CLPXlvl2param;
    using c2tIksP10 = TFHEpp::lvl1hparam;
    using c2tIksP21 = TFHEpp::lvl21param;
    using c2tBkP01 = TFHEpp::lvlh1param;
    using c2tBkP02 = TFHEpp::CLPX2TFHElvlh2param;
    using c2tIksP20 = TFHEpp::lvl2hparam;
    constexpr int validbit = 64;
    constexpr int productbit = validbit * 2;
    constexpr int switched_output_bits = productbit;
    using rotationP = std::conditional_t<shared, c2tBkP02, bkP>;
    constexpr int lutnum = shared ? 8 : 4;
    static_assert(w % lutnum == 0);
    constexpr int shiftnum = w / lutnum;
    constexpr int shift = shiftnum - 1;
    constexpr int numdigit = 1 + 16 / digit_bits;

    const auto lhs = encrypt_bits<iksP, validbit>(lhs_value, sk);
    const auto rhs = encrypt_bits<iksP, validbit>(rhs_value, sk);
    if (lhs.size() != validbit || rhs.size() != validbit) return false;
    std::vector<TFHEpp::TLWE<typename c2tBkP01::targetP>> output(
        switched_output_bits);
    // Same encrypted operands, one warm-up and five runs as bench-tfhers-integer.
    for (int run = 0; run < (benchmark ? 6 : 1); ++run) {
        TFHEpp::TRLWE<P> lhs_ct, rhs_ct, product_ct;
        const auto tfhe2clpx_start = Clock::now();
        TFHEpp::TLWES2CLPXIKS<iksP, bkP, sskP, lutnum, shift, w, rotationP>(
            lhs_ct, lhs, ahk, ek);
        TFHEpp::TLWES2CLPXIKS<iksP, bkP, sskP, lutnum, shift, w, rotationP>(
            rhs_ct, rhs, ahk, ek);
        const auto tfhe2clpx_end = Clock::now();

        const auto mult_start = Clock::now();
        TFHEpp::CLPXMult<P>(product_ct, lhs_ct, rhs_ct, relinkeyfft);
        const auto mult_end = Clock::now();

        const auto clpx2tfhe_start = Clock::now();
        TFHEpp::CLPX2TLWESIKSanybit<c2tIksP10, c2tIksP21, c2tBkP01, c2tBkP02,
                                    c2tIksP20, numdigit, digit_bits, paired>(
            output, product_ct, ek, sk);
        const auto clpx2tfhe_end = Clock::now();

        const auto lhs_digits = TFHEpp::clpxSymIntDecrypt<P>(lhs_ct, key);
        if (!check_digits<P, validbit>(lhs_digits, lhs_value, "TLWES2CLPXIKS lhs"))
            return false;
        const auto rhs_digits = TFHEpp::clpxSymIntDecrypt<P>(rhs_ct, key);
        if (!check_digits<P, validbit>(rhs_digits, rhs_value, "TLWES2CLPXIKS rhs"))
            return false;

        const auto product_digits = TFHEpp::clpxSymIntDecrypt<P>(product_ct, key);
        const auto product_expected = static_cast<unsigned __int128>(lhs_value) *
                                      static_cast<unsigned __int128>(rhs_value);
        if (!check_digits_u128<P, productbit>(product_digits, product_expected,
                                              "TLWES2CLPXIKS + CLPXMult"))
            return false;

        const auto& output_key =
            sk.key.getIndependent<typename c2tBkP01::targetP>();
        for (int bit = 0; bit < switched_output_bits; bit++) {
            const bool actual = TFHEpp::tlweSymDecrypt<typename c2tBkP01::targetP>(
                output[bit], output_key);
            const bool expected = ((product_expected >> bit) & 1) != 0;
            if (actual != expected) {
                std::cerr << "CLPX2TFHE bit " << bit << " decoded as " << actual
                          << ", expected " << expected << std::endl;
                return false;
            }
        }

        if constexpr (shared) {
            if (!benchmark) {
                // Measure the residue used by the switch, modulo 1/2.
                auto residual = [&](const auto& ct, unsigned __int128 value,
                                    int width, const char* stage) {
                    const auto phase = TFHEpp::trlwePhase<P>(ct, key);
                    long double sum = 0, peak = 0;
                    for (int i = 0; i < width; ++i) {
                        const auto low = value & (~static_cast<unsigned __int128>(0) >> (127 - i));
                        const auto err = std::remainder(
                            std::ldexp(static_cast<long double>(phase[i]), -64) +
                            std::ldexp(static_cast<long double>(low), -i - 2), 0.5L);
                        sum += err * err;
                        peak = std::max(peak, std::abs(err));
                    }
                    std::cout << std::scientific << std::setprecision(8)
                              << stage << " rms=" << std::sqrt(sum / width)
                              << " peak=" << peak << std::endl;
                };
                residual(lhs_ct, lhs_value, 64, "lhs");
                residual(rhs_ct, rhs_value, 64, "rhs");
                residual(product_ct, product_expected, 128, "product");
            }
        }
        if (benchmark && run == 0) continue;
        std::cout << std::fixed << std::setprecision(6)
                  << "run=" << (benchmark ? run : 1)
                  << " forward_ms=" << elapsed_ms(tfhe2clpx_start, tfhe2clpx_end)
                  << " multiplication_ms=" << elapsed_ms(mult_start, mult_end)
                  << " reverse_ms=" << elapsed_ms(clpx2tfhe_start, clpx2tfhe_end)
                  << " total_ms=" << elapsed_ms(tfhe2clpx_start, clpx2tfhe_end)
                  << std::endl;
    }
    return true;
}

}  // namespace

int main(int argc, char** argv)
{
    const bool benchmark = argc == 2 && std::string(argv[1]) == "--benchmark";
    const bool tuned = argc == 2 && std::string(argv[1]) == "--benchmark-tuned";
    const bool pairs = argc == 2 && std::string(argv[1]) == "--benchmark-paired";
    const bool shared = argc == 2 && std::string(argv[1]) == "--benchmark-shared";
    const bool verify = argc == 2 && std::string(argv[1]) == "--check-shared";
    if (argc != 1 && !benchmark && !tuned && !pairs && !shared && !verify) {
        std::cerr << "Usage: clpx_mult [--benchmark|--benchmark-tuned|--benchmark-paired|--benchmark-shared|--check-shared]\n";
        return 2;
    }
    using P = TFHEpp::lvl2param;
    constexpr int validbit = 8;

    TFHEpp::SecretKey sk;
    const auto& key = sk.key.getSubset<P>();
    const auto relinkeyfft = TFHEpp::relinKeyFFTgen<P>(key);

    if (!check_clpx_roundtrip<P, validbit>(2, key)) return 1;
    if (!check_clpx_roundtrip<P, validbit>(3, key)) return 1;

    if (!check_clpx_mult<P, validbit>(2, 3, key, relinkeyfft)) return 1;
    if (!check_clpx_mult<P, validbit>(5, 6, key, relinkeyfft)) return 1;
    if (!check_clpx_mult<P, validbit>(7, 7, key, relinkeyfft)) return 1;

    using ssP = TFHEpp::SS2CLPXlvl2param;
    TFHEpp::EvalKey ss_ek;
    ss_ek.emplaceiksk<TFHEpp::lvl1hparam>(sk);
    ss_ek.emplaceiksk<TFHEpp::lvl21param>(sk);
    ss_ek.emplaceiksk<TFHEpp::lvl2hparam>(sk);
    ss_ek.emplacebkfft<TFHEpp::lvlh1param>(sk);
    if (!shared && !verify) ss_ek.emplacebkfft<TFHEpp::SS2CLPXlvlh2param>(sk);
    ss_ek.emplacebkfft<TFHEpp::CLPX2TFHElvlh2param>(sk);
    const auto ss_key = sk.key.getIndependent<TFHEpp::lvl2param>();
    TFHEpp::AnnihilateKey<ssP> ss_ahk;
    TFHEpp::annihilatekeygen<ssP>(ss_ahk, ss_key);
    const auto ss_relinkeyfft = TFHEpp::relinKeyFFTgen<ssP>(ss_key);

    if (verify) {
        constexpr uint64_t max = ~uint64_t{0}, high = uint64_t{1} << 63;
        constexpr std::pair<uint64_t, uint64_t> inputs[] = {
            {0xfedcba9876543210ULL, 0x123456789abcdef0ULL},
            {0, max}, {max, max}, {high, high}, {1, max},
            {0xaaaaaaaaaaaaaaaaULL, 0x5555555555555555ULL},
            {0x426ac4dc003e6d7aULL, 0x9bb392168f067fd3ULL},
            {0xf8bfef1926b00ac9ULL, 0xc37f8d69d442e42bULL},
            {0xffffffffULL, 0x100000001ULL}};
        for (const auto& [a, b] : inputs) {
            std::cout << "a=" << a << " b=" << b << std::endl;
            if (!check_switched_clpx_mult_with_runtime<24, 2, true, true>(
                    a, b, sk, ss_ek, ss_ahk, ss_key, ss_relinkeyfft))
                return 1;
        }
        std::cout << "Passed" << std::endl;
        return 0;
    }
    if (benchmark || tuned || pairs || shared) {
        const auto evaluate = shared ? check_switched_clpx_mult_with_runtime<24, 2, true, true>
                                    : pairs ? check_switched_clpx_mult_with_runtime<24, 2, true>
                                    : tuned ? check_switched_clpx_mult_with_runtime<24, 2>
                                    : check_switched_clpx_mult_with_runtime<20, 4>;
        std::cout << (shared ? "w=24 paired lanes=8 shared" : pairs ? "w=24 paired" : tuned ? "w=24 digit_bits=2" : "w=20 digit_bits=4")
                  << " warmups=1 runs=5" << std::endl;
        if (!evaluate(
                0xfedcba9876543210ULL, 0x123456789abcdef0ULL, sk, ss_ek,
                ss_ahk, ss_key, ss_relinkeyfft, true))
            return 1;
        std::cout << "Passed" << std::endl;
        return 0;
    }

    if (!check_switched_clpx_mult<8>(2, 3, sk, ss_ek, ss_ahk, ss_key,
                                     ss_relinkeyfft))
        return 1;
    if (!check_switched_clpx_mult<16>((1ULL << 15) - 1, 3, sk, ss_ek, ss_ahk,
                                      ss_key, ss_relinkeyfft))
        return 1;
    if (!check_switched_clpx_mult<32>((1ULL << 31) - 1, 3, sk, ss_ek, ss_ahk,
                                      ss_key, ss_relinkeyfft))
        return 1;
    if (!check_switched_clpx_mult_with_runtime(
            std::numeric_limits<std::uint64_t>::max(),
            std::numeric_limits<std::uint64_t>::max(), sk, ss_ek, ss_ahk,
            ss_key, ss_relinkeyfft))
        return 1;

    std::cout << "Passed" << std::endl;
}
