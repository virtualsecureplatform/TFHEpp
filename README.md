[![Test](https://github.com/virtualsecureplatform/TFHEpp/actions/workflows/test.yml/badge.svg)](https://github.com/virtualsecureplatform/TFHEpp/actions/workflows/test.yml)
# TFHEpp
TFHEpp is a full scratched pure C++ version of TFHE. TFHEpp is slightly(about 10%) faster than the original [TFHE implementation](https://github.com/tfhe/tfhe). In addition to that, THFEpp supports [Circuit Bootstrapping](https://eprint.iacr.org/2018/421), [Programable Boootstrapping many LUT](https://eprint.iacr.org/2021/729), Partial Key([Klemsa's version](https://eprint.iacr.org/2021/634), [Zama's version](https://eprint.iacr.org/2023/979) . Named as subset key in the code), [Modified Chen's Packing](https://eprint.iacr.org/2024/1318) (We call it as annihilate key switching in our code), [mean compensation in rounding noises](https://eprint.iacr.org/2025/809), [Double Decomposition](https://eprint.iacr.org/2023/771) (bivariate polynomial representation) with 128-bit Torus support, and block-binary key parameters and block-binary blind rotation based on ["Faster TFHE Bootstrapping with Block Binary Keys"](https://eprint.iacr.org/2023/958).
We also include partial support for B/FV, written in include/bfv/bfv++.hpp. For the implementation of the Modified Chen's Packing, we also used the idea of [dividing TRLWE at each recursion](https://eprint.iacr.org/2025/1088), though I developed that independently.
Experimental Gentry–Lee complex matrix FHE and low-depth SHIP bootstrapping are available in `include/gl/`; see `docs/GL.md` for the Double Decomposition design, API, parameter-capacity warning, and current performance limitations.
TFHEpp depends on AVX2 because we use SPQLIOS FMA. If you want to run TFHEpp without AVX2, see the spqlios++ branch. It includes a pure C++ implementation of SPQLIOS as a header-only library, but it is slow. 

# Supported Compiler

This code includes UTF-8 identifiers like α, using `extern template`, and std::make_unique_for_overwrite. Therefore, GCC11 or later and Clang16 or later are primarily supported compilers. 

# Parameter
The default parameter (128bit.hpp) is 128-bit security. Please add -DUSE_80BIT_SECURITY=ON to use a faster but less secure parameter.
The fastest parameter with 128-bit security is concrete.hpp. Please add -DUSE_CONCRETE=ON to use a faster parameter. 
If you need your own parameter, please modify the files under include/params/ or add your own hpp and add change the macro definition in include/param.hpp. 

## Ternary Key
As you will see in the files under include/params, we use a ternary key for lvl1 or higher-level parameters. 

# FFTW3 Support
Some environments that do not support AVX2 cannot use spqlios. Instead of spqlios, TFHEpp can use fftw3.
To use fftw3,  install `libfftw3-dev` and add `-DUSE_FFTW3=ON` to the compile option.

# Third-party libraries
Codes under thirdparties directory contain third-party libraries, Randen, BLAKE3, Cereal, and SPQLIOS. See the corresponding directory to check the licenses.

## Randen
Previous (till Version 9 in release tags) TFHEpp uses this as a Cryptographically Secure Pseudo-Random Number Generator (CSPRNG). Original repository is [here](https://github.com/google/randen).
I just removed some unnecessary codes, with no modification. 
This is now deprecated. To use this, set `-DUSE_BLAKE3=OFF -DUSE_RANDEN=ON` explicitly. 

## BLAKE3
This is used as another CSPRNG implementation using its eXtended Output Function (XOF) mode. Because Randen is not peer-reviewed algorithm and BLAKE3 is now bit faster than RANDEN, we are now using this as a default CSPRNG. 
FYI, CRYSTAL-Kyber is using SHA-3's XOF as a CSPRNG generator. We are currently not implemening this because it is slow. 
Micorosft SEAL implements BLAKE2 as one of the supported CSPRNGs. 

## Cereal
cereal is a header-only C++11 serialization library. TFHEpp uses this to export ciphertexts and keys. Cereal is treated by the git submodule.

## SPQLIOS
SPQLIOS is the FFT library using AVX2 dedicated to the ring R\[X\]/(X^N+1) for N a power of 2. These codes come from [experimental-tfhe](https://github.com/tfhe/experimental-tfhe/tree/master/circuit-bootstrapping/src/spqlios). We just renamed instances to adapt to our codes.

## SPQLIOS-AVX512
This AVX512 version of SPQLIOS developed in [MOSFHET](https://github.com/antoniocgj/MOSFHET). I confirmed this is faster than SPQLIOS on Intel i5-11400 and AMD Ryzen 7700X. 

## SPQlios-Arithmetic
[SPQlios Arithmetic](https://github.com/tfhe/spqlios-arithmetic) seems to be the successor of SPQLIOS. Currently, only FFT is supported. 

## FFTW3
[FFTW](https://www.fftw.org/) is one of the most famous FFT libraries. 

**CAUTION**: REDISTRIBUTING BINARY WHICH DEPENDS ON FFTW3 MEANS YOU AGREED WITH GPLv3 OR LATER.

## MKL
Intel MKL is the library provided by Intel and including FFTW compatible interface for FFT.
We assume to install MKL by [this procedure](https://www.intel.com/content/www/us/en/developer/articles/guide/installing-free-libraries-and-python-apt-repo.html) and already ran `source /opt/intel/mkl/bin/mklvars.sh`.

Add `-DUSE_MKL` to the CMake option to use MKL

### FFTW3 API
To use this, you have to also add `-DUSE_FFTW3`.

### Native API
Instead of FFTW3 API, I also added native API version. This will be enabled if `-DUSE_FFTW3` is not specified with `-DUSE_MKL`.

## concrete-fft
concrete-fft is the pure Rust FFT library developed by Zama.ai. This can be enabled by `-DUSE_CONCRETE_FFT`.

## spqliox_aarch64
spqliox_aarch64 is the FFT library for aarch64 forked from SPQLIOS.
This is slightly faster than FFTW3(average 1ms).
This library requires [xbyak_aarch64](https://github.com/fujitsu/xbyak_aarch64), and
to use this library, add `-DUSE_SPQLIOX_AARCH64=on` to the CMake option.

<center>

| FFTW3    | spqliox_aarch64 |
| :------: | :-------------: |
| 15.801ms | 14.368ms        |

</center>

## HEXL

[HEXL](https://github.com/intel/hexl.git) is the NTT library optimized for AVX512. 
To use this library, add `-DUSE_HEXL=on` to the CMake option.

# Speed Test

Following Code measure how many time homomorphic NAND takes on your computer with TFHEpp. 
```
git clone https://github.com/virtualsecureplatform/TFHEpp
cd TFHEpp
mkdir build
cd build
cmake .. -DENABLE_TEST=ON
make
ulimit -s unlimited
./test/tfhe/nand
```

If you want to run semantically equivalent test on original TFHE, run below code.
```
git clone https://github.com/tfhe/tfhe.git --recursive
cd tfhe
mkdir build
cd build
cmake ../src -DENABLE_TESTS=on -DENABLE_NAYUKI_PORTABLE=off -DENABLE_NAYUKI_AVX=off -DENABLE_SPQLIOS_AVX=off -DENABLE_SPQLIOS_FMA=on -DCMAKE_BUILD_TYPE=optim
make
./test/test-gate-bootstrapping-spqlios-fma
```

If you have Docker on your system, this will do above on docker.

```
git clone https://github.com/virtualsecureplatform/TFHEpp
cd TFHEpp
docker build -t tfheppbench .
```

This is for TFHE-10ms. Because TFHE-10ms only supports 80-bit security parameter, this is not included in Dockerfile
```
git clone https://github.com/virtualsecureplatform/tfhe-10ms.git --recursive
cd tfhe-10ms
mkdir build
cd build
cmake ../src -DENABLE_TESTS=on -DENABLE_NAYUKI_PORTABLE=off -DENABLE_NAYUKI_AVX=off -DENABLE_SPQLIOS_AVX=off -DENABLE_SPQLIOS_FMA=on -DCMAKE_BUILD_TYPE=optim
make
./test/test-bootstrapping-fft-spqlios-fma 
```

# Comparison with tfhe-rs

TFHEpp can be benchmarked directly against [tfhe-rs](https://github.com/zama-ai/tfhe-rs) using
identical parameters (`DEFAULT_PARAMETERS`, 132-bit security, boolean API).

## Parameter set

Both sides use exactly the same parameters:

| Parameter | Value | Description |
|:---:|:---:|:---|
| `n` | 805 | LWE dimension |
| `k` | 3 | GLWE dimension |
| `N` | 512 | Polynomial size |
| `pbs_level` | 2 | PBS decomposition levels |
| `pbs_base_log` | 10 | PBS decomposition log-base |
| `ks_level` | 5 | Key-switch decomposition levels |
| `ks_base_log` | 3 | Key-switch decomposition log-base |

On TFHEpp's side, enable these with `-DUSE_TFHE_RS=ON`.
The operation benchmarked is one boolean NAND gate (linear combination + PBS + key switch).
Both sides run single-threaded (tfhe-rs Rayon pool pinned to 1 thread via `ThreadPoolBuilder`).

## Results

Measured with `taskset -c 0` on Ubuntu 24.04, single-threaded.
On AMD Ryzen 9 9950X3D, core 0 belongs to the CCD with 3D V-Cache (96 MB L3).
Pin the benchmark to a V-Cache core for best and most stable results.

**CPU**: AMD Ryzen 9 9950X3D 16-Core Processor (max 5752 MHz)

| Phase | TFHEpp | tfhe-rs |
|:---:|:---:|:---:|
| **Blind Rotate (BR)** | **4.50 ms** | 5.06 ms |
| **Identity Key Switch (IKS)** | 0.51 ms | **0.32 ms** |
| **NAND gate (end-to-end)** | 5.99 ms | **5.82 ms** |

TFHEpp's BR is ~11% faster than tfhe-rs.
The IKS phase accounts for most of the end-to-end difference (~1.6x faster in tfhe-rs).

### Full-width integer multiplication

The `bench-tfhers-integer` artifact compares the TFHE2CLPX
`64 x 64 -> 128` pipeline against TFHE-rs 1.6.1 on one pinned physical core.
It widens encrypted `FheUint64` inputs to `FheUint128` before multiplication so
that TFHE-rs returns the full product instead of reducing it modulo `2^64`.
See `bench-tfhers-integer/README.md` for the pinned parameters and commands.

### CLPX forward conversion

Use `TLWES2CLPXIKS` for ordinary TFHE bits with signed amplitudes of 1/8.
For little-endian pairs with signed amplitudes of 1/16 for the low bit
and 1/8 for the high bit, include `<clpx/radix4.hpp>` and call
`TLWESRadix4ToCLPX`. Both functions are available in the same build.
The caller must choose the function matching the ciphertext encoding.

### Experimental depth-two CLPX conversion

`TLWES2CLPXDepth2` accepts ordinary little-endian Boolean ciphertexts at
amplitude 1/8. It uses a 31-place window and one eight-output rotation per
bit. Seven lanes cover four places each and the last lane covers three.
Callers select this function directly. The existing switches and the
serialized `EvalKey` layout are unchanged.

The example uses the 128-bit family (`USE_BLOCK_BINARY=OFF`), interleaved
SPQLIOS and unbundled keys. The rotation key uses nine five-bit levels,
each split into two 32-bit limbs with nearest-integer inverse FFT rounding.
It occupies 855 MiB. Allocate it on the heap and retain it separately from
`EvalKey`. Generate packing and relinearization keys with the eight-level
six-bit ring parameters below.

```cpp
#include <tfhe++.hpp>
#include <clpx/depth2.hpp>
#include <clpx/prefix.hpp>

using namespace TFHEpp;
using Ring = CLPXDepth2lvl2param;
using Rotation = CLPXDepth2lvlh2param;

std::vector<TLWE<lvl1param>> example(
    const SecretKey& sk,
    const std::array<std::vector<TLWE<lvl1param>>, 4>& inputs)
{
    // Key setup, once per secret key.
    EvalKey ek;
    ek.emplaceiksk<lvl1hparam>(sk);
    ek.emplaceiksk<lvl21param>(sk);
    ek.emplacebkfft<lvlh1param>(sk);
    auto bk = std::make_unique_for_overwrite<BootstrappingKeyFFT<Rotation>>();
    bkfftgen<Rotation>(*bk, sk);
    const auto high = sk.key.getIndependent<lvl2param>();
    AnnihilateKey<Ring> ahk;
    annihilatekeygen<Ring>(ahk, high);
    auto rk = relinKeyFFTgen<Ring>(high);

    // Evaluate four encrypted 64-bit inputs, each a vector of 64 lvl1 bits.
    std::array<TRLWE<Ring>, 4> x;
    for (int i = 0; i < 4; ++i)
        TLWES2CLPXDepth2(x[i], inputs[i], ahk, ek.getiksk<lvl1hparam>(), *bk);
    TRLWE<Ring> ab, cd, product;
    CLPXMult<Ring>(ab, x[0], x[1], rk);
    CLPXMult<Ring>(cd, x[2], x[3], rk);
    CLPXMult<Ring>(product, ab, cd, rk);
    std::vector<TLWE<lvl1param>> bits(256);
    CLPXPrefixTwoBitFeedbackToTLWES<lvl21param, lvl1hparam, lvlh1param>(
        bits, product, ek);
    return bits;
}
```

For the optional 45/40 layout, include `<clpx/depth2_body40.hpp>`.
Replace the rotation key setup and the forward loop in the example with

```cpp
CLPXDepth2Body40Key mixed(sk);  // Generate once and retain for reuse.
for (int i = 0; i < 4; ++i)
    TLWES2CLPXDepth2Body40(x[i], inputs[i], ahk,
                           ek.getiksk<lvl1hparam>(), mixed);
```

The mask retains nine five-bit digits. The body uses four five-bit
digits followed by five four-bit digits. This reduces the predicted
lookup RMS by 7.4% in the tested 128-bit family, with the same number of
rotations and key rows. The mixed key owns its 855 MiB array on the
heap and uses different body gadget weights. It must be generated
separately. Packing, multiplication and reversal use the same keys as
in the example. Neither switch needs a build option to select its layout.

The forward input must contain 1 through 2018 bits to fit the ring.
The depth-two experiments use 64-bit factors. The two-sign reverse
switch doubles the internal error when restoring the Boolean amplitude.
The experiments do not establish an unconditional failure bound.

Build and run the encrypted regression with

```bash
cmake -S . -B build-clpx -DENABLE_TEST=ON -DUSE_BLOCK_BINARY=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build-clpx --target clpx_depth2
./build-clpx/test/clpx/clpx_depth2
```

## Reproducing locally

```bash
git clone --recurse-submodules https://github.com/virtualsecureplatform/TFHEpp
cd TFHEpp
mkdir build && cd build
cmake .. -DUSE_TFHE_RS=ON -DENABLE_TEST=ON
make -j$(nproc) pbs_tfhers
taskset -c 0 ./test/tfhe/pbs_tfhers
```

### Apptainer

Requires Apptainer and internet access to clone tfhe-rs and pull the Ubuntu 24.04 image.

```bash
git clone --recurse-submodules https://github.com/virtualsecureplatform/TFHEpp
cd TFHEpp
apptainer build compare-tfhers.sif compare-tfhers.def
taskset -c 0 apptainer run compare-tfhers.sif
```

## CI

The comparison runs automatically on every push via
[`.github/workflows/compare-tfhers.yml`](.github/workflows/compare-tfhers.yml)
using an Ubuntu 26.04 container.

# Theory

Here is the slides (in japanese).
https://nindanaoto.github.io/

# Contribution
Scheme Switching between TFHE and CLPX is contributed by Toshi Nagai, a former Master student graduated from the same lab.

# Citation

For the people who want to cite this library directly (may be in addition to [VSP paper](https://www.usenix.org/conference/usenixsecurity21/presentation/matsuoka)), I give a below example of bibtex citation.

```
@misc{TFHEpp,
	author = {Kotaro Matsuoka},
	title = {{TFHEpp: pure C++ implementation of TFHE cryptosystem}},
  	year = {2020},
	howpublished = {\url{https://github.com/virtualsecureplatform/TFHEpp}}
}
```
