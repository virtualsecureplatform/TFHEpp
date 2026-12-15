# tfhe-rs integer multiplication benchmark

This benchmark compares the TFHE2CLPX `64 x 64 -> 128` pipeline with a
single-threaded TFHE-rs integer multiplication having the same input and output
widths. TFHE-rs `FheUint64` multiplication truncates modulo `2^64`, so the
encrypted inputs are widened to `FheUint128` before multiplication. Both the
widening cost and the 128-bit multiplication cost are reported.

The dependency is pinned to TFHE-rs 1.6.1 (`99ded5fc5222b0ed24f4fc5420e0a04c56b5c88a`).
The Gaussian `2M64` two-message-bit/two-carry-bit parameters are selected to
match the paper's decryption-failure target more closely than TFHE-rs's `2M128`
default. Rayon is restricted to one worker thread.

Run on the same pinned physical core used for TFHEpp:

```sh
git clone --depth 1 --branch tfhe-rs-1.6.1 \
  https://github.com/zama-ai/tfhe-rs.git tfhe-rs
RUSTFLAGS="-C target-cpu=native" RAYON_NUM_THREADS=1 taskset -c 0 cargo +1.91.1 run --locked --release \
  --manifest-path bench-tfhers-integer/Cargo.toml
```

With TFHEpp tests enabled, compare on that same logical CPU after compiling.
Both C++ modes use the input pair in this Rust driver and reuse the encrypted
inputs through one warm-up and five verified runs. Encryption and decryption
are outside all timers. Run the processes sequentially.

```sh
cmake --build build --target clpx_mult
OMP_NUM_THREADS=1 taskset -c 0 build/test/clpx/clpx_mult --benchmark
OMP_NUM_THREADS=1 taskset -c 0 build/test/clpx/clpx_mult --benchmark-tuned
```

The first mode uses w=20 and four-bit HomDecomp digits. The second uses
w=24 and two-bit digits. The output includes both forward switches, CLPX
multiplication with relinearization, the reverse switch and the complete
evaluation time. Running without flags retains the correctness tests.
