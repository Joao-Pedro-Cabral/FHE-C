# FHE-C

**A C implementation and experimental optimization framework for Fully Homomorphic Encryption (FHE).**

FHE-C is a C-based project exploring efficient implementations of FHE-related computations, with a focus on low-level optimization, architecture-specific compilation, and performance evaluation across x86 and ARM platforms.

The project includes a modular source structure, configurable build system, testing infrastructure, and tools for profiling and simulation.

---

## Features

- **C implementation** — Low-level implementation designed for performance and experimentation.
- **Multi-architecture support** — Build configurations for x86 and ARM.
- **Architecture-specific optimizations** — Support for SIMD-oriented compilation and hardware-specific instruction sets.
- **Configurable tests** — Select different test programs through the Makefile.
- **Performance analysis** — Integration with Intel VTune and Valgrind.
- **ARM simulation** — Support for running experiments with gem5.
- **Cloud workflow** — Helper targets for transferring files to and connecting to cloud instances.

---

## Repository Structure

```text
FHE-C/
├── gem5/       # gem5 simulation configurations
├── src/        # Core implementation
├── test/       # Test programs
├── utils/      # Utility tools
├── Makefile    # Build, execution and profiling workflows
├── ifft.py    # Python utility
├── ifft_tp.py # Python utility
├── omega5h.py # Python utility
└── roots.py   # Python utility
```

---

## Requirements

### General

- GCC
- GNU Make
- Linux environment recommended

### x86

The default configuration uses:

- AVX2
- FMA
- Native architecture optimization (`-march=native`)

Your processor must support the instruction sets enabled by the compiler flags.

### ARM

The ARM configuration uses:

- AArch64 cross-compilation toolchain (`aarch64-linux-gnu-gcc`)
- ARMv8.2-A
- SIMD and cryptographic instruction extensions


---

## CKKS Data Representation

The CKKS implementation uses three related representations: a complex slot
vector, an encoded plaintext polynomial, and an RLWE ciphertext. The main
interfaces and structures are defined in `src/ckks.h`, `src/vector.h`,
`src/poly.h`, `src/ciphertext.h`, and `src/rlwe.h`.

### Slot vector (`vec_t`)

A slot vector is represented by `vec_t` (`src/vector.h`), which contains two
arrays of `double` values:

- `rel`: real parts of the slots.
- `img`: imaginary parts of the slots.

Together, these arrays represent a vector of complex values. The configured
slot count is `params.n2` (`ckks_params_t` in `src/ckks.h`). CKKS uses the
canonical embedding to map these complex slots to a polynomial; the
implementation performs this mapping with an inverse FFT during encoding and
an FFT during decoding.

### Plaintext (`poly_t`)

A plaintext is represented by `poly_t`, defined in `src/poly.h` as an
`int64_t` array containing `N` polynomial coefficients. It represents an
encoded message in the polynomial ring modulo the scheme's cyclotomic
polynomial.

`ckks_encode` converts a slot vector into this polynomial in two steps:

1. Apply the inverse FFT to the complex slot vector.
2. Scale the result by the CKKS scale factor (Delta) and convert it into the
   polynomial coefficient representation.

The scale used by the encoder is taken from the RNS parameters at the
level 0. `ckks_decode` performs the corresponding coefficient-to-vector
conversion using the scale for the ciphertext's current level, followed by an
FFT. Therefore, the plaintext polynomial stores the scaled, encoded message,
not the original floating-point slot values.

### Ciphertext (`ciphertext_t` / `rlwe_t`)

A CKKS ciphertext is represented by `ciphertext_t` (`src/ciphertext.h`). It
contains:

- `ab`: an `rlwe_t` holding the two ciphertext components.
- `level`: the current modulus-chain level.

The RLWE structure (`src/rlwe.h`) stores the components in `ab.a` and
`ab.b`. Each component is an `rns_t`: an array of `N`-coefficient polynomials,
one polynomial for each active RNS modulus. In other words, the ciphertext
contains two RNS polynomial components, conventionally written as
`(A, B)`.

**Important storage detail: ciphertext polynomial A (`ab.a`) is stored in
the Montgomery format.** The components are maintained in the NTT/RNS
representation used by the implementation's polynomial arithmetic; the
Montgomery representation is part of the internal coefficient representation
and should be respected when inspecting or manipulating the raw `A` data.

At a high level, decryption combines the two components with the secret key
and converts the result back from the NTT representation to recover the
scaled plaintext polynomial (plus the CKKS encryption error). The relevant
implementation is `rlwe_plaintext_encrypt` / `rlwe_plaintext_decrypt` in
`src/rlwe.c`.

---

## Getting Started

### 1. Clone the repository

```bash
git clone https://github.com/Joao-Pedro-Cabral/FHE-C.git
cd FHE-C
```

### 2. Build and run

The default configuration targets x86 and runs the default test:

```bash
make
```

By default, the Makefile selects:

- Architecture: `x86`
- Test: `ckks_test`

### 3. Build without running

```bash
make build
```

### 4. Select a test

Tests can be selected through the `TEST` variable:

```bash
make TEST=ckks_test
```

Replace `ckks_test` with the name of another available test in the `test/` directory.

---

## Build Configurations

### x86

The default target:

```bash
make ARCH=x86
```

Uses GCC with optimization flags including:

```text
-O3
-mavx2
-mfma
-march=native
```

### ARM

To build for ARM:

```bash
make ARCH=arm
```

The build uses the AArch64 cross-compiler by default:

```text
aarch64-linux-gnu-gcc
```

You can override the compiler:

```bash
make ARCH=arm ARM_CC=<your-cross-compiler>
```

---

## Debugging

Compile and run with debug configuration:

```bash
make debug
```

This enables debug-related compiler options and symbols.

---

## Memory Analysis

Run the selected test under Valgrind:

```bash
make valgrind
```

The target enables debug compilation and performs memory leak analysis.

---

## Performance Profiling

### Intel VTune

To profile hotspots with Intel VTune:

```bash
make vtune
```

This target collects hotspot profiling data using VTune and generates a result directory.

---

## ARM Simulation with gem5

FHE-C includes a workflow for running experiments using gem5.

The Makefile expects a gem5 ARM binary and configuration script.

Configure the gem5 path:

```bash
export GEM5_PATH=/path/to/gem5
```

Then run:

```bash
make gem5
```

The gem5 executable and configuration can also be overridden:

```bash
make gem5 GEM5=/path/to/gem5.opt GEM5_CONFIG=/path/to/config.py
```

---

## Cloud Workflow

The Makefile includes helper targets for interacting with a configured Google Cloud VM.

### SSH

```bash
make cloud_ssh
```

### Copy project files

```bash
make cloud_scp
```

These targets assume that Google Cloud CLI is installed and configured, and that the target instance is available.

---

## Cleaning

Remove generated build directories:

```bash
make clean
```

---

## Contributing

Contributions, suggestions, bug reports, and improvements are welcome.

If you'd like to contribute:

1. Fork the repository.
2. Create a feature branch.
3. Implement and test your changes.
4. Submit a pull request.

---

## License

Please refer to the repository for licensing information.