# Building, testing and benchmarking SuperLU with pixi

These notes were written while setting up a development environment for this
repository on Linux (x86-64, AMD Ryzen 9 9955HX, 32 threads) on 2026-12-10,
using pixi 0.83.0. The checkout was at commit `a8d98be`.

## TL;DR

```bash
pixi install       # get the toolchain + BLAS from conda-forge into .pixi/
pixi run build     # configures (CMake, Release, Fortran on) and builds into ./build
pixi run test      # runs the CTest suite (24 tests, finishes in < 1 s)
pixi run bench     # ad-hoc factorization benchmark (see below)
```

## Dependencies (pixi)

`pixi.toml` (conda-forge channel, `linux-64`) contains:

| Package            | Purpose                                                            |
|--------------------|--------------------------------------------------------------------|
| `cmake`            | Build system (the project needs CMake >= 3.12)                     |
| `make`, `ninja`    | Build tools for CMake (Makefiles is the default; see the Ninja note) |
| `c-compiler`       | GCC 15.3 from conda-forge                                          |
| `fortran-compiler` | GFortran 15.3, used for the optional Fortran interface/examples    |
| `libblas`          | BLAS. Resolves to the OpenBLAS 0.3.34 (pthreads) variant          |
| `python`           | Only used by the benchmark matrix generator                        |

There are no other required dependencies. Optional extras that we did not
install: METIS (`-DTPL_ENABLE_METISLIB=ON`), Doxygen (`-Denable_doc=ON`) and
MATLAB (`-Denable_matlabmex=ON`).

The pixi environment is in `.pixi/`, which `pixi init` added to `.gitignore`.

## Compiling

The main build system is CMake. There is also a legacy `Makefile` +
`make.inc` system and a minimal `fpm.toml`, but we did not use either.
This is the build the `configure`/`build` pixi tasks run:

```bash
pixi run cmake -B build -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_PREFIX_PATH=$CONDA_PREFIX -Denable_fortran=ON
pixi run cmake --build build -j
```

Notes:

* `-DCMAKE_PREFIX_PATH=$CONDA_PREFIX` makes `find_package(BLAS)` choose the
  pixi OpenBLAS (`.pixi/envs/default/lib/libblas.so`). If CMake finds no BLAS,
  you can pass `-Denable_internal_blaslib=ON` to build the bundled reference
  CBLAS (in `CBLAS/`) instead. This is slower.
* The default is a **static** library (`build/SRC/libsuperlu.a`). Pass
  `-DBUILD_SHARED_LIBS=ON` to build a shared library.
* CMake options (top-level `CMakeLists.txt`): `enable_single`, `enable_double`,
  `enable_complex`, `enable_complex16` (all ON), `enable_examples` (ON),
  `enable_tests` (ON), `enable_fortran` (OFF by default), `enable_doc`,
  `enable_matlabmex`, `enable_internal_blaslib`, `TPL_ENABLE_METISLIB`.
* A full parallel build takes about 2.5 s wall time and produces no compiler
  warnings with GCC 15.3.
* **Fortran:** GFortran (conda-forge `fortran-compiler`) builds the Fortran
  interface (`build/FORTRAN/libsuperlu_fortran.a`) and the examples `dfexm`,
  `zfexm` and `test_omp` without problems. All three run correctly, for example
  `build/FORTRAN/dfexm < EXAMPLE/g20.rua` prints "Factorization succeeded /
  Solve succeeded". Because GFortran worked, we did not try Flang.

> [!WARNING]
> **Ninja + Fortran + static build fails** with
> `ninja: error: build.ninja:...: multiple rules generate FORTRAN/libsuperlu_fortran.a`.
> `FORTRAN/CMakeLists.txt` defines both `superlu_fortran` and
> `superlu_fortran-static` with the same output name. When the build is static,
> both targets produce the same `.a` file. Make accepts this, but Ninja does not.
> Use any of these workarounds: the default Makefiles generator,
> `-DBUILD_SHARED_LIBS=ON` with Ninja (verified: builds, and all tests pass), or
> Ninja without `-Denable_fortran=ON` (verified: builds).

## Running the tests

```bash
pixi run ctest --test-dir build -j --output-on-failure   # or: pixi run test
```

* The tests are in `TESTING/`. There are four driver executables, `s_test`,
  `d_test`, `c_test` and `z_test`, one per precision. They are linked against
  the `matgen` test-matrix generator in `TESTING/MATGEN`.
* `TESTING/CMakeLists.txt` registers 6 CTest cases per precision, 24 in total:
  * `LA` tests: generated LAPACK-style test matrices with `-n 9` and `-n 19`.
  * `SP` tests: a sparse matrix read from `EXAMPLE/g20.rua` (real) or
    `EXAMPLE/cg20.cua` (complex).
  * Each test runs with `-s 2` (2 right-hand sides) and with both `-l 0`
    (SuperLU allocates its own memory) and `-l 10000000` (a user-supplied
    work array).
* A driver returns exit status 0 only if every check passed the residual
  threshold, for example "All tests for DGE driver passed the threshold
  (1158 tests run)".
* Result: **24/24 tests passed** in about 0.25 s.
* You can also run a driver directly: `build/TESTING/d_test -t LA -n 19 -s 2 -l 0`.
* CI (`.github/workflows/test.yml`) runs the same `cmake -B build && cmake
  --build build && ctest` steps. It does this with clang, with an
  ASan/UBSan Debug build, with an extended build (`-Denable_doc=on
  -Denable_fortran=on`), and on Windows/macOS.

Running the examples is a useful smoke test (see `EXAMPLE/README`). The
binaries are in `build/EXAMPLE/`:

```bash
build/EXAMPLE/superlu_example                    # 5x5 example from the Users' Guide
build/EXAMPLE/dlinsolx  < EXAMPLE/g20.rua        # expert driver dgssvx
build/EXAMPLE/zlinsolx  < EXAMPLE/cg20.cua
build/EXAMPLE/ditersol -h < EXAMPLE/g20.rua      # ILU-preconditioned GMRES
```

## Benchmarks

**The repository has no benchmark suite**: no benchmark directory, no CMake
target and no CI job. The closest thing is the example drivers in `EXAMPLE/`
(`*linsolx*`). They print performance statistics after each solve: factor and
solve time, flop counts, Mflop/s, fill ratio and memory use. The bundled
matrices (`g20.rua`, 400x400) are too small to time meaningfully.

To get usable numbers, this branch adds a small ad-hoc benchmark in
`benchmarks/`:

* `benchmarks/gen_laplace_hb.py K` writes a K x K grid 2D 5-point Laplacian
  (n = K^2) in Harwell-Boeing `RUA` format. It has a small convection term,
  which makes the matrix unsymmetric.
* `benchmarks/run.sh` generates K = 100, 200 and 400 and runs
  `build/EXAMPLE/dlinsolx` (dgssvx with default options: COLAMD ordering,
  equilibration, condition number estimate and iterative refinement) on each
  matrix. You can override the sizes with `SIZES="..."`.

```bash
pixi run bench
```

Results (Release build, GCC 15.3, OpenBLAS 0.3.34 pthreads, default thread
count). Timings vary by roughly ±30% from run to run:

| Grid    | n       | nnz(A)  | Fill ratio | L\U memory | Factor time | Factor Gflop/s | Solve time |
|---------|---------|---------|------------|------------|-------------|----------------|------------|
| 100x100 | 10,000  | 49,600  | 14.2       | 7.1 MB     | 0.03–0.05 s | 0.9–1.5        | 0.0007 s   |
| 200x200 | 40,000  | 199,200 | 18.6       | 37 MB      | 0.085 s     | 5.7–5.8        | 0.004 s    |
| 400x400 | 160,000 | 798,400 | 23.2       | 184 MB     | 0.42–0.48 s | 9.2–10.4       | 0.019–0.023 s |

All runs reported `info 0` and a backward error near machine precision.
SuperLU is sequential, so the higher Gflop/s on larger problems comes from the
supernodal BLAS-3 kernels, which run in (multithreaded) OpenBLAS. Set
`OPENBLAS_NUM_THREADS=1` to get single-threaded numbers.
