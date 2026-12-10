# Translating SuperLU to Fortran

This document is the plan and the rulebook for porting the SuperLU library
(`SRC/`) from C to modern Fortran. Every agent or contributor working on the
port must follow it.

## Goals and scope

* **Phase 1 (current): serial CPU library, double precision plus the
  precision-independent code.** That means every file listed in the
  `sources` list (the shared part) and in the `enable_double` list of
  `SRC/CMakeLists.txt`. This includes ILU (`ilu_d*`, `dgsitrf`, `dgsisx`),
  COLAMD, MMD and MC64.
* Phase 2: single, complex and double-complex precision, generated from the
  same templates.
* Later, optionally: port the `TESTING/` drivers and `MATGEN` to Fortran.
* Out of scope: MATLAB and Doxygen. The `FORTRAN/` directory is the old
  Fortran-to-C wrapper and stays as it is. `CBLAS/` remains a C fallback BLAS
  (`enable_internal_blaslib`).

**Acceptance criterion:** the existing, unmodified C test suite (`ctest`, 24
tests), the C examples in `EXAMPLE/` and the port-specific comparison harness
(see "Verification") all pass when they link against the Fortran
implementation.

## Key design decision: keep the C ABI exactly

The Fortran library exports **exactly the same symbols, with the same
signatures and struct layouts, as the C library.** Every public C function
becomes a Fortran procedure with `bind(C, name="<c name>")`. Every C struct
in `supermatrix.h`, `slu_util.h` and `slu_ddefs.h` becomes a `bind(C)`
derived type.

As a result:

1. The C headers in `SRC/` remain the public C API, unchanged.
2. The C test drivers, examples and user code link against the Fortran
   library without any change.
3. **The port can be done one file at a time.** Every C file `foo.c` can be
   replaced by `foo.f90` independently, while the rest of the library is
   still in C. The full test suite checks every single replacement. Mixed
   C/Fortran builds are the normal state throughout phase 1.

## Layout

```
SRC/fortran/
  SelectFortranSources.cmake -> automatic per-file C-to-Fortran replacement
  superlu_config.f90.in      -> configured by CMake: index/blasint bits, HAVE_METIS, USE_VENDOR_BLAS
  superlu_kinds.f90          -> dp, sp, int_t, blasint kinds
  superlu_types.f90          -> bind(C) derived types + enum/macro constants (module superlu_types)
  superlu_api.f90.in         -> configured into module superlu_api: bind(C) interfaces for all
                                public shared + double-precision functions
  superlu_blas.f90           -> bind(C) interfaces to Fortran-77 BLAS symbols (dgemm_, dtrsv_, ...)
  superlu_libc.f90           -> libc_* interfaces, slu_print/slu_eprint, NL, C-string helpers
  superlu_fmt.f90            -> printf-compatible formatting: fmt_d, fmt_e, fmt_f, fmt_g, fmt_s
  <name>.f90                 -> translation of shared SRC/<name>.c (one file per C file)
  templates/x<name>.fypp     -> precision templates; generate d<name>.f90 (phase 1: d only)
  templates/ilu_x<name>.fypp -> ILU precision templates; generate ilu_d<name>.f90
port_tests/                  -> comparison harness (compare.sh), layout_check, fmt_check, coverage drivers
```

### How to add a translated file

You never need to edit `CMakeLists.txt` or `SRC/CMakeLists.txt`. Just add:
* `SRC/fortran/<name>.f90` for any precision-independent file `SRC/<name>.c`, OR
* `SRC/fortran/templates/x<rest>.fypp` for `SRC/d<rest>.c`, OR
* `SRC/fortran/templates/ilu_x<rest>.fypp` for `SRC/ilu_d<rest>.c`.

`SelectFortranSources.cmake` picks it up automatically on the next configure.
Template variables defined by fypp: `P` (`'d'`), `T` (`'real(dp)'`), `K` (`'dp'`), `CMPLX` (`False`).

### Printing and BLAS idioms

* **Printing:** use `call slu_print("..." // NL)` (from `superlu_libc`) and `fmt_d`/`fmt_e`/`fmt_f`/`fmt_g`/`fmt_s` (from `superlu_fmt`) so stdout interleaving and formatting match C `printf` identically. Use `slu_eprint` for stderr.
* **BLAS:** `use superlu_blas, only: dgemm, dtrsv, ...` and pass `integer(blasint)` arguments and array elements (`lusup(luptr)`) for C's `&lusup[luptr]`.
* **0-based pointers:**
  ```fortran
  real(dp), pointer :: a(:)
  call c_f_pointer(cptr, a, [n])
  a(0:n-1) => a
  ```
* **Verification:** run `pixi run compare` (or `pixi run bash port_tests/compare.sh`). It builds `build-ref` (C), `build-f` (Fortran), and both internal-CBLAS variants, runs `ctest` (26 tests including `layout_check` and `fmt_check`), and diffs 106 test/example/coverage cases.

## Rules for translators

1. **One Fortran file per C file.** It defines the same set of external
   symbols as the C file, no more and no fewer. Static libraries pull in
   whole object files, and users or tests override individual symbols:
   `TESTING/sp_ienv.c`, for example, overrides the library's `sp_ienv`.
   Static (file-local) C helpers become private module procedures or
   internal procedures.
2. **Public functions are external procedures with `bind(C, name=...)`.**
   They are not module procedures. Their interfaces are declared once, in
   `module superlu_api`. Callers write `use superlu_api, only: <names>`.
   Because a procedure must not import its own interface, `only:` lists are
   **mandatory** everywhere.
3. **Signatures mirror the C prototype exactly:**
   * scalars passed by value in C get `value`
   * `T *` arrays become `T :: x(*)`
   * struct pointers become `type(SuperMatrix) :: A`
   * output pointers that receive malloc'ed memory (`double **a`) become
     `type(c_ptr) :: a`
   * `char *` becomes `character(kind=c_char) :: s(*)`
   * `FILE *` becomes `type(c_ptr), value`
   * C `int` maps to `integer(c_int)`, `int_t` to `integer(int_t)`, and
     enums to `integer(c_int)`
4. **Memory that can cross the API boundary must come from `superlu_malloc`
   and `superlu_free`**, which wrap libc `malloc`/`free`. Callers in C free it
   with `SUPERLU_FREE`, and `Destroy_*` frees it in turn. To use such memory
   in Fortran, call `c_f_pointer`. Purely internal scratch arrays may be
   Fortran `allocatable`.
5. **Preserve floating-point operation order** so that results are bitwise
   identical to the C build wherever that is achievable. Do not
   "simplify" expressions algebraically, and do not use array intrinsics
   (for example `sum`) in place of explicit loops when the order matters.
   Compile with the same flags as C, and never with `-ffast-math`.
6. **Indexing:** keep the C 0-based index values in all arrays shared with C
   (`asub`, `xa`, `perm_c`, `xlsub`, ...). These are data, not Fortran
   subscripts. For arrays you access in Fortran, declare a 0-based lower bound
   (`real(dp), pointer :: a(:)` via
   `c_f_pointer(..., a, [n])` and then `a(0:) => a`, or `x(0:*)`) so the code
   reads like the C code. Do not shift index values.
7. **BLAS — must match the C version exactly** (needed so that C vs Fortran
   performance benchmarks are fair): every BLAS call the C code makes
   (same routine, same arguments, same transpose/uplo/diag flags, same
   sizes, same place in the algorithm) must be made identically from Fortran,
   against the same BLAS library (the pixi OpenBLAS). Do not add, remove,
   merge, or replace BLAS calls with loops or intrinsics (`matmul`,
   `dot_product`), and do not replace SuperLU's own hand-written kernels
   (e.g. `dlsolve`, `dmatvec` in `dmyblas2.c`) with BLAS or vice versa.
   Call BLAS directly from Fortran (`call dgemm(...)`,
   `call dtrsv(...)`) with `integer(blasint)` arguments. Handle `#ifdef
   USE_VENDOR_BLAS` / `#else` the same way the C build is configured: vendor
   BLAS is always defined in CMake builds, including the internal CBLAS
   fallback, which provides the same Fortran symbols.
8. **Printing:** use `write(output_unit, '(...)')` and match the C `printf`
   text and number formatting as closely as practical. Call
   `flush(output_unit)` after each diagnostic print, so the output
   interleaves correctly with C `stdout` (the harness runs C with line
   buffering). The comparison harness compares output case-insensitively.
9. **Global or static state** in C (for example in `dmemory.c`) becomes
   private module variables with `save` in the file's own module.
10. **Precision templates** (`templates/x*.fypp`, processed by `fypp`)
    contain the precision-dependent files. Use `${P}$` for the prefix
    letter, `${T}$` for the type (`real(dp)`) and `${K}$` for the kind. Code
    where real and complex semantics differ goes in
    `#:if CMPLX ... #:else ... #:endif`. In phase 1 the complex branch may be
    `#:stop "TODO complex"`, since only `d` is generated. Precision-independent
    files are plain `.f90`.
11. **No behavior changes and no bug fixes during translation.** If you find
    a bug in the C code, reproduce it faithfully, add a `! NOTE(port):`
    comment and report it.
12. Keep the C doc comments in condensed form at the top of each routine.
13. **Readable and simple first; optimize later.** Phase 1 is about
    correctness. Write straightforward, readable Fortran that mirrors the C
    algorithm: plain loops, clear names, no clever tricks or premature
    optimization. The code will later be optimized (together with LFortran's
    optimizations) to beat the C version, so stick to plain, simple modern
    Fortran: simple modules, `iso_c_binding`, `bind(C)`, allocatables and
    pointers are fine. Simplicity and readability come first. Avoid OOP
    (type-bound procedures, polymorphism; LFortran supports them, but we
    avoid them for performance and simplicity), submodules (just use simple
    modules), parameterized derived types, coarrays, `block` gymnastics and
    heavy preprocessor magic beyond the fypp precision placeholders.

## Build integration

* The top-level `project()` enables C and Fortran. The CMake option
  `enable_fortran_impl` (default ON) decides, for each entry in the source
  lists, which implementation is used: `SRC/fortran/<name>.f90` (or the
  generated version of `templates/x<name>.fypp`) if it exists, or
  `SRC/<name>.c` otherwise. With `-Denable_fortran_impl=OFF` you get the
  pure-C reference build from the same tree.
* `fypp` and `python` come from pixi.

## Verification

1. `ctest` on the Fortran-implementation build. All 24 tests must pass.
2. `port_tests/compare.sh` builds the C reference (`build-ref`,
   `enable_fortran_impl=OFF`) and the Fortran build. It then runs all
   double-precision examples, `d_test` with extra argument combinations, and
   extra coverage drivers. The coverage drivers exercise the matrix readers,
   every `permc_spec` ordering, MC64 (`dldperm` jobs), ILU options,
   `dgscon` and the equilibration paths. Outputs are diffed after
   normalization (timing lines removed, compared case-insensitively). The
   expectation is identical numerical output.
3. The ASan/UBSan build from CI must also pass on the C test suite.

## Phase 1 work packages

| WP | Content | Approx. C lines |
|----|---------|-----------------|
| 0  | Infrastructure: CMake, fypp, kinds/types/api/libc modules, harness and coverage drivers, pilot files (`superlu_timer`, `dmach`, `input_error`, `qselect`) | n/a |
| A  | memory and utilities: `memory`, `util`, `sp_ienv`, `dmemory`, `dutil` | 2.1k |
| B  | orderings and trees: `get_perm_c`, `mmd`, `colamd`, `sp_coletree`, `sp_preorder`, `relax_snode`, `heap_relax_snode`, `mark_relax` | 6.1k |
| C  | MC64: `mc64ad`, `dldperm` | 2.8k |
| D  | LU kernels: `dgstrf`, `dsnode_dfs/bmod`, `dpanel_dfs/bmod`, `dcolumn_dfs/bmod`, `dcopy_to_ucol`, `dpivotL`, `dpruneL`, `dmyblas2` | 2.7k |
| E  | drivers and solve: `dgssv`, `dgssvx`, `dgstrs`, `dgsrfs`, `dgscon`, `dlacon2`, `dlangs`, `dgsequ`, `dlaqgs`, `dpivotgrowth`, `dsp_blas2/3`, `dGetDiagU` | 3.6k |
| F  | ILU: `dgsitrf`, `dgsisx`, `ilu_d*`, `ilu_relax_snode`, `ilu_heap_relax_snode`, `ddiagonal` | 3.0k |
| G  | I/O: `dreadhb`, `dreadrb`, `dreadtriple`, `dreadMM` (read with libc `fgets` through `superlu_libc`, parse with internal `read`) | 1.1k |

WP0 is done first. WPs A–G then run in parallel, each in its own working
copy and branch. The coordinator merges them one at a time, runs the full
verification after each merge, and reviews the code.

## Status

See the table at the end of this file, which is updated as WPs land.

| WP | Status | Commit |
|----|--------|--------|
| 0  | done (4 pilots + infra + harness) | `4b77d2a` |
| A  | done (5 files: memory & util) | `a4db167` |
| B  | done (8 files: orderings & trees) | `d85fd14` |
| C  | done (2 files: MC64) | `f7bab3d` |
| D  | done (11 files: LU kernels) | `9ec9bcd` |
| E  | done (13 files: drivers & solve) | `ebe0d11` |
| F  | done (11 files: ILU & diagonal) | `e175345` |
| G  | done (4 files: matrix I/O) | `1e0c470` |

### Phase 1 verification summary

All **58 / 58** shared and double-precision `SRC/` files are translated to Fortran:

* `pixi run compare` (`port_tests/compare.sh`):
  * `ctest` (build-f): **26/26 passed** (24 SuperLU CTest cases + `layout_check` + `fmt_check`)
  * Output diff (`build-ref` vs `build-f`, both vendor OpenBLAS and internal CBLAS): **106/106 cases bit-identical (0 diffs)**
* Double-only pure-Fortran build (`-Denable_single=OFF -Denable_complex=OFF -Denable_complex16=OFF -Denable_examples=OFF -Denable_fortran_impl=ON`): **0 C objects, 65 Fortran objects** in `libsuperlu.a`; 8/8 `ctest` passed.
* Shared library build (`-DBUILD_SHARED_LIBS=ON`): **26/26 `ctest` passed**.
* ASan + UBSan Debug build: **26/26 `ctest` passed** with zero sanitizer errors.
* Single-core baseline benchmark (`OPENBLAS_NUM_THREADS=1 pixi run bench-compare`, unoptimized first-pass Fortran vs C):

  | Grid | n | Factor C (s) | Factor F (s) | F/C | Solve C (s) | Solve F (s) | F/C |
  |------|---|--------------|--------------|-----|-------------|-------------|-----|
  | 100×100 | 10,000 | 0.01197 | 0.01267 | 1.06 | 0.0005 | 0.0005 | 1.00 |
  | 200×200 | 40,000 | 0.07101 | 0.07279 | 1.03 | 0.0039 | 0.0032 | 0.82 |
  | 400×400 | 160,000 | 0.44826 | 0.46186 | 1.03 | 0.0198 | 0.0194 | 0.98 |

### LFortran bring-up and optimization

Tested with LFortran 0.69.0 (`/home/ondrej/repos/lfortran-25`, branch `superlu-perf`, LLVM 11.1.0) using `--separate-compilation --legacy-array-sections`:

* **Correctness (default mode):** **26/26 CTest passed**, **53/53 compare cases bit-identical** against C (`build-ref`). LFortran's runtime bounds checker caught a `c_f_pointer` length bug in `xpivotgrowth.fypp` for singular matrices, which was fixed.
* **`--fast --no-fast-math`:** **26/26 CTest passed**, **53/53 compare cases bit-identical**.
* **`--fast`:** **25/26 CTest passed** (all 24 SuperLU tests + `port_layout_check` pass; only `port_fmt_check` fails on `inf`/`nan` under fast-math, matching GFortran `-O3 -march=native -ffast-math`).
* **Compiler optimizations added to LFortran (`superlu-perf`):**
  1. `e2a3299b80` — `codegen/llvm_utils.cpp`: restrict `known_underalignment` to `AllocaInst` and `GlobalVariable` so normal heap pointers, loaded data pointers, and dummy arguments keep natural ABI alignment instead of `align 1`.
  2. `f81c398ae2` — `pass/pass_array_by_data.cpp`: allow required `contiguous` pointer arguments (e.g. `c_f_pointer` targets in `colamd.f90`) in `can_edit_call` so host calls dispatch to the specialized raw-pointer clone.
  * Verified: 412/412 `test_lfortran` unit test cases (7,525/7,525 assertions) pass.
* **SuperLU Fortran improvements (bit-identical under `--no-fast-math`, identical BLAS calls):**
  * Marked `c_f_pointer` pointers `contiguous` in `colamd.f90`.
  * Extracted non-`bind(C)` internal worker subroutines `panel_bmod_core` (`xpanel_bmod.fypp`) and `sp_trsv_core` (`xsp_blas2.fypp`) so Fortran compilers apply full `noalias` metadata to all array arguments, and accumulated `xj = x(jcol)` in a scalar register in `sp_dtrsv`'s transpose loops.
* **Note on LLVM 11 CPU detection:** On AMD Ryzen 9 9955HX (Zen 5), LLVM 11's `getHostCPUName()` falls back to `skylake-avx512`, causing slow AVX-512 `vpscatterdd` in `colamd`; passing `--mcpu=znver2` avoids this (21% speedup on `colamd`).

Pinned single-core (`taskset -c 0`, `OPENBLAS_NUM_THREADS=1`) 400×400 Laplacian (n = 160,000, 3-run min):

| Compiler | `read` | `perm` | **`fact`** | `solve` | `rfs` | `cond` | **Total** |
|---|---:|---:|---:|---:|---:|---:|---:|
| C (`-O3`) | 0.0527 | 0.0312 | 0.4644 | 0.0209 | 0.1356 | 0.0675 | 0.7796 |
| C (`-O3 -march=native -ffast-math`) | 0.0437 | 0.0258 | 0.4861 | 0.0222 | 0.1342 | 0.0684 | 0.7869 |
| GFortran (`-O3 -march=native -ffast-math`) | 0.0505 | 0.0294 | 0.4627 | 0.0205 | 0.1158 | 0.0630 | 0.7480 |
| Flang (`-O3 -march=native -ffast-math`) | 0.0435 | 0.0357 | 0.4733 | 0.0201 | 0.1184 | 0.0635 | 0.7610 |
| **LFortran (`--fast --mcpu=znver2`)** | 0.0512 | 0.0285 | **0.4485** | 0.0202 | 0.1256 | 0.0663 | **0.7469** |
