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
  superlu_config.f90.in   -> configured by CMake: int_t kind (XSDK_INDEX_SIZE) etc.
  superlu_kinds.f90       -> dp, sp, int_t, blasint kinds
  superlu_types.f90       -> bind(C) derived types + enum constants (module superlu_types)
  superlu_api.f90         -> module superlu_api: bind(C) INTERFACES for every public
                             shared + double-precision function (C-implemented or not)
  superlu_libc.f90        -> interfaces to libc pieces we need (malloc, free, fgets, ...)
  <name>.f90              -> translation of shared SRC/<name>.c (one file per C file)
  templates/x<name>.fypp  -> precision templates; generate d<name>.f90 (phase 1: d only)
port_tests/               -> comparison harness, extra coverage drivers, golden outputs
```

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
7. **BLAS:** call BLAS directly from Fortran (`call dgemm(...)`,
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

| WP | Status |
|----|--------|
| 0 | pending |
| A–G | pending |
