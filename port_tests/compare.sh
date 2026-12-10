#!/usr/bin/env bash
# Port verification harness (FORTRAN_PORT.md, "Verification").
#
#   pixi run bash port_tests/compare.sh
#
# 1. configures + builds, in Release mode, against the pixi OpenBLAS:
#      build-ref  (enable_fortran_impl=OFF, the pure C reference)
#      build-f    (enable_fortran_impl=ON)
#    and against SuperLU's internal CBLAS (-Denable_internal_blaslib=ON; the
#    C code then takes its non-USE_VENDOR_BLAS branches):
#      build-ref-cblas, build-f-cblas
# 2. runs ctest on build-f (24 SuperLU tests + port_layout_check),
# 3. runs a fixed list of double-precision programs (examples, d_test with
#    extra options, port_tests coverage drivers) with the ref and f build of
#    each pair and diffs the normalized outputs (timing / flop-rate lines
#    dropped, build paths replaced, lowercased).  The expectation is
#    bit-identical numerical output (values are printed with 17 digits and
#    hashed).
#
# OpenBLAS is pinned to its PRESCOTT (SSE2, 16-byte aligned) kernels for the
# bit-exact comparison: AVX-512 (64-byte) and Haswell AVX2 (32-byte) kernels
# peel to >16-byte alignment while glibc malloc is 16-byte aligned, so heap
# layout differences between two binaries show up as 1-ULP differences in
# reductions like dasum.
#
# Exits nonzero on any failure or difference.  Outputs are kept in
# build-f/port_compare/<pair>/{ref,f}/<name>.out for inspection.
#
# Environment:
#   JOBS=N        parallel build jobs (default: nproc)
#   SKIP_BUILD=1  do not (re)configure/build, use existing build dirs
#   NO_CBLAS=1    skip the internal-CBLAS pair
#   ONLY=regex    only run cases whose name matches regex
set -uo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
cd "$ROOT"
JOBS=${JOBS:-$(nproc)}
EX=$ROOT/EXAMPLE
DATA=$ROOT/port_tests/data
BUILD_F=${BUILD_F:-build-f}
OUT0=$ROOT/$BUILD_F/port_compare
export OPENBLAS_NUM_THREADS=1
export OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-PRESCOTT}
PAIRS="vendor"
[ -z "${NO_CBLAS:-}" ] && PAIRS="vendor cblas"

fail=0
report=()

configure_build() {
    local dir=$1 impl=$2 cblas=$3
    cmake -B "$dir" -DCMAKE_BUILD_TYPE=Release -Denable_fortran_impl="$impl" \
        -Denable_internal_blaslib="$cblas" \
        -DCMAKE_PREFIX_PATH="${CONDA_PREFIX:-}" > "$dir.configure.log" 2>&1 \
        || { echo "configure of $dir failed (see $dir.configure.log)"; exit 1; }
    cmake --build "$dir" -j "$JOBS" > "$dir.build.log" 2>&1 \
        || { tail -40 "$dir.build.log"; echo "build of $dir failed (see $dir.build.log)"; exit 1; }
}

if [ -z "${SKIP_BUILD:-}" ]; then
    echo "== building build-ref (C reference) and build-f (Fortran impl)"
    configure_build "$ROOT/build-ref" OFF OFF
    configure_build "$ROOT/build-f" ON OFF
    if [[ $PAIRS == *cblas* ]]; then
        echo "== building build-ref-cblas and build-f-cblas (internal CBLAS)"
        configure_build "$ROOT/build-ref-cblas" OFF ON
        configure_build "$ROOT/build-f-cblas" ON ON
    fi
    grep "SuperLU Fortran implementation" "$ROOT/build-f.configure.log" | sed 's/^-- /   /'
fi
FB=$ROOT/$BUILD_F

echo "== ctest ($BUILD_F)"
if ctest --test-dir "$FB" -j "$JOBS" --output-on-failure > "$FB/ctest.log" 2>&1; then
    grep -E "tests passed" "$FB/ctest.log" | sed 's/^/   /'
    report+=("ctest: $(grep -E 'tests passed' "$FB/ctest.log")")
else
    grep -E "tests passed|Failed|\*\*\*" "$FB/ctest.log" | sed 's/^/   /'
    report+=("ctest: FAILED (see $FB/ctest.log)")
    fail=1
fi

# Laplacian test matrices (benchmarks/gen_laplace_hb.py)
mkdir -p "$OUT0/data"
python3 "$ROOT/benchmarks/gen_laplace_hb.py" 60 > "$OUT0/data/lap60.rua"
python3 "$ROOT/benchmarks/gen_laplace_hb.py" 25 > "$OUT0/data/lap25.rua"
LAP60=$OUT0/data/lap60.rua
LAP25=$OUT0/data/lap25.rua

normalize() {
    # drop timing / flop-rate lines; replace build dir paths; lowercase
    sed -e "s|$REF|<build>|g" -e "s|$FBX|<build>|g" | grep -a -v -i -E 'time|mflop|gflop|flops|seconds|sec\.' | tr '[:upper:]' '[:lower:]'
}

ncase=0; ndiff=0; difflist=()
REF=""; FBX=""; OUT=""; PAIR=""
# run_case NAME STDIN_FILE(or -) PROGRAM(relative to build dir) ARGS...
run_case() {
    local name=$1 input=$2 prog=$3; shift 3
    if [ -n "${ONLY:-}" ] && ! [[ $name =~ $ONLY ]]; then return; fi
    ncase=$((ncase + 1))
    local b rc
    for b in ref f; do
        local dir=$REF; [ $b = f ] && dir=$FBX
        if [ "$input" = "-" ]; then
            (cd "$OUT" && stdbuf -oL "$dir/$prog" "$@" < /dev/null > "$OUT/$b/$name.raw" 2>&1)
        else
            (cd "$OUT" && stdbuf -oL "$dir/$prog" "$@" < "$input" > "$OUT/$b/$name.raw" 2>&1)
        fi
        rc=$?
        echo "exit status $rc" >> "$OUT/$b/$name.raw"
        normalize < "$OUT/$b/$name.raw" > "$OUT/$b/$name.out"
    done
    if ! cmp -s "$OUT/ref/$name.out" "$OUT/f/$name.out"; then
        ndiff=$((ndiff + 1)); difflist+=("$PAIR/$name")
        echo "   DIFF  $PAIR/$name"
        diff "$OUT/ref/$name.out" "$OUT/f/$name.out" | head -10 | sed 's/^/         /'
    fi
}

run_all_cases() {
# --- EXAMPLE drivers
for m in "g20:$EX/g20.rua" "lap60:$LAP60"; do
    tag=${m%%:*}; f=${m#*:}
    run_case "dlinsol_$tag"        "$f" EXAMPLE/dlinsol
    run_case "dlinsol1_$tag"       "$f" EXAMPLE/dlinsol1
    run_case "dlinsolx_$tag"       "$f" EXAMPLE/dlinsolx
    run_case "dlinsolx_e0_$tag"    "$f" EXAMPLE/dlinsolx -e 0
    run_case "dlinsolx_t1_$tag"    "$f" EXAMPLE/dlinsolx -t 1
    run_case "dlinsolx_u0.1_$tag"  "$f" EXAMPLE/dlinsolx -u 0.1
    run_case "dlinsolx_l_$tag"     "$f" EXAMPLE/dlinsolx -l 50000000
    run_case "dlinsolx1_$tag"      "$f" EXAMPLE/dlinsolx1
    run_case "dlinsolx2_$tag"      "$f" EXAMPLE/dlinsolx2
    run_case "dlinsolx3_$tag"      "$f" EXAMPLE/dlinsolx3
    run_case "ditersol_$tag"       "$f" EXAMPLE/ditersol -h
    run_case "ditersol1_$tag"      "$f" EXAMPLE/ditersol1 -h
done
run_case superlu_example - EXAMPLE/superlu_example
run_case ditersol_rb      "$DATA/unsym17.rb" EXAMPLE/ditersol -r
run_case ditersol_rb_sym  "$DATA/sym13.rb" EXAMPLE/ditersol1 -r
run_case ditersol_triple  "$DATA/unsym17_1based.triple" EXAMPLE/ditersol -t

# --- d_test with extra option combinations
# (-w/-r must not exceed max(sp_ienv(1), sp_ienv(2)) = 3 of TESTING/sp_ienv.c,
#  otherwise ddrive.c overflows stat.panel_histo -- a bug of the C test driver)
G20=$EX/g20.rua
for args in "-t LA -n 5 -s 1 -l 0" "-t LA -n 23 -s 3 -l 0" "-t LA -n 40 -s 1 -l 0 -w 2 -r 1" \
            "-t LA -n 31 -s 2 -l 2000000 -u 0.5" "-t LA -n 17 -s 4 -l 0 -m 32 -b 5 -c 5" \
            "-t SP -s 1 -l 0 -f $G20" "-t SP -s 3 -l 100000000 -f $G20" \
            "-t SP -s 2 -l 0 -w 3 -r 3 -u 0.01 -f $G20" "-t SP -s 1 -l 0 -f $LAP25"; do
    name="d_test_$(echo "$args" | sed "s|$ROOT/||g; s|$OUT0/data/||g; s|[^A-Za-z0-9.]\+|_|g")"
    run_case "$name" - TESTING/d_test $args
done

# --- port_tests coverage drivers
for r in "hb:unsym17.rua" "hb:sym13.rsa" "rb:unsym17.rb" "rb:sym13.rb" \
         "triple:unsym17_1based.triple" "triple:unsym17_0based.triple" \
         "mm:unsym17.mtx" "mm:sym13.mtx"; do
    run_case "cov_readers_${r%%:*}_${r#*:}" - port_tests/cov_readers "${r%%:*}" "$DATA/${r#*:}"
done
run_case cov_readers_hb_g20 - port_tests/cov_readers hb "$G20"
run_case cov_perm_g20   - port_tests/cov_perm "$G20"
run_case cov_perm_lap25 - port_tests/cov_perm "$LAP25"
run_case cov_gssvx_g20  - port_tests/cov_gssvx "$G20"
run_case cov_gssvx_lap25 - port_tests/cov_gssvx "$LAP25"
run_case cov_util_g20   - port_tests/cov_util "$G20"
run_case cov_ilu_g20    - port_tests/cov_ilu "$G20"
run_case cov_ilu_lap25  - port_tests/cov_ilu "$LAP25"
}

for PAIR in $PAIRS; do
    if [ $PAIR = vendor ]; then REF=$ROOT/build-ref; FBX=$ROOT/$BUILD_F
    else REF=$ROOT/build-ref-cblas; FBX=$ROOT/build-f-cblas; fi
    OUT=$OUT0/$PAIR
    mkdir -p "$OUT/ref" "$OUT/f"
    echo "== comparing outputs, $PAIR BLAS: $(basename $REF) vs $(basename $FBX)"
    run_all_cases
done

echo "   $ncase cases run, $ndiff differ"
if [ $ndiff -ne 0 ]; then
    fail=1
    report+=("compare: $ndiff of $ncase cases DIFFER: ${difflist[*]}")
else
    report+=("compare: all $ncase cases identical")
fi

echo "== summary"
for l in "${report[@]}"; do echo "   $l"; done
if [ $fail -ne 0 ]; then echo "RESULT: FAIL"; exit 1; fi
echo "RESULT: PASS"
