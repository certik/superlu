#!/usr/bin/env bash
# Side-by-side benchmark of the C reference build (build-ref) and the Fortran
# implementation build (build-f): dlinsolx (dgssvx) on 2D Laplacians.
# Both builds link the same BLAS (the pixi OpenBLAS).  Each case is run REPS
# times and the minimum factor/solve time is reported.
#
#   pixi run bench-compare            # SIZES="100 200 400" REPS=3 by default
#   SIZES="200" REPS=5 pixi run bench-compare
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
REF=${REF:-$ROOT/build-ref}
FB=${FB:-$ROOT/build-f}
REPS=${REPS:-3}
TMP=$ROOT/build-f/bench
mkdir -p "$TMP"

for b in "$REF" "$FB"; do
    [ -x "$b/EXAMPLE/dlinsolx" ] || { echo "missing $b/EXAMPLE/dlinsolx (run: pixi run build-ref / build-f)"; exit 1; }
done

min_time() {  # min_time <exe> <matrix> <pattern>
    local best="" t
    for _ in $(seq "$REPS"); do
        t=$("$1" < "$2" | awk -v p="$3" '$0 ~ p {print $NF; exit}')
        if [ -z "$best" ] || awk -v a="$t" -v b="$best" 'BEGIN{exit !(a<b)}'; then best=$t; fi
    done
    echo "$best"
}

printf "%-9s %10s | %12s %12s %7s | %12s %12s %7s\n" grid n "factor C" "factor F" "F/C" "solve C" "solve F" "F/C"
for k in ${SIZES:-100 200 400}; do
    m=$TMP/lap$k.rua
    [ -f "$m" ] || python3 "$ROOT/benchmarks/gen_laplace_hb.py" "$k" > "$m"
    fc=$(min_time "$REF/EXAMPLE/dlinsolx" "$m" "^Factor time")
    ff=$(min_time "$FB/EXAMPLE/dlinsolx" "$m" "^Factor time")
    sc=$(min_time "$REF/EXAMPLE/dlinsolx" "$m" "^Solve time")
    sf=$(min_time "$FB/EXAMPLE/dlinsolx" "$m" "^Solve time")
    printf "%-9s %10d | %12s %12s %7.2f | %12s %12s %7.2f\n" "${k}x${k}" $((k*k)) \
        "$fc" "$ff" "$(awk -v a="$ff" -v b="$fc" 'BEGIN{print (b>0)?a/b:0}')" \
        "$sc" "$sf" "$(awk -v a="$sf" -v b="$sc" 'BEGIN{print (b>0)?a/b:0}')"
done
