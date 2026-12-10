#!/usr/bin/env bash
# Ad-hoc factorization benchmark: solve 2D Laplacian systems of growing size
# with the dlinsolx example driver (dgssvx) and print its timing statistics.
set -euo pipefail
BUILD=${BUILD:-build}
for k in ${SIZES:-100 200 400}; do
    python3 "$(dirname "$0")/gen_laplace_hb.py" "$k" > "$BUILD/lap$k.rua"
    echo "== 2D Laplacian ${k}x${k} grid"
    "$BUILD/EXAMPLE/dlinsolx" < "$BUILD/lap$k.rua" | grep -E 'Dimension|FILL|Factor|Solve|MB'
done
