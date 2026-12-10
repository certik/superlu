#!/usr/bin/env python3
"""Write the small input files of port_tests/data used by cov_readers.

Deterministic; re-run to regenerate:  python3 port_tests/tools/gen_data.py
"""
import os

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")


def lcg(seed):
    while True:
        seed = (1103515245 * seed + 12345) % 2**31
        yield seed


def unsym_matrix(n, seed):
    """Column lists of (row, value), 0-based, with a full diagonal."""
    g = lcg(seed)
    cols = []
    for j in range(n):
        rows = {j: 4.0 + (next(g) % 1000) / 250.0}
        for _ in range(3):
            r = next(g) % n
            v = ((next(g) % 20001) - 10000) / 3000.0
            if v == 0.0:
                v = 0.125
            rows[r] = v
        cols.append(sorted(rows.items()))
    return cols


def sym_lower(n, seed):
    """Lower triangle (incl. diagonal) of a symmetric matrix."""
    g = lcg(seed)
    cols = []
    for j in range(n):
        rows = {j: 10.0 + (next(g) % 1000) / 100.0}
        for _ in range(2):
            if j + 1 < n:
                r = j + 1 + next(g) % (n - j - 1)
                rows[r] = ((next(g) % 2001) - 1000) / 700.0
        cols.append(sorted(rows.items()))
    return cols


def csc(cols):
    colptr, rowind, vals = [1], [], []
    for c in cols:
        for r, v in c:
            rowind.append(r + 1)
            vals.append(v)
        colptr.append(len(rowind) + 1)
    return colptr, rowind, vals


def lines(data, per, fmt):
    return ["".join(fmt(d) for d in data[i:i + per]) for i in range(0, len(data), per)]


def write_hb(path, title, key, mxtype, cols, ifmt, iper, iw, vfmt_str, vper, vfun,
             rb=False):
    n = len(cols)
    colptr, rowind, vals = csc(cols)
    p = lines(colptr, iper, lambda d: "%*d" % (iw, d))
    r = lines(rowind, iper, lambda d: "%*d" % (iw, d))
    v = lines(vals, vper, vfun)
    with open(path, "w") as f:
        f.write("%-72s%-8s\n" % (title, key))
        if rb:
            f.write("%14d%14d%14d%14d\n" % (len(p) + len(r) + len(v), len(p), len(r), len(v)))
        else:
            f.write("%14d%14d%14d%14d%14d\n" % (len(p) + len(r) + len(v), len(p), len(r), len(v), 0))
        f.write("%-3s%11s%14d%14d%14d%14d\n" % (mxtype, "", n, n, len(vals), 0))
        if rb:
            f.write("%-16s%-16s%-20s\n" % (ifmt, ifmt, vfmt_str))
        else:  # HB: RHSFMT field (blank) as well
            f.write("%-16s%-16s%-20s%-20s\n" % (ifmt, ifmt, vfmt_str, ""))
        f.write("\n".join(p + r + v) + "\n")


def fortran_d(x, w, d):
    s = "%*.*E" % (w, d, x)
    return s.replace("E", "D")


def main():
    os.makedirs(OUT, exist_ok=True)
    A = unsym_matrix(17, 7)
    S = sym_lower(13, 11)
    # Harwell-Boeing, unsymmetric, E format
    write_hb(os.path.join(OUT, "unsym17.rua"), "Port test unsym 17x17", "UNS17",
             "RUA", A, "(10I8)", 10, 8, "(5E16.8)", 5,
             lambda x: "%16.8E" % x)
    # Harwell-Boeing, symmetric (lower part), 1P D format
    write_hb(os.path.join(OUT, "sym13.rsa"), "Port test sym 13x13", "SYM13",
             "RSA", S, "(16I5)", 16, 5, "(1P4D20.12)", 4,
             lambda x: fortran_d(x, 20, 12))
    # Rutherford-Boeing, unsymmetric and symmetric
    write_hb(os.path.join(OUT, "unsym17.rb"), "Port test unsym 17x17 RB", "UNS17RB",
             "rua", A, "(8I10)", 8, 10, "(4E20.12)", 4,
             lambda x: "%20.12E" % x, rb=True)
    write_hb(os.path.join(OUT, "sym13.rb"), "Port test sym 13x13 RB", "SYM13RB",
             "rsa", S, "(8I10)", 8, 10, "(3E25.16)", 3,
             lambda x: "%25.16E" % x, rb=True)
    # Triplet files (header: n nnz), one-based and zero-based
    for base, name in ((1, "unsym17_1based.triple"), (0, "unsym17_0based.triple")):
        with open(os.path.join(OUT, name), "w") as f:
            entries = [(r, j, v) for j, c in enumerate(A) for r, v in c]
            if base == 1:
                entries.reverse()  # not column ordered
            f.write("%d %d\n" % (len(A), len(entries)))
            for r, j, v in entries:
                f.write("%d %d %.17g\n" % (r + base, j + base, v))
    # Matrix Market general and symmetric
    with open(os.path.join(OUT, "unsym17.mtx"), "w") as f:
        entries = [(r, j, v) for j, c in enumerate(A) for r, v in c]
        f.write("%%MatrixMarket matrix coordinate real general\n")
        f.write("% port test matrix\n%\n")
        f.write("%d %d %d\n" % (len(A), len(A), len(entries)))
        for r, j, v in entries:
            f.write("%d %d %.17g\n" % (r + 1, j + 1, v))
    with open(os.path.join(OUT, "sym13.mtx"), "w") as f:
        entries = [(r, j, v) for j, c in enumerate(S) for r, v in c]
        f.write("%%MatrixMarket matrix coordinate real symmetric\n")
        f.write("% port test symmetric matrix (lower part)\n")
        f.write("%d %d %d\n" % (len(S), len(S), len(entries)))
        for r, j, v in entries:
            f.write("%d %d %.17g\n" % (r + 1, j + 1, v))


if __name__ == "__main__":
    main()
