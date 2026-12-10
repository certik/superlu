#!/usr/bin/env python3
"""Write a k x k 2D 5-point Laplacian (n = k^2) in Harwell-Boeing RUA format.
A small convection term makes it unsymmetric. Usage: gen_laplace_hb.py K > out.rua"""
import sys

k = int(sys.argv[1])
n = k * k
colptr, rowind, vals = [1], [], []
for j in range(n):            # column j
    x, y = j % k, j // k
    entries = []
    if y > 0:     entries.append((j - k, -1.0))
    if x > 0:     entries.append((j - 1, -1.1))
    entries.append((j, 4.0))
    if x < k - 1: entries.append((j + 1, -0.9))
    if y < k - 1: entries.append((j + k, -1.0))
    for r, v in entries:
        rowind.append(r + 1); vals.append(v)
    colptr.append(len(rowind) + 1)

def lines(data, per, fmt):
    return ["".join(fmt % d for d in data[i:i + per]) for i in range(0, len(data), per)]

p = lines(colptr, 8, "%10d"); r = lines(rowind, 8, "%10d"); v = lines(vals, 4, "%20.12E")
out = sys.stdout
out.write("%-72s%-8s\n" % ("2D Laplacian %dx%d" % (k, k), "LAP%d" % k))
out.write("%14d%14d%14d%14d%14d\n" % (len(p) + len(r) + len(v), len(p), len(r), len(v), 0))
out.write("%-3s%11s%14d%14d%14d%14d\n" % ("RUA", "", n, n, len(vals), 0))
out.write("%-16s%-16s%-20s%-20s\n" % ("(8I10)", "(8I10)", "(4E20.12)", ""))
out.write("\n".join(p + r + v) + "\n")
