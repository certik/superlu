#!/usr/bin/env python3
"""Generate SRC/fortran/superlu_api.f90 from the C sources.

The C *definitions* (not the header prototypes) are the ABI, so we ask GCC to
dump them (`gcc -aux-info`) for every shared + double-precision source file of
phase 1 and convert each external (non-static) function into a bind(C)
interface, following the signature rules of FORTRAN_PORT.md.

Usage (from the repository root, inside the pixi env, after configuring
build-ref so that build-ref/SRC/superlu_config.h exists):

    pixi run python port_tests/tools/gen_superlu_api.py > SRC/fortran/superlu_api.f90.in

The output is committed; re-run only when the C API changes (or for phase 2,
after extending FILES).  Review the diff by hand.
"""
import os
import re
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC = os.path.join(ROOT, "SRC")
CONFIG_DIR = os.path.join(ROOT, "build-ref", "SRC")

# Shared + double sources, in SRC/CMakeLists.txt order.
FILES = """superlu_timer util memory get_perm_c mmd sp_coletree sp_preorder sp_ienv
relax_snode heap_relax_snode colamd ilu_relax_snode ilu_heap_relax_snode
mark_relax mc64ad qselect input_error
dlacon2 dmach dgssv dgssvx dsp_blas2 dsp_blas3 dgscon dlangs dgsequ dlaqgs
dpivotgrowth dgsrfs dgstrf dgstrs dcopy_to_ucol dsnode_dfs dsnode_bmod
dpanel_dfs dpanel_bmod dreadhb dreadrb dreadtriple dreadMM dcolumn_dfs
dcolumn_bmod dpivotL dpruneL dmemory dutil dmyblas2 dgsisx dgsitrf dldperm
ilu_ddrop_row ilu_dsnode_dfs ilu_dcolumn_dfs ilu_dpanel_dfs ilu_dcopy_to_ucol
ilu_dpivotL ddiagonal dGetDiagU""".split()

STRUCTS = {"SuperMatrix", "NCformat", "NRformat", "SCformat", "SCPformat",
           "NCPformat", "DNformat", "NRformat_loc", "superlu_options_t",
           "SuperLUStat_t", "GlobalLU_t", "mem_usage_t", "ExpHeader",
           "LU_stack_t"}
ENUMS = {"Stype_t", "Dtype_t", "Mtype_t", "yes_no_t", "fact_t", "rowperm_t",
         "colperm_t", "trans_t", "DiagScale_t", "IterRefine_t", "MemType",
         "stack_end_t", "LU_space_t", "norm_t", "milu_t", "rule_t",
         "PhaseType"}
SCALARS = {  # C type -> (Fortran type, kind names to import)
    "int": ("integer(c_int)", ["c_int"]),
    "int_t": ("integer(int_t)", ["int_t"]),
    "shortint": ("integer(int_t)", ["int_t"]),   # mmd.c: typedef int_t shortint
    "Int": ("integer(int_t)", ["int_t"]),        # colamd.h: int or SuiteSparse_long
    "double": ("real(c_double)", ["c_double"]),
    "float": ("real(c_float)", ["c_float"]),
    "flops_t": ("real(c_float)", ["c_float"]),
    "size_t": ("integer(c_size_t)", ["c_size_t"]),
}

# Pointer arguments that point to a single scalar (in/out) rather than to an
# array.  Everything else of numeric pointer type becomes an assumed-size
# array x(*).  Both have the same ABI; this only matters for Fortran callers.
SCALAR_PTR = {
    "dgscon": "rcond info",
    "dgsequ": "rowcnd colcnd amax info",
    "dgssvx": "recip_pivot_growth rcond info",
    "dgsisx": "recip_pivot_growth rcond info",
    "dgssv": "info", "dgstrf": "info", "dgsitrf": "info",
    "dgsrfs": "info", "dgstrs": "info", "sp_dtrsv": "info",
    "input_error": "info",
    "dlacon2_": "n est kase",
    "dLUMemXpand": "maxlen", "dexpand": "prev_len",
    "dcolumn_dfs": "nseg", "dpanel_dfs": "nseg",
    "ilu_dcolumn_dfs": "nseg", "ilu_dpanel_dfs": "nseg",
    "dpivotL": "usepr pivrow", "ilu_dpivotL": "usepr pivrow",
    "dParseIntFormat": "num size", "dParseFloatFormat": "num size",
    "dreadhb": "nrow ncol nonz", "dreadrb": "nrow ncol nonz",
    "dreadMM": "m n nonz", "dreadtriple": "m n nonz",
    "getata": "atanz", "at_plus_a": "bnz",
    "ilu_dcopy_to_ucol": "sum nnzUj",
    "ilu_ddrop_row": "nnzLj fill_tol",
    "countnz": "nnzL nnzU", "ilu_countnz": "nnzL nnzU",
    "mc64ad_": "job n ne num liw ldw",
    "mc64bd_": "n ne num",
    "mc64dd_": "i__ n iway", "mc64ed_": "qlen n iway",
    "mc64fd_": "pos0 qlen n iway", "mc64rd_": "n ne",
    "mc64sd_": "n ne numx", "mc64qd_": "wlen nval val",
    "mc64ud_": "id mod n lirn num numx", "mc64wd_": "n ne num",
    "genmmd_": "neqns delta maxint nofsub",
    "slu_mmdint_": "neqns", "slu_mmdelm_": "mdnode maxint tag",
    "slu_mmdupd_": "ehead neqns delta mdeg maxint tag",
    "slu_mmdnum_": "neqns",
}
SCALAR_PTR = {k: set(v.split()) for k, v in SCALAR_PTR.items()}

# colamd.c: the public entry points use `Int` and get an `_l` infix in 64-bit
# index mode; their binding names are substituted by CMake (configure_file),
# which is why the output is superlu_api.f90.in.
COLAMD_FUNCS = {
    "colamd_recommended": '"@SUPERLU_F_COLAMD_PREFIX@_recommended"',
    "colamd_set_defaults": '"@SUPERLU_F_COLAMD_PREFIX@_set_defaults"',
    "colamd": '"@SUPERLU_F_COLAMD_PREFIX@"',
    "symamd": '"@SUPERLU_F_SYMAMD_PREFIX@"',
    "colamd_report": '"@SUPERLU_F_COLAMD_PREFIX@_report"',
    "symamd_report": '"@SUPERLU_F_SYMAMD_PREFIX@_report"',
}
COLAMD_RET_INT = {"colamd", "symamd"}


def split_params(s):
    out, depth, cur = [], 0, ""
    for ch in s:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "," and depth == 0:
            out.append(cur.strip())
            cur = ""
        else:
            cur += ch
    if cur.strip():
        out.append(cur.strip())
    return out


def get_protos():
    tmp = tempfile.mkdtemp()
    protos = []
    for f in FILES:
        aux = os.path.join(tmp, f + ".aux")
        subprocess.check_call(
            ["gcc", "-std=c99", "-DUSE_VENDOR_BLAS", "-I" + CONFIG_DIR,
             "-I" + SRC, "-c", os.path.join(SRC, f + ".c"), "-o", os.devnull,
             "-aux-info", aux])
        for line in open(aux):
            m = re.match(r"/\* (\S+):(\d+):NF \*/ extern ([^;]*);", line)
            if not m or not m.group(1).endswith("/" + f + ".c") and m.group(1) != f + ".c":
                continue
            protos.append((f, m.group(3)))
    return protos


def parse(proto):
    m = re.match(r"(.*?)\s*\b(\w+)\s*\((.*)\)\s*$", proto.strip())
    ret, name, params = m.groups()
    ps = [] if params.strip() == "void" else split_params(params)
    return ret.strip(), name, ps


def conv_param(fname, p, imports):
    """Return (dummy name, declaration) for a C parameter."""
    p = re.sub(r"\bconst\b", "", p)
    p = re.sub(r"\s+", " ", p).strip()
    if "(*" in p:  # function pointer
        nm = re.search(r"\(\*\s*(\w+)\)", p).group(1)
        imports.add("c_funptr")
        return nm, "type(c_funptr), value :: %s" % nm
    arr = p.endswith("]")
    p = re.sub(r"\[\s*\w*\s*\]$", "", p).strip()
    m = re.match(r"(\w+)\s*(\**)\s*(\w+)$", p)
    if not m:
        raise SystemExit("cannot parse param %r of %s" % (p, fname))
    ctype, stars, nm = m.groups()
    if fname in COLAMD_FUNCS and ctype == "int":
        ctype = "Int"
    nptr = len(stars) + (1 if arr else 0)
    if nptr == 0:
        if ctype in ENUMS:
            imports.add("c_int")
            return nm, "integer(c_int), value :: %s" % nm
        ft, k = SCALARS[ctype]
        imports.update(k)
        return nm, "%s, value :: %s" % (ft, nm)
    if nptr >= 2:
        imports.add("c_ptr")
        return nm, "type(c_ptr) :: %s" % nm
    # single pointer
    if ctype == "void" or ctype == "FILE":
        imports.add("c_ptr")
        return nm, "type(c_ptr), value :: %s" % nm
    if ctype == "char":
        imports.add("c_char")
        return nm, "character(kind=c_char) :: %s(*)" % nm
    if ctype in STRUCTS:
        imports.add(ctype)
        return nm, "type(%s) :: %s" % (ctype, nm)
    if ctype in ENUMS:
        raise SystemExit("enum pointer in %s" % fname)
    ft, k = SCALARS[ctype]
    imports.update(k)
    if nm in SCALAR_PTR.get(fname, ()):
        return nm, "%s :: %s" % (ft, nm)
    return nm, "%s :: %s(*)" % (ft, nm)


def conv_ret(fname, ret, imports):
    r = re.sub(r"\bconst\b", "", ret).strip()
    if r == "void":
        return None
    if r.endswith("*"):
        imports.add("c_ptr")
        return "type(c_ptr)"
    if fname in COLAMD_RET_INT and r == "int":
        r = "Int"
    ft, k = SCALARS[r]
    imports.update(k)
    return ft


def wrap(line, indent):
    """Wrap a long Fortran line at commas with & continuation."""
    out = []
    while len(line) > 88:
        cut = line.rfind(", ", 0, 86)
        if cut < 0:
            break
        out.append(line[:cut + 1] + " &")
        line = " " * (indent + 4) + line[cut + 2:]
    out.append(line)
    return "\n".join(out)


def wrap_comment(text, width=78):
    out = []
    while len(text) > width:
        cut = text.rfind(" ", 0, width)
        if cut <= 0:
            break
        out.append(text[:cut])
        text = "    " + text[cut + 1:]
    out.append(text)
    return out


def main():
    protos = get_protos()
    names = {}
    lines = []
    w = lines.append
    w("! GENERATED by port_tests/tools/gen_superlu_api.py from the C definitions")
    w("! and configured by CMake into <build>/SRC/fortran/superlu_api.f90 (the")
    w("! only substitutions are the COLAMD binding names).")
    w("! (gcc -aux-info).  Re-generate instead of editing by hand when possible.")
    w("!")
    w("! module superlu_api: bind(C) interfaces for every external function of the")
    w("! shared and double-precision part of SuperLU, whether it is currently")
    w("! implemented in C or in Fortran.  Callers MUST use an only: list:")
    w("!     use superlu_api, only: dgstrs, superlu_malloc")
    w("! (an implementation must never import its own interface).")
    w("!")
    w("! Conventions (see FORTRAN_PORT.md): C by-value scalars have `value`;")
    w("! enums are integer(c_int); T* arrays are assumed-size x(*); pointers to a")
    w("! single scalar (info, rcond, ...) are scalar dummies; struct pointers are")
    w("! type(<struct>) dummies; T** and void* are type(c_ptr) (by reference resp.")
    w("! by value); char* is character(kind=c_char) :: s(*); FILE* is")
    w("! type(c_ptr), value.")
    w("module superlu_api")
    w("    use iso_c_binding, only: c_int, c_double, c_float, c_size_t, c_char, &")
    w("                             c_ptr, c_funptr")
    w("    use superlu_kinds, only: int_t")
    w("    use superlu_types, only: SuperMatrix, NCformat, superlu_options_t, &")
    w("                             SuperLUStat_t, GlobalLU_t, mem_usage_t")
    w("    implicit none")
    w("    private")
    w("")
    w("    interface")
    cur_file = None
    publics = []
    for f, proto in protos:
        ret, name, params = parse(proto)
        key = name.lower()
        if key in names:
            raise SystemExit("case-insensitive duplicate: %s %s" % (name, names[key]))
        names[key] = name
        if f != cur_file:
            w("")
            w("        ! " + "-" * 20 + " %s.c " % f + "-" * 20)
            cur_file = f
        imports = set()
        dummies, decls = [], []
        for p in params:
            nm, d = conv_param(name, p, imports)
            dummies.append(nm)
            decls.append(d)
        # Fortran is case-insensitive: dCreate_Dense_Matrix(SuperMatrix *X,
        # ..., double *x, ...) -> rename the later one to x_
        seen = set()
        for i, d in enumerate(dummies):
            if d.lower() in seen:
                new = d + "_"
                decls[i] = re.sub(r"\b%s\b" % d, new, decls[i])
                dummies[i] = new
            seen.add(dummies[i].lower())
        rtype = conv_ret(name, ret, imports)
        bname = COLAMD_FUNCS.get(name, '"%s"' % name)
        w("")
        for c in wrap_comment(re.sub(r"\s+", " ", proto.strip()).replace("const const", "const")):
            w("        ! " + c)
        kind = "subroutine" if rtype is None else "function"
        head = "        %s%s %s(%s) bind(C, name=%s)" % (
            (rtype + " ") if rtype else "", kind, name, ", ".join(dummies), bname)
        w(wrap(head, 8))
        imps = sorted(imports, key=str.lower)
        w(wrap("            import :: " + ", ".join(imps), 12))
        for d in decls:
            w("            " + d)
        w("        end %s %s" % (kind, name))
        publics.append(name)
    w("    end interface")
    w("")
    for i in range(0, len(publics), 5):
        w("    public :: " + ", ".join(publics[i:i + 5]))
    w("")
    w("end module superlu_api")
    sys.stdout.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
