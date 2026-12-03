"""Strict AST rigour scanner for damping/tail/v3/ (v6 + S9/S10 standard).

Checks every file passed on the command line for:
1. Double roundings: any `up(...)` or `dn(...)` call containing >= 2 inexact arithmetic ops not wrapped in a directed call.
2. Non-dyadic float literals inside `up(...)` or `dn(...)`.
3. Forbidden accumulation allowances: any `2.0 ** -40`, `2.0 ** -45`, `1e-12`, `1e-15`, `inflate_up`, `inflate_dn`, or BLAS `@` (`ast.MatMult`).
4. Regression guard: forbids the removed SF-1 shell clamp literal `0.999999`.
"""
import ast
from fractions import Fraction as Fr
import sys

DIRECTED = {
    "up", "dn", "sq_up", "sq_dn", "sqrt_up", "sqrt_dn", "fup", "fdn",
    "pow32_dn", "pow32_up", "pow52_dn", "pow52_up", "p34_up", "p14_up",
    "root64_up", "exp_up", "logp_up", "I_up", "I_rem", "sum_dir", "matvec_dir",
    "two_arcsin_sqrt_up", "exact_harmonic_half_up",
}
EXACT_CONST = {2.0, 0.5, 4.0, 8.0, 16.0, 64.0, 0.25, 0.125, 2, 4, 8, 16, 64, 1.0, 1, 0.0, 0}
FORBIDDEN_CALLS = {"inflate_up", "inflate_dn"}


def fname(f):
    if isinstance(f, ast.Name):
        return f.id
    if isinstance(f, ast.Attribute):
        return f.attr
    return ""


def count_inexact(n):
    if isinstance(n, ast.Call) and fname(n.func) in DIRECTED:
        return 0
    c = 0
    if isinstance(n, ast.BinOp) and isinstance(n.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.MatMult)):
        exact = False
        if isinstance(n.op, ast.Mult):
            for s in (n.left, n.right):
                if isinstance(s, ast.Constant) and s.value in EXACT_CONST:
                    exact = True
        if isinstance(n.op, ast.Div):
            if isinstance(n.right, ast.Constant) and n.right.value in {2.0, 4.0, 8.0, 16.0, 64.0, 2, 4, 8, 16, 64, 1.0, 1}:
                exact = True
        if isinstance(n.op, ast.Pow) and isinstance(n.left, ast.Constant) and n.left.value in (2, 2.0):
            exact = True
        c += 0 if exact else 1
    for ch in ast.iter_child_nodes(n):
        c += count_inexact(ch)
    return c


def scan_file(fn):
    src = open(fn).read()
    tree = ast.parse(src)
    issues = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and fname(node.func) in ("up", "dn") and node.args:
            k = count_inexact(node.args[0])
            if k >= 2:
                seg = (ast.get_source_segment(src, node) or "").replace("\n", " ")[:140]
                issues.append("%s:%d: DOUBLE_ROUND (%d ops): %s" % (fn, node.lineno, k, seg))
            for sub in ast.walk(node.args[0]):
                if isinstance(sub, ast.Constant) and isinstance(sub.value, float):
                    lit = (ast.get_source_segment(src, sub) or "").strip()
                    try:
                        if lit and Fr(lit) != Fr(sub.value):
                            issues.append("%s:%d: NONDYADIC_LITERAL (%s != exact binary64)" % (fn, sub.lineno, lit))
                    except ValueError:
                        pass
        if isinstance(node, ast.Call) and fname(node.func) in FORBIDDEN_CALLS:
            issues.append("%s:%d: FORBIDDEN_CALL (%s)" % (fn, node.lineno, fname(node.func)))
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.MatMult):
            issues.append("%s:%d: BLAS_MATMULT (@)" % (fn, node.lineno))
        if isinstance(node, ast.Constant) and isinstance(node.value, float) and node.value in (1e-12, 1e-15, 0.999999):
            issues.append("%s:%d: FORBIDDEN_CONST (%r)" % (fn, node.lineno, node.value))
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if (isinstance(node.left, ast.Constant) and node.left.value in (2, 2.0) and
                    isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub) and
                    isinstance(node.right.operand, ast.Constant) and node.right.operand.value in (40, 45)):
                issues.append("%s:%d: ALLOWANCE_POW (2**-%d)" % (fn, node.lineno, node.right.operand.value))
    return issues


def main(files):
    all_issues = []
    for fn in files:
        all_issues.extend(scan_file(fn))
    for line in all_issues:
        print(line)
    print("AST scan summary: %d files checked, %d issues" % (len(files), len(all_issues)))
    sys.exit(1 if all_issues else 0)


if __name__ == "__main__":
    main(sys.argv[1:])
