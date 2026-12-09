#!/usr/bin/env python3
"""
Zero-trust exact rational/integer verifier for line-all-even sets in R^d (d = 2, 3)
and height-rigidity rank R(A) in R^2, per arXiv:2612.11566 and arXiv:2610.38864 (KN26).

Uses ONLY Python stdlib exact arithmetic (int / fractions.Fraction / math.gcd).
Zero floating-point operations anywhere in verification.
"""

from __future__ import annotations

import argparse
import json
import math
from collections import defaultdict
from collections.abc import Iterable, Sequence
from fractions import Fraction
from pathlib import Path

VecQ = tuple[Fraction, ...]
VecI = tuple[int, ...]


def to_exact_points(raw_pts: Sequence[Sequence[int | str | Fraction]]) -> list[VecQ]:
    pts: list[VecQ] = []
    dim: int | None = None
    for row in raw_pts:
        vec = tuple(Fraction(x) for x in row)
        if dim is None:
            dim = len(vec)
        elif len(vec) != dim:
            raise ValueError(f"Inconsistent point dimension: expected {dim}, got {len(vec)}")
        pts.append(vec)
    if len(set(pts)) != len(pts):
        raise ValueError(f"Duplicate points detected: {len(pts)} given, {len(set(pts))} distinct")
    return pts


def scale_to_integers(pts: Sequence[VecQ]) -> list[VecI]:
    """Scale rational points by common denominator L > 0 (affine-preserving) to exact integers."""
    lcm_den = 1
    for p in pts:
        for c in p:
            lcm_den = math.lcm(lcm_den, c.denominator)
    return [tuple(int(c * lcm_den) for c in p) for p in pts]


def primitive_dir(vec: VecI) -> VecI:
    """Canonical representative of direction span(vec) in P(Q^d): gcd=1 and first nonzero > 0."""
    g = 0
    for c in vec:
        g = math.gcd(g, abs(c))
    if g == 0:
        raise ValueError("Zero vector has no direction")
    v = tuple(c // g for c in vec)
    for c in v:
        if c != 0:
            if c < 0:
                v = tuple(-x for x in v)
            break
    return v


def affine_rank(pts: Sequence[VecI]) -> int:
    """Exact rank of {p - p0 : p in pts} over Q via exact Fraction Gaussian elimination."""
    if len(pts) <= 1:
        return 0
    p0 = pts[0]
    dim = len(p0)
    basis: list[list[Fraction]] = []
    for p in pts[1:]:
        row = [Fraction(p[i] - p0[i]) for i in range(dim)]
        for b in basis:
            piv = next(j for j, x in enumerate(b) if x != 0)
            if row[piv] != 0:
                fac = row[piv] / b[piv]
                row = [row[j] - fac * b[j] for j in range(dim)]
        if any(x != 0 for x in row):
            basis.append(row)
            if len(basis) == dim:
                return dim
    return len(basis)


def count_lines_in_direction(pts: Sequence[VecI], d: VecI) -> tuple[int, dict[int, int]]:
    """
    Exact count of distinct affine lines parallel to d meeting pts,
    plus histogram of line cardinalities {size: count}.
    Two points p, q lie on the same line parallel to d iff (p - q) x d = 0,
    equivalently p - (p_k / d_k) * d is identical for any coordinate k with d_k != 0.
    """
    k = next(i for i, c in enumerate(d) if c != 0)
    dk = d[k]
    buckets: dict[tuple[int, ...], int] = defaultdict(int)
    for p in pts:
        pk = p[k]
        # Scaled invariant: dk * p - pk * d has 0 at index k and uniquely identifies the affine line!
        key = tuple(dk * p[i] - pk * d[i] for i in range(len(d)) if i != k)
        buckets[key] += 1
    hist: dict[int, int] = defaultdict(int)
    for cnt in buckets.values():
        hist[cnt] += 1
    return len(buckets), dict(sorted(hist.items()))


def verify_line_all_even(raw_pts: Sequence[Sequence[int | str | Fraction]]) -> dict:
    """
    Zero-trust exact verifier for Definition in arXiv:2612.11566 §1:
    - All points distinct
    - |S| is positive and even (covers all non-secant directions)
    - For EVERY secant direction l = span(p - q), n_S(l) = |pi_l(S)| is even.
    Also reports affine rank (must equal d to affinely span R^d), min n_S(l), and odd directions.
    """
    pts_q = to_exact_points(raw_pts)
    n = len(pts_q)
    if n == 0:
        raise ValueError("Point set must be nonempty")
    dim = len(pts_q[0])
    pts_i = scale_to_integers(pts_q)

    arank = affine_rank(pts_i)
    secant_dirs: set[VecI] = set()
    for i in range(n):
        pi = pts_i[i]
        for j in range(i + 1, n):
            pj = pts_i[j]
            diff = tuple(pj[c] - pi[c] for c in range(dim))
            secant_dirs.add(primitive_dir(diff))

    odd_dirs: list[tuple[VecI, int, dict[int, int]]] = []
    min_lines = n
    min_dir: VecI | None = None
    max_collinear = 1

    for d in sorted(secant_dirs):
        k_lines, hist = count_lines_in_direction(pts_i, d)
        if k_lines < min_lines:
            min_lines = k_lines
            min_dir = d
        mc = max(hist.keys())
        max_collinear = max(max_collinear, mc)
        if k_lines % 2 != 0:
            odd_dirs.append((d, k_lines, hist))

    is_lae = (n % 2 == 0) and (len(odd_dirs) == 0)
    is_spanning = arank == dim

    return {
        "n": n,
        "dim": dim,
        "affine_rank": arank,
        "affinely_spanning": is_spanning,
        "num_secant_dirs": len(secant_dirs),
        "min_n_S": min_lines,
        "min_dir": min_dir,
        "max_collinear": max_collinear,
        "num_odd_dirs": len(odd_dirs),
        "sample_odd_dirs": odd_dirs[:10],
        "is_line_all_even": is_lae,
        "pass_spanning_lae": is_lae and is_spanning,
    }


def height_rigidity_nullity_2d(raw_pts: Sequence[Sequence[int | str | Fraction]]) -> dict:
    """
    Exact Q-rank and nullity of the height-rigidity matrix R(A) from KN26 §4 for A subset Q^2.
    A is height-rigid iff nullity == 3; if nullity >= 4, returns an explicit non-affine
    admissible height vector z in Q^n lifting A to a non-planar line-all-even set in Q^3.
    """
    pts_q = to_exact_points(raw_pts)
    n = len(pts_q)
    if any(len(p) != 2 for p in pts_q):
        raise ValueError("height_rigidity_nullity_2d requires 2D points")
    pts_i = scale_to_integers(pts_q)

    # Group secants by direction
    by_dir: dict[VecI, list[tuple[int, int, VecI]]] = defaultdict(list)
    for i in range(n):
        for j in range(i + 1, n):
            diff = (pts_i[j][0] - pts_i[i][0], pts_i[j][1] - pts_i[i][1])
            by_dir[primitive_dir(diff)].append((i, j, diff))

    # Build row-echelon basis of R(A) incrementally over Q
    pivots: dict[int, list[Fraction]] = {}
    for d, segs in by_dir.items():
        if len(segs) < 2:
            continue
        k = 0 if d[0] != 0 else 1
        i0, j0, v0 = segs[0]
        v0k = Fraction(v0[k])
        for i1, j1, v1 in segs[1:]:
            lam = Fraction(v1[k]) / v0k
            row = [Fraction(0)] * n
            row[j1] += 1
            row[i1] -= 1
            row[j0] -= lam
            row[i0] += lam
            # Reduce against existing pivots
            for pcol in sorted(pivots.keys()):
                if row[pcol] != 0:
                    fac = row[pcol]
                    prow = pivots[pcol]
                    for c in range(pcol, n):
                        if prow[c] != 0:
                            row[c] -= fac * prow[c]
            nz = next((c for c, val in enumerate(row) if val != 0), None)
            if nz is not None:
                inv = Fraction(1) / row[nz]
                pivots[nz] = [val * inv for val in row]

    rank = len(pivots)
    nullity = n - rank

    # Compute exact basis of ker R(A) via back-substitution if nullity >= 4
    free_cols = [c for c in range(n) if c not in pivots]
    ker_basis: list[list[Fraction]] = []
    if nullity >= 4:
        # Fully back-substitute RREF
        rref = {c: list(row) for c, row in pivots.items()}
        for pc in sorted(rref.keys(), reverse=True):
            for other in sorted(rref.keys()):
                if other < pc and rref[other][pc] != 0:
                    fac = rref[other][pc]
                    for col in range(pc, n):
                        if rref[pc][col] != 0:
                            rref[other][col] -= fac * rref[pc][col]
        for fc in free_cols:
            vec = [Fraction(0)] * n
            vec[fc] = Fraction(1)
            for pc, row in rref.items():
                vec[pc] = -row[fc]
            ker_basis.append(vec)

    return {
        "n": n,
        "rank": rank,
        "nullity": nullity,
        "is_height_rigid": nullity == 3,
        "ker_basis": ker_basis,
    }


def kn_s8_2d() -> list[tuple[int, int]]:
    return [(0, -1), (3, -1), (-4, 0), (0, 0), (6, 0), (-1, 1), (2, 1), (0, 2)]


def kn_40_3d() -> list[tuple[int, int, int]]:
    s8 = kn_s8_2d()
    k5 = [-16, -9, 9, 12, 16]
    return [(k * x, k * y, k) for (x, y) in s8 for k in k5]


def kn_i8_2d() -> list[tuple[Fraction, Fraction]]:
    pts = [
        (Fraction(3, 2), Fraction(1, 2)),
        (Fraction(3, 2), Fraction(-1, 2)),
        (Fraction(-3, 2), Fraction(1, 2)),
        (Fraction(-3, 2), Fraction(-1, 2)),
        (Fraction(5), Fraction(0)),
        (Fraction(-5), Fraction(0)),
        (Fraction(-1), Fraction(0)),
        (Fraction(0), Fraction(1)),
    ]
    return pts


def run_selftest() -> int:
    print("=== Self-test 1: S_8 (2D, 8 pts) ===")
    r_s8 = verify_line_all_even(kn_s8_2d())
    hr_s8 = height_rigidity_nullity_2d(kn_s8_2d())
    print(f"  S_8: pass={r_s8['pass_spanning_lae']} n={r_s8['n']} dirs={r_s8['num_secant_dirs']} min_n={r_s8['min_n_S']} hr_nullity={hr_s8['nullity']}")
    assert r_s8["pass_spanning_lae"] and hr_s8["is_height_rigid"]

    print("=== Self-test 2: I_8 (2D, 8 pts) ===")
    r_i8 = verify_line_all_even(kn_i8_2d())
    hr_i8 = height_rigidity_nullity_2d(kn_i8_2d())
    print(f"  I_8: pass={r_i8['pass_spanning_lae']} n={r_i8['n']} dirs={r_i8['num_secant_dirs']} min_n={r_i8['min_n_S']} hr_nullity={hr_i8['nullity']}")
    assert r_i8["pass_spanning_lae"] and hr_i8["is_height_rigid"]

    print("=== Self-test 3: KN26 40-point 3D set (S_8 x K_5) ===")
    r_40 = verify_line_all_even(kn_40_3d())
    print(
        f"  KN40: pass={r_40['pass_spanning_lae']} n={r_40['n']} arank={r_40['affine_rank']} "
        f"dirs={r_40['num_secant_dirs']} min_n={r_40['min_n_S']} odd={r_40['num_odd_dirs']}"
    )
    assert r_40["pass_spanning_lae"] and r_40["n"] == 40 and r_40["affine_rank"] == 3

    print("=== Self-test 4: Negative control (regular cube, 8 pts in R^3) ===")
    cube = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    r_cube = verify_line_all_even(cube)
    print(f"  Cube: pass={r_cube['pass_spanning_lae']} odd_dirs={r_cube['num_odd_dirs']} (expected False, >0 odd)")
    assert not r_cube["pass_spanning_lae"] and r_cube["num_odd_dirs"] > 0

    print("ALL SELFTESTS PASS (EXACT ZERO-FLOAT)")
    return 0


def main(argv: Iterable[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Zero-trust exact verifier for line-all-even sets.")
    p.add_argument("--selftest", action="store_true", help="Verify S_8, I_8, KN-40, and negative control")
    p.add_argument("--json", dest="json_file", default="", help="Path to JSON file with list of points [[x,y,z], ...]")
    args = p.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return run_selftest()
    if args.json_file:
        data = json.loads(Path(args.json_file).read_text(encoding="utf-8"))
        pts = data["points"] if isinstance(data, dict) else data
        res = verify_line_all_even(pts)
        print(json.dumps(res, indent=2, default=str))
        return 0 if res["pass_spanning_lae"] else 1
    p.print_help()
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
