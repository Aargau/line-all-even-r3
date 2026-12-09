# Line-All-Even Sets in $\mathbb{R}^3$: Verified Status & Open Problems

**Target Problem:** Kalmanovich & Nivasch, *Line-all-even sets in all dimensions* (`arXiv:2612.11566v1`, Dec 7, 2026), Section 5, Problem 1:
> *What is the smallest cardinality $N_{\min}$ of a non-planar line-all-even set in $\mathbb{R}^3$?*

**Prior bounds (`2612.11566v1`):** $10 \le N_{\min} \le 40$ (even integers).
**Current verified bounds (2026-12-08):** **$12 \le N_{\min} \le 40$**.

---

## 1. Verified Theorem ($N \ne 10$) & Proof Provenance

- **Theorem:** Conditional on Kalmanovich–Nivasch (`arXiv:2610.38864v1`, Theorem 8.1: every non-planar line-all-even set $S \subset \mathbb{R}^3$ satisfies $n_S(\ell) \ge 8$ for all $\ell \in \mathbb{P}(\mathbb{R}^3)$), there is **no** finite non-planar line-all-even set $S \subset \mathbb{R}^3$ of size $|S| = 10$. Hence $12 \le N_{\min} \le 40$.
- **Proof manuscript:** `PROOF_N10.md` (7-step argument: deficiency-2 partition forcing a Type-T collinear triple $\ell_0$, exact $d_r=1$ and $d_r=2$ vertical-plane dichotomies + 2D-antipodal capacity corollary, exhaustive 8-element allowable-sequence DAG reducing 14 non-collinear partitions to 5, analytic elimination of $(4,3)$ and $(3,2,2)$ Subcase A, exact $\mathbb{Q}$-Gröbner branching for $(3,2,2)$ Subcases B & C, 3D-symmetric parallelogram twin filter `(S1)+(S2)` eliminating $(2,2,1,1,1)$ and leaving 234 sequences / 113 unique signatures, and explicit $\mathbb{Q}$-Nullstellensatz certificates for all 113 signatures).
- **Standalone zero-dependency verifier:** `verify_n10_impossibility.py`
  - Pure Python standard library only (`fractions.Fraction`, `itertools`, `time`) — **zero Z3, zero SymPy, zero external solvers in the TCB**.
  - Every Step 7 signature outputs an explicit Hilbert Nullstellensatz identity $1 = \sum_k c_k f_k$ over $\mathbb{Q}$ (`max active generators = 10`, `max cofactor terms = 11`) independently checked by direct polynomial expansion.
  - Verified locally: `ruff check` exit `0`; `hyperfine` (3 runs, 1 warmup) **`5.998 s ± 0.070 s`** on native Windows Python.
- **Dual blind adversarial review (`BLIND_REVIEW=1`, identical frozen packets):**
  - `blind_reviews/review_n10_astra/VERDICT.md` (`gpt-6.2-astra`): **`PASS`** (independently built pure-Python $\mathbb{Q}$-Gröbner engine `referee_algebra.py`, proved `113/113` unit ideals over $\mathbb{Q}$ and Step 5 B/C, and supplied the 6-line solver-free proof of Step 5 Subcase A).
  - `blind_reviews/review_n10_opus55/VERDICT.md` (`claude-opus-5-5`): **`PASS`** (independently re-ran WSL Z3/SymPy verifier in `11.82 s` plus 4 attack probes in `.scratch/attack.py`: relaxed Step 3 DAG reaches `14/14` partitions, Step 5 B/C remain `unsat` even without 2D non-midpoint guards, and the SymPy-fallback case has lex Gröbner basis `[1]`).
  - Both referees independently caught the Step 5 B/C prose omission (`2D-symmetric => 3D-symmetric` under external capacity $\le 2$); both prose and verifier were patched to close it completely.
- **Independent audit of upstream dependency (`KN26` Theorem 8.1, `arXiv:2610.38864v1`, §7–§8 + Appendix A):** **`PASS`**.
  - Independently reproduced Appendix A's exact count of `57` 6-element allowable sequences (`5` orbits under transformations `(9)` and `(10)` of sizes `1, 2, 12, 14, 28`) and verified Lemmas A.1–A.4 algebraically (including A.4's exact lex Gröbner basis `[x - z^2 + z, y - z, z^3 - 2z^2 - z + 1]`).
  - Independently verified Section 8.1's exact linear system `(4)` over $\mathbb{Q}(a)$ ($a = 2\cos(2\pi/7)$, minpoly $a^3 + a^2 - 2a - 1$, unique 1D kernel $(a, 0, 1, 1, 0, a)$ via nonzero $5 \times 5$ minor $-12a^2 - 24a - 8$), all signed chord ratios including the descent symmetry `p4p1 / p3p2 = +b`, and Section 8.2's hexagon $\mathbb{F}_2[\mathbb{R}]$ orientations and ratios (`[1,1]`, `[1,1]`, `[1,2,1]`).

---

## 2. Exhausted Upper-Bound Searches & Structural No-Gos ($N < 40$)

So future practitioners do not repeat dead ends, the following families have already been ruled out for all non-planar $10 \le N \le 38$:

### Analytic Obstructions
1. **2 parallel planes (`KN26` Prop. 7.3):** Impossible — lex-extreme cross-pair is singly determined.
2. **Centrally symmetric 3D sets without the origin ($S = -S, 0 \notin S$):** Impossible — on any diameter direction, the diameter line through $0$ has even size $2k \ge 2$ while all off-origin parallel lines come in antipodal pairs, forcing an odd number of even-sized lines.
3. **Single-apex cones `{(kp, k) : p in P, k in K} U {(0,0,0)}`:** Parity conflict — $|P||K| + 1$ even requires both $|P|$ and $|K|$ odd, which makes every radial ray have even size $|K| + 1$.

### Exhaustively Proved `INFEASIBLE` Finite 3D Supports ($10 \le N \le 38$, non-planar)
- **`KN40` (`S_8 x K_5`, 40 pts):** Exhaustively proved `INFEASIBLE` (`402,223` nodes in `blind_packets/packet_seeker_astra/subset_search.py`; only 5 planar 8-point subsets exist).
- **12 Round-2 integer/layered supports (OR-Tools CP-SAT, `CTRL_kn40` positive control `PASS` in `0.12s`):**
  `4×4×4` cube (64 pts, `0.59s`), `3×3×3` cube (27 pts, `0.16s`), `3×3×4` (36 pts, `0.08s`), $O_h$ shell (33 pts, `0.83s`), 3-layer `S_8`/`I_8` midpoint closures (50 pts, `2.4s`), `i9_k5` (45 pts, `0.10s`), `s8_k6_origin` (49 pts, `0.71s`), `b6_k5+z0` (37 pts, `0.11s`), `b8_k6` (48 pts, `0.14s`), `hex6_k5+z0` (37 pts, `0.39s`), `hex8_k5` (40 pts, `0.07s`), `s8_k4+z0` (40 pts, `0.71s`), 3-plane `I_9` (29 pts, `0.04s`).
- **7 Non-conical & algebraic-field supports ($\mathbb{Q}^3$, $\mathbb{Q}(\sqrt{2})^3$, $\mathbb{Q}(\sqrt{5})^3$ via exact CP-SAT):**
  - `sandwich_S8_fixed_freeB` (`(S_8 x {1}) U (-S_8 x {-1}) U free B`, 56 pts): `INFEASIBLE` (`0.09s`)
  - `sandwich_I8_fixed_freeB` (`(I_8 x {1}) U (-I_8 x {-1}) U free B`, 52 pts): `INFEASIBLE` (`0.03s`)
  - `sandwich_G8_Qsqrt5` ($\mathbb{Q}(\sqrt{5})^3$, 52 pts): `INFEASIBLE` (`0.06s`)
  - `ih_ico_dodec_origin_33` ($\mathbb{Q}(\sqrt{5})^3$: icosahedron + dodecahedron + origin, 33 pts): `INFEASIBLE` (`0.29s`)
  - `oh_rhombi_cuboct_origin_37` ($\mathbb{Q}(\sqrt{2})^3$: rhombicuboctahedron + cuboctahedron + origin, 37 pts): `INFEASIBLE` (`0.33s`)
  - `cone4_S8_32_plus_2to6` (32-pt 4-layer cone `S_8 x {-2,-1,1,2}` + any 2, 4, or 6 extra radial/origin/$z=0$ pts, 56 pts): `INFEASIBLE` (`0.09s`)
  - `three_orth_planes_I8ext_27` (3 mutually orthogonal coordinate planes with $I_8$ extensions): `INFEASIBLE` (`0.07s`)

### Planar Height-Rigidity & Near-Misses
- **Equal-slope height-rigidity (`nullity = 3`):** Verified on `G8` (8), `G10` (10), `T12` (12), `P_15 \ P_3` (12), `P_27 \ P_3` (24), `P_39 \ P_3` (36), `I_8(Y)` (12, 16, 20), and `I_8(P)` (22). Harmonic non-planar lifts $z = \cos/\sin(k\theta)$ on `P_15\P_3`, `P_27\P_3`, `P_39\P_3` left at least `40`, `108`, and `312` odd directions respectively.
- **Best verified non-planar near-misses:**
  - `blind_packets/packet_seeker_astra/near_miss_30.json`: `n = 30`, `affine_rank = 3`, `146` secant directions, **only `1` odd direction** `(3,2,0)` (`B_6 x K_5`).
  - `S_8 x {-r, -1, 1, r}`: `n = 32`, `affine_rank = 3`, **only `8` odd directions** (the 8 even-sized radial rays).

---

## 3. What Remains Open for the Next Practitioner

1. **Upper bound ($N < 40$ — highest payoff across all $d \ge 3$):**
   Finding *any* non-planar line-all-even set in $\mathbb{R}^3$ of size $N_3 < 40$ immediately improves `2612.11566v1` Theorem 1's bound $8 \cdot 5^{d-2}$ to $N_3 \cdot 5^{d-3}$ in every dimension $d \ge 3$. Untested / open avenues:
   - **Split-slope admissible lifts of planar all-even sets:** Our positive control on `KN40` highlighted an important distinction — the strict linear system $R(A)$ forces *all* parallel 2D secants in a direction to share one 3D slope, whereas admissible lifts allow directions with $\ge 4$ parallel 2D segments to split into multiple even-multiplicity 3D slopes (e.g., $2+2$ or $2+4$). Searching for split-slope admissible lifts on planar all-even sets with $n_A(\ell) \ge 8$ (e.g., $N \in \{20, 24, 28, 32, 36\}$) has not been exhausted.
   - **Non-conical continuous / multi-apex / twisted-layer constructions:** All 19 exhausted CP-SAT supports were discrete algebraic/lattice candidates; continuous optimization with exact rational/algebraic rounding or non-homothetic 4-layer constructions remain open.
   - **Two time-limited CP-SAT supports (`UNKNOWN`):** `ball_r2le5_57` (57 integer points with $x^2+y^2+z^2 \le 5$, 25s cutoff) and `sandwich_I8_antisymA_freeB` (58 pts, 10s cutoff) did not finish before timeout.
2. **Lower bound ($N \ne 12$ and `KN26` Problem 9.2):**
   Two structural cliffs separate $N = 10$ from $N = 12$:
   - $\binom{12}{2} = 66$ is **even**, so `T = 0` (33 Type-P directions with **no 3 collinear points**) is combinatorially permitted — unlike $N = 10$ where $\binom{10}{2} = 45$ forced a Type-T triple.
   - Deficiency-4 directions ($n_S(\ell) = 8$) admit 5 partition types `(5,1^7), (4,2,1^6), (3,3,1^6), (3,2,2,1^5), (2,2,2,2,1^4)`, directly encountering `KN26` **Problem 9.2** (*Is every planar all-even set $A$ with $n_A(\ell) \le 8$ height-rigid?*). Proving `KN26` Problem 9.2 would establish $N \ge 12$ for all $|A|$ unconditionally, and would make $N = 12$ purely deficiency-2 (and $N = 14$ again odd-pair-count, $\binom{14}{2} = 91$, if $n \le 10$ were reached).
3. **Lean 4 formalization:**
   Every algebraic step in `verify_n10_impossibility.py` is already solver-free exact rational arithmetic (and Step 7 produces explicit $\mathbb{Q}$-polynomial identities $1 = \sum c_k f_k$ with $\le 11$ terms per cofactor), making a full Lean 4 formalization of both `KN26` Theorem 8.1 and $N \ne 10$ straightforward for anyone wanting kernel-checked proof-assistant artifacts.
4. **Reusable exact verifiers in this directory:**
   - `verify_lae.py`: zero-float exact verifier for any candidate 3D set (`python verify_lae.py <file.json>`).
   - `verify_n10_impossibility.py`: zero-dependency end-to-end $N \ne 10$ certificate verifier (`python verify_n10_impossibility.py`).
