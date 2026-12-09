# Non-Planar Line-All-Even Sets in $\mathbb{R}^3$ Have Size at Least $12$

Companion artifact repository for **Justin Bronder**, *Non-Planar Line-All-Even Sets in $\mathbb{R}^3$ Have Size at Least $12$* (December 9, 2026), addressing Open Problem 1 of Kalmanovich and Nivasch (`arXiv:2612.11566v1`).

## Main Result

Conditional on Theorem 8.1 of Kalmanovich and Nivasch (`arXiv:2610.38864v1`, stating that every non-planar line-all-even set $S \subset \mathbb{R}^3$ satisfies $n_S(\ell) \ge 8$ for all $\ell \in \mathbb{P}(\mathbb{R}^3)$), there is **no** finite non-planar line-all-even set $S \subset \mathbb{R}^3$ of size $|S| = 10$. Combined with the $40$-point construction of `arXiv:2612.11566v1`, the minimum cardinality $N_{\min}$ of a non-planar line-all-even set in $\mathbb{R}^3$ satisfies

$$12 \le N_{\min} \le 40.$$

The proof combines projection along a forced collinear triple, exact $d_r = 1$ and $d_r = 2$ vertical-plane dichotomies, an exhaustive $8$-element allowable-sequence DAG, a $3$D-symmetric parallelogram twin filter `(S1)+(S2)`, and $113$ explicit Hilbert Nullstellensatz certificates $1 = \sum_k c_k f_k$ over $\mathbb{Q}$ checked by direct polynomial expansion with **zero external dependencies** (`fractions.Fraction` in the Python standard library; no Z3 or SymPy in the trusted computing base).

## Reproducing All Checks

Pure Python 3.10+ standard library only (`~6 s`):

```bash
python verifiers/verify_n10_impossibility.py
python verifiers/verify_lae.py --selftest
```
*(To inspect the $30$-point near-miss having $1$ odd direction out of $146$, run `python verifiers/verify_lae.py --json verifiers/near_miss_30.json`, which reports the diagnostic JSON and exits `1` because `num_odd_dirs = 1`.)*

## Repository Layout

| Path | Contents |
| :--- | :--- |
| [`paper/line_all_even_r3_n10.pdf`](paper/line_all_even_r3_n10.pdf) | Compiled `amsart` short note |
| [`paper/line_all_even_r3_n10.tex`](paper/line_all_even_r3_n10.tex) | Self-contained LaTeX source |
| [`paper/PROOF_N10.md`](paper/PROOF_N10.md) | Markdown proof summary |
| [`paper/STATUS_AND_OPEN_PROBLEMS.md`](paper/STATUS_AND_OPEN_PROBLEMS.md) | Exhausted 3D candidate supports (`19` CP-SAT no-gos), height-rigidity diagnostics, and open frontiers |
| [`verifiers/verify_n10_impossibility.py`](verifiers/verify_n10_impossibility.py) | Standalone stdlib exact-rational verifier (`8`-element DAG + `113/113` expanded $\mathbb{Q}$-Nullstellensatz certificates) |
| [`verifiers/verify_lae.py`](verifiers/verify_lae.py) | Exact rational 3D line-all-even / near-miss diagnostic verifier |
| [`verifiers/near_miss_30.json`](verifiers/near_miss_30.json) | $30$-point non-planar near-miss ($146$ secant directions, only $1$ odd direction) |

## License

Apache-2.0 (see [`LICENSE`](LICENSE)).
