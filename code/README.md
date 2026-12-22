# Code

Programs for the paper (`../paper/main.pdf`). Section numbers refer to the paper.

## Hand proofs: arithmetic

- `arithmetic-checks.py` — the arithmetic used in Sections 2–8: the fixed structures allowed by the congruences (Table 1), the orders of 2 modulo q and the types removed by Lander's lemma, the counts for order 29, the largest orbit products for abelian r-groups, the orders of 3, 5, 7, 11, 31 modulo 17 and of 3, 5, 7, 11 modulo 31, |PGL(3,3)|, |PΓL(3,4)|, the partitions of 35, the values c ∈ {1, 7, 13, 19, 25}, and the counts of Section 8. Standard library only.
- `pgl34-facts.py` — for Section 8: the d with −1 ∈ ⟨2⟩ or ⟨17⟩ modulo d (Lemma 8.1), and, by enumerating all 60480 elements of PGL(3, 4), the fixed points of its elements of order 3, 5, 7, the absence of elements of order 9, and the fixed points of the subgroups of its Sylow 3-subgroup D ⋊ ⟨π⟩. Standard library only, a few seconds.

## Section 6: no collineation group Z31 ⋊ Z3

The problem: a 25 × 25 non-negative integer matrix A with row and column sums 22 and A Aᵀ = AᵀA = 34 I + 18 J, invariant under a permutation τ (the same on rows and columns) with c fixed indices and q = (25 − c)/3 three-cycles, with the c × c invariant block ≡ I (mod 3), for c ∈ {1, 7, 13, 19, 25}.

| program | method | used for |
|---|---|---|
| `orbit-search.cpp` | A: rational part (orbit matrix of ⟨σ, τ⟩) row by row, then lift; written from the specification only | c = 25, 19, 13, 7 |
| `extension-check.c` | plain brute force: can one of the 480 partial matrices of A (c = 7, 10 rows) get an 11th row? | c = 7 |
| `rational-part-list.c` | B: lists all rational parts M up to symmetry (first stage of a two-stage search) | c = 25, 19, 13, 7 (none), c = 1 (202 matrices) |
| `full-matrix-search.c` | C: the whole τ-invariant matrix row by row | c = 25, 19, 13 |
| `rational-part-enum.py` | independent enumeration of the rational parts for c = 1 (cliques of cycle rows); needs numpy | c = 1 (130 classes) |
| `rational-part-compare.py` | compares the two lists for c = 1 and writes class representatives | c = 1 |
| `omega-solver.cpp` | ω-part solver (B B* = 34 I over Z[ω]) for each rational part | c = 1, on the 202 matrices of B |
| `omega-solver-independent.cpp` | independent ω-part solver, written from the specification only | c = 1, on the 130 classes |
| `omega-controls.py` | builds control inputs from cyclic designs and checks the independent solver against a numpy brute force | controls |
| `decomposition-identity-check.py` | checks the identities of Lemma 6.2 on 300 random τ-invariant matrices; needs numpy | Lemma 6.2 |

Every program that finds a solution rebuilds it as the full matrix and checks it directly (sums, A Aᵀ, Aᵀ A, τ-invariance, residues).

An earlier exhaustive search for this problem (not included) had a bug — the partial row was kept in a buffer shared by all recursion levels — and its results were withdrawn. None of the programs here derives from it.

## Running

```
bash run.sh          # quick part, about 15 minutes on one core
bash run.sh full     # adds the two omega-part solvers on all rational parts for c = 1 (about 1.5 hours each)
```

Outputs are written to `out/`; compare with `expected/`. Timings and node counts that depend on timing are not expected to match exactly. We ran everything at idle priority (on Windows: `start /low /b /wait bash run.sh`).

`expected/` contains the outputs of `bash run.sh` (quick part, 22 December 2026) and, for the full runs for c = 1, the original outputs:

- `omega-solver-c1-all-part{0,1,2,3}.out` — `omega-solver` on the 202 matrices, in four processes (`T = 4`, `t = 0..3`); every line `nsol=0`, `END total=0`.
- `omega-solver-independent-c1-all-a.out`, `...-b.out` — `omega-solver-independent` on classes 0–64 and 65–129; `solutions=0` for all 130.

## Requirements

gcc/g++ (any C99/C++17 compiler), Python 3 with numpy.
