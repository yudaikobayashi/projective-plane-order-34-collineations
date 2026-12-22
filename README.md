# Collineations of a projective plane of order 34: order 17 or 31 gives a cyclic group, no perspectivities, no order 29, and Sylow bounds

**Main results.** Let Π be a projective plane of order 34 (none is known) and G = Aut Π.

- **Theorem 1.1.** A collineation of prime order has order 3, 5, 7, 11, 17 or 31, and its fixed structure is one of a short list (for 17: a single flag; for 31: a subplane PG(2, 3); for 3 and 11: an odd number of fixed points).
- **Theorem 1.2.** Π has no perspectivity other than the identity.
- **Theorem 1.3.** Π has no collineation of order 29.
- **Theorem 1.4.** If 17 divides |G|, then G ≅ Z₁₇ (also a corollary of [projective-planes-order-2p-collineations](https://github.com/yudaikobayashi/projective-planes-order-2p-collineations), Corollary 1.8; we give an independent proof).
- **Theorem 1.5.** If 31 divides |G|, then |G| ∈ {31, 93}.
- **Theorem 1.6 (computer).** Π has no collineation group Z₃₁ ⋊ Z₃.
- **Corollary 1.7.** If 31 divides |G|, then G ≅ Z₃₁.
- **Theorem 1.8.** Otherwise G is a {3, 5, 7, 11}-group with |G|₇ ≤ 7, Sylow 11-subgroup elementary abelian of order ≤ 11², |G|₅ ≤ 125, 77 ∤ |G|, and |G|₅ ≤ 5 if 7 | |G|.

In words: a symmetry of a hypothetical plane of order 34 has order built from 3, 5, 7, 11, 17 and 31; a symmetry of order 17 or 31 generates the whole symmetry group; and the remaining symmetry groups have small Sylow subgroups for 5, 7 and 11.

> **Status.** **Not peer reviewed.** Theorems 1.1–1.5 and 1.8 are proved by hand in the paper; each was re-derived in a separate, independent check (which found one omission in the proof of Theorem 1.4, a wrong count in Theorem 1.8(b) and a missing hypothesis in Theorem 1.8(d); all are corrected), and the whole paper was re-checked once more independently. The exclusion of even numbers of fixed points for the primes 3, 11, 17 and 397 is a special case of Lander's theorem (1981) and is not new; Theorem 1.4 is not new either (see above).
> **Theorem 1.6 is a computer result.** The cases c = 25 and 19 are also done by hand. The cases c = 13 and 7 were decided by three and two independently written programs, and c = 1 by two independent enumerations of the rational part and two independently written solvers for the ω-part; all programs were checked on positive controls (PG(2, 3), PG(2, 5), the Fano plane, a Paley matrix, and a small design counted by constraint programming). There is no control at the real size with a planted solution. An earlier exhaustive search had a programming error and its results were withdrawn; it is not used. See Section 7 of the paper.
> Most derivations and programs were made by AI (Claude, Anthropic) under the author's direction.

## Terms

- A **projective plane of order n** has n² + n + 1 points and as many lines; every line has n + 1 points, every point is on n + 1 lines, two points span one line and two lines meet in one point. For n = 34 there are 1191 = 3 · 397 points.
- A **collineation** is a permutation of the points that maps lines to lines; Aut Π is the group of all of them. Its order is odd (Hughes 1957), so it is solvable.
- A **perspectivity** with centre P and axis L fixes every point of L and every line through P (an elation if P ∈ L, a homology if P ∉ L).
- A **semi-elation** (a name used in the order-2p repository, not a standard term) fixes exactly one point P and exactly one line L, with P ∈ L.
- An **antiflag** type of a collineation of prime order: the fixed points are a point P and k points of a line L ∌ P, and the fixed lines are L and the lines joining P to those k points.
- The **orbit matrix** of a collineation group records, for each orbit of lines and each orbit of points, how many points of the orbit lie on a line of the orbit.

## Results

Numbers as in the paper ([`paper/main.pdf`](paper/main.pdf)).

- **Theorem 1.1** (fixed structures). Order 3: antiflag with k ∈ {2, 8, 14, 20, 26, 32}, or a subplane PG(2, 4). Order 5: antiflag with k = 0, or PG(2, 4). Order 7: antiflag with k = 0. Order 11: antiflag with k ∈ {2, 24}. Order 17: semi-elation. Order 31: PG(2, 3). *Proof idea:* congruences and Bruck's bound give the candidates; Lander's lemma (the number of fixed points is odd when the order of 2 modulo q is even, since 34 = 2 · 17) removes the even ones for 3, 11, 17, 397; an elation of order 17 is excluded by the order-2p repository.
- **Theorem 1.2** (no perspectivities): elations of order 2 or 17 and homologies of order 3 or 11 (36 fixed points) are excluded.
- **Theorem 1.3** (order 29 fixing a subplane of order 5). *Proof idea:* a line missing the subplane has only 4 points on no line of the subplane, too few for its 28 images to meet it.
- **Theorem 1.4** (order 17). *Proof idea:* the centraliser of a semi-elation is ⟨σ⟩ (it acts on the two σ-orbits of the fixed line), so Burnside gives a normal complement K on which σ acts fixed-point-freely; every possible prime of K is a primitive root modulo 17, so an abelian subgroup would need order ≥ r¹⁶, more than the plane allows.
- **Theorem 1.5** (order 31). *Proof idea:* σ fixes a PG(2, 3); the normaliser acts on it through a 3-group, an element of order 3 cannot commute with σ (count fixed points mod 3), and a fixed-point-free action of σ on the Fitting subgroup is impossible (orders of r modulo 31, and for r = 5 a bound on 5-groups fixing PG(2, 4)'s).
- **Theorem 1.6** (Z₃₁ ⋊ Z₃, computer). The element τ of order 3 is an antiflag with f = c + 2 fixed points, c ∈ {1, 7, 13, 19, 25}; the orbit matrix of σ on the 25 free orbits is a τ-invariant 25 × 25 matrix with A Aᵀ = 34 I + 18 J. Splitting it into a rational part and an ω-part (B B* = 34 I over Z[ω]), the searches show: no rational part for c = 7, 13, 19, 25; 130 classes for c = 1, none with an ω-part.
- **Theorem 1.8** (other primes): Sylow 7 has order ≤ 7 and |C_G(σ₇)| ∈ {7, 21, 35}; Sylow 11 is elementary abelian of order ≤ 121 and C_G(σ₁₁) is a {3, 11}-group; Sylow 5 has order ≤ 125; no Hall {7, 11}-subgroup; a Hall {5, 7}-subgroup is cyclic.

**Not excluded.** A single semi-elation of order 17, a single collineation of order 31, the types of order 3, 5, 7, 11 of Theorem 1.1, and every group allowed by Theorem 1.8. There is no bound for the Sylow 3-subgroup beyond 3¹³ for abelian 3-subgroups.

**Dependencies.** Hughes (1957): |G| is odd (a self-contained proof is in the order-2p repository, Proposition 2.2); Feit–Thompson; Bruck's bound on subplanes; Lander (1981), in the special case proved in the order-2p repository (Lemma 3.2); Lemma 3.1 and Corollary 1.2 of the order-2p repository (fixed structure of an element of order p, and no elation of order p, in a plane of order 2p); the uniqueness of the planes of orders 3 and 4; standard group theory.

## Contents

- Paper: [`paper/main.pdf`](paper/main.pdf) (source `paper/main.tex`).
- Code: [`code/`](code/): `arithmetic-checks.py` (arithmetic of the hand proofs), and for Section 7 the searches `orbit-search.cpp`, `rational-part-list.c`, `full-matrix-search.c`, `extension-check.c`, `rational-part-enum.py`, `rational-part-compare.py`, `omega-solver.cpp`, `omega-solver-independent.cpp`, `omega-controls.py`, `decomposition-identity-check.py`; see [`code/README.md`](code/README.md). Expected outputs in `code/expected/`.

## Reproduction

```
cd code
bash run.sh          # about 15 minutes; writes out/*.out, compare with expected/
bash run.sh full     # adds the full runs for c = 1 (about 1.5 hours per solver)
```

gcc/g++ and Python 3 with numpy. Paper: `pdflatex main.tex` (twice) in `paper/`.

## Related repositories

- [projective-planes-order-2p-collineations](https://github.com/yudaikobayashi/projective-planes-order-2p-collineations): planes of order 2p; contains Theorem 1.4 as Corollary 1.8(a), and the lemmas used here.
- [projective-planes-subplane-fixing-collineations](https://github.com/yudaikobayashi/projective-planes-subplane-fixing-collineations): collineations of prime order n − m fixing a subplane of order m (the orbit-matrix form of Theorem 1.3).

## How to cite

```bibtex
@misc{Kobayashi2026order34,
  author       = {Yudai Kobayashi},
  title        = {Collineations of a projective plane of order 34},
  year         = {2026},
  howpublished = {\url{https://github.com/yudaikobayashi/projective-plane-order-34-collineations}},
  note         = {Not peer reviewed}
}
```

Machine-readable: [`CITATION.cff`](CITATION.cff).

## Licence

Paper and text: CC BY 4.0 (attribution required). Code: MIT. See [`LICENSE`](LICENSE) and [`code/LICENSE`](code/LICENSE).

## References

- R. H. Bruck, Difference sets in a finite group, *Trans. Amer. Math. Soc.* 78 (1955), 464–481.
- R. H. Bruck and H. J. Ryser, The nonexistence of certain finite projective planes, *Canad. J. Math.* 1 (1949), 88–93.
- P. Dembowski, *Finite Geometries*, Springer, 1968.
- W. Feit and J. G. Thompson, Solvability of groups of odd order, *Pacific J. Math.* 13 (1963), 775–1029.
- D. Gorenstein, *Finite Groups*, Harper & Row, 1968.
- C. Y. Ho, Finite projective planes that admit a strongly irreducible collineation group, *Canad. J. Math.* 37 (1985), 579–611.
- C. Y. Ho, Projective planes of order 15 and other odd composite orders, *Geom. Dedicata* 27 (1988), 49–64.
- D. R. Hughes, Generalized incidence matrices over group algebras, *Illinois J. Math.* 1 (1957), 545–551.
- D. R. Hughes, Collineations and generalized incidence matrices, *Trans. Amer. Math. Soc.* 86 (1957), 284–296.
- C. W. H. Lam, L. Thiel and S. Swiercz, The non-existence of finite projective planes of order 10, *Canad. J. Math.* 41 (1989), 1117–1123.
- E. S. Lander, Symmetric designs and self-dual codes, *J. London Math. Soc. (2)* 24 (1981), 193–204.
