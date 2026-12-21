# Holonomy Deviations from Calabi–Yau Manifolds to Octonions

Deep Bhattacharjee, Soumendra Nath Thakur, Shounak Bhattacharya, Priyanka Samal.
Version 2 of Preprints 202602.0023 (version 1 was titled *SU(n) Holonomy Deviations in Calabi–Yau Manifolds (CY1–CY4)*).

## Abstract

Levi-Civita transport around a loop deviates from the identity by at most the curvature flux through a spanning
disc; on a Calabi–Yau manifold with holonomy in SU(n) it has complex determinant one, Kähler type never removes the
first-order deviation, and on the Eguchi–Hanson space every small loop deviates. We then prove the algebra of
T. P. Singh's parent geometry for gravity and the gauge forces. Octonionic turns split into spin-½ turns of space and
inner turns. Space and the inner directions part exactly when the brackets stop mattering on space, that is, exactly
when space is the imaginary part of a quaternion subalgebra; this is his conjectured step 6 in exact form. For an
Okubo idempotent, space is the three directions commuting with it and the four frame directions are the inner
directions; no three frame directions can be space. The idempotents form CP² with no Lorentzian metric, E₈ is the
smallest home of the two exceptional derivation algebras, and it contains exactly three copies of the 27 of the E₆
commuting with the geometric SU(3).

## Contents

| Path | What it is |
|---|---|
| `paper/Holonomy-Deviations-from-Calabi-Yau-Manifolds-to-Octonions.pdf` | the paper (37 pages) |
| `paper/main.tex` | its LaTeX source (single file, builds with pdflatex) |
| `code/` | independent numerical and symbolic checks (Appendix D of the paper), each with its output `*.out.txt` |

The scripts need Python 3 with numpy (and sympy for the two Eguchi–Hanson scripts):

| Script | Checks |
|---|---|
| `eguchi_hanson.py` | Riemann and Ricci tensors of the Eguchi–Hanson metric (Proposition 6.3) |
| `eh_connection.py` | Cartan connection forms of the Eguchi–Hanson coframe (Proposition 6.3) |
| `octonions.py` | octonion identities, the split automorphisms, associativity loci, associator orientation (Section 10) |
| `okubo_octonion.py` | Okubo identities, the octonion product of an idempotent, coassociative tangent spaces (Section 13) |
| `okubo_e8.py` | Okubo idempotents; E₈ roots and centralisers of A₂ (Sections 12–13) |
| `frame_brackets.py` | the associativity sets of the frame of an Okubo idempotent (Theorem 14.2) |
| `part_check.py` | step 6 in exact form (Theorem 10.10, Corollary 14.3) and the three copies of the 27 of E₆ in E₈ (Corollary 12.2) |

The checks are numerical confirmations; every theorem is proved analytically in the paper. All checks pass.

## Scope with respect to Singh's note

The paper follows T. P. Singh, *Riemann Meets Ehresmann: In Search of a Parent Geometry*, version 1.4, Zenodo,
21 December 2026, [doi:10.5281/zenodo.25477693](https://doi.org/10.5281/zenodo.25477693).

- The statements the note labels as proven or as known algebra are proved in Sections 10–14.
- Its conjectured step 6 is proved in exact form (Theorem 10.10): space and the inner directions part exactly when
  the brackets stop mattering on space, exactly when space is the imaginary part of a quaternion subalgebra.
- For the chosen idempotent X, the directions commuting with X part as space from the four frame directions, and
  the algebraic content of the law of step 7 holds at every idempotent (Corollary 14.3); no three frame directions
  can be space (Theorem 14.2).
- The algebraic count of three families, three copies of the 27 of E₆ in E₈ rotated by the geometric SU(3), is
  Corollary 12.2.
- Not mathematical statements, listed in Section 14.4: the physical premises (steps 1, 2 and 4), the items the note
  marks as its picture, the dynamics behind the law of step 7, the chosen actions for gravity and for the E₆
  Yang–Mills field, results that depend on Singh's other papers, the identification of the three copies of the 27
  with the observed families, and the recovery of quantum theory. The mass rule m_u/m_d = 4/9 ≈ 0.444 lies 0.9 and
  2.1 standard deviations below the lattice values 0.465 ± 0.024 and 0.485 ± 0.019 quoted in the note.

## Licence

MIT (see `LICENSE`).
