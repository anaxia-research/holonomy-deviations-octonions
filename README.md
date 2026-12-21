# Holonomy Deviations on Calabi–Yau Manifolds and the Algebra of an Octonionic Parent Geometry

Deep Bhattacharjee, Soumendra Nath Thakur, Shounak Bhattacharya, Priyanka Samal.
Version 2 of Preprints 202602.0023 (version 1 was titled *SU(n) Holonomy Deviations in Calabi–Yau Manifolds (CY1–CY4)*).

## Abstract

Levi-Civita transport around a loop deviates from the identity by at most the curvature flux through a spanning
disc; on a Calabi–Yau manifold with holonomy in SU(n) it has complex determinant one, Kähler type never removes the
first-order deviation, and on the Eguchi–Hanson space every small loop deviates. We then prove the algebraic
statements underlying T. P. Singh's parent geometry for gravity and the gauge forces: the split of octonionic turns
into spin-½ turns of space and inner turns, the loci where brackets stop mattering, the Okubo frame CP² with no
Lorentzian metric, and E₈ as the smallest home of the two exceptional derivation algebras, with E₆ commuting with
the geometric SU(3). We also answer an algebraic form of his open question on the chosen idempotent: in the octonion
algebra it defines, the four frame directions associate with an inner direction b only on the plane spanned by the
unit and b, so with the frame as space the choice alone does not separate space from the inner directions.

## Contents

| Path | What it is |
|---|---|
| `paper/Holonomy-Deviations-on-Calabi-Yau-Manifolds-and-the-Algebra-of-an-Octonionic-Parent-Geometry.pdf` | the paper (35 pages) |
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

The checks are numerical confirmations; every theorem is proved analytically in the paper. All checks pass.

## Scope with respect to Singh's note

The paper follows T. P. Singh, *Riemann Meets Ehresmann: In Search of a Parent Geometry*, version 1.4, Zenodo,
21 December 2026, [doi:10.5281/zenodo.25477693](https://doi.org/10.5281/zenodo.25477693). The statements the note labels
as proven or as known algebra are proved in Sections 10–14. For its conjectured step 6 the paper proves where the
brackets stop mattering; the conjecture itself is not proved. Theorem 14.2 answers an algebraic form of the question
the note leaves open on the chosen idempotent X: with the frame as space, the choice of X alone does not make space
and the inner directions part, while the same X singles out an associative quaternion subalgebra on which the
brackets do stop mattering. The note's physical premises (its steps 1, 2 and 4), the items it marks as its picture, the
law of its step 7 (stated in the paper as Condition S), the chosen actions for gravity and for the E₆ Yang–Mills
field, results that depend on Singh's other papers, and the tasks it lists ahead (the one law, emergence, three
families, recovering quantum theory, the mass rule m_u/m_d = 4/9) are not mathematical statements and are not
settled by any theorem here; Section 14.4 lists them.

## Licence

MIT (see `LICENSE`).
