# Holonomy Deviations from Calabi–Yau Manifolds to Octonions

Deep Bhattacharjee, Soumendra Nath Thakur, Shounak Bhattacharya, Priyanka Samal.
Version 2 of Preprints 202602.0023 (version 1 was titled *SU(n) Holonomy Deviations in Calabi–Yau Manifolds (CY1–CY4)*).

## Abstract

Levi-Civita transport around a loop deviates from the identity by at most the curvature flux through a spanning
disc; on a Calabi–Yau manifold with holonomy in SU(n) it has complex determinant one, Kähler type never removes the
first-order deviation, and on the Eguchi–Hanson space every small loop deviates. We then prove the algebra of
T. P. Singh's parent geometry for gravity and the gauge forces. Space and the inner directions part exactly when the
brackets stop mattering on space, which is his step 6 in exact form, and exactly at the zeros of an associator
energy, which gives a law for his step 7. For an Okubo idempotent, space is the three directions commuting with it
and the four frame directions are inner. The idempotents form CP², whose metric from the algebra solves Einstein's
equations with Λ = 2 and admits no Lorentzian form; E₈ is the smallest home of the two exceptional derivation
algebras, and each of its three copies of the 27 of E₆ contains one Standard Model family.

## Contents

| Path | What it is |
|---|---|
| `paper/Holonomy-Deviations-from-Calabi-Yau-Manifolds-to-Octonions.pdf` | the paper (39 pages) |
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
| `physics_check.py` | associator energy (Theorem 14.5), Einstein metric on the Okubo frame (Theorem 14.6), Standard Model hypercharges in each 27 (Theorem 14.7) |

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
- The physical items in exact form (Section 14.4): the premises force the octonions (Proposition 14.4); a law for
  step 7 is that space minimise the associator energy |[a,b,c]|² = 4(1 − ⟨ab,c⟩²), whose zeros are exactly the
  parted spaces (Theorem 14.5); the metric of the Okubo frame is 3 g_FS, Einstein with Λ = 2, and its Levi-Civita
  connection is Yang–Mills (Theorem 14.6); each of the three copies of the 27 contains one 16 of SO(10) with the
  hypercharges of one family of quarks and leptons (Theorem 14.7).
- Questions about nature: the mass rule m_u/m_d = 4/9 ≈ 0.444 lies 0.9 and 2.1 standard deviations below the
  FLAG 2024 averages 0.465(24) and 0.485(19); the recovery of quantum theory from trace dynamics is a programme of
  physics.

## Licence

MIT (see `LICENSE`).
