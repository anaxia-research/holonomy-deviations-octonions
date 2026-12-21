# holonomy-deviations-octonions

Code accompanying the paper **"SU(n) Holonomy Deviations in Calabi-Yau Manifolds (CY1-CY4)"** (version 2),
by Deep Bhattacharjee, Thakur, Bhattacharya and Samal (Preprints.org 202602.0023).

The paper proves every statement analytically. The scripts here are independent symbolic and numerical checks of those statements.

| Script | What it checks |
|---|---|
| `checks/eguchi_hanson.py` | Riemann and Ricci tensors of the Eguchi-Hanson metric; Weyl eigenvalues (-4, -4, 8) a^4/r^6 |
| `checks/eh_connection.py` | Cartan connection forms of the Eguchi-Hanson coframe |
| `checks/octonions.py` | Octonion identities, the split automorphisms (inner turns and spin-1/2 space turns), associativity loci and collapse dimensions 4/2/1, associator orientation |
| `checks/okubo_octonion.py` | Okubo identities, the octonion product defined by an idempotent, coassociative tangent spaces |
| `checks/okubo_e8.py` | Okubo idempotents and composition; E8 roots and the centraliser of A2 (E6) |

Each script's output is stored beside it as `*.out.txt`.

## Running

```
pip install numpy sympy
python3 checks/octonions.py
```

Python 3 with numpy is enough for the octonion, Okubo and E8 checks; the Eguchi-Hanson scripts also need sympy.

## Corresponding author

Deep Bhattacharjee (itsdeep@live.com)
