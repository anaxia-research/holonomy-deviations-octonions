# holonomy-deviations-octonions

Code accompanying the paper **"Holonomy Deviations from Calabi-Yau Manifolds to Octonions"** (version 2),
by Deep Bhattacharjee, Thakur, Bhattacharya and Samal (Preprints.org 202602.0023).

The paper proves every statement analytically. The scripts here are independent symbolic and numerical checks of those statements.

| Script | What it checks |
|---|---|
| `checks/eguchi_hanson.py` | Riemann and Ricci tensors of the Eguchi-Hanson metric; Weyl eigenvalues (-4, -4, 8) a^4/r^6 |
| `checks/eh_connection.py` | Cartan connection forms of the Eguchi-Hanson coframe |
| `checks/octonions.py` | Octonion identities, the split automorphisms (inner turns and spin-1/2 space turns), associativity loci and collapse dimensions 4/2/1, associator orientation |
| `checks/okubo_octonion.py` | Okubo identities, the octonion product defined by an idempotent, coassociative tangent spaces |
| `checks/okubo_e8.py` | Okubo idempotents and composition; E8 roots and the centraliser of A2 (E6) |
| `checks/frame_brackets.py` | In the octonion algebra of an Okubo idempotent X: associativity sets of the frame and the inner directions |
| `checks/part_check.py` | Space and inner directions part exactly when the brackets stop mattering on space; the three copies of the 27 of E6 in E8 |
| `checks/physics_check.py` | Associator energy, the Einstein metric 3 g_FS on the Okubo frame (sympy, about 45 s), and the Standard Model hypercharges of each 16 inside the 27s |

Each script's output is stored beside it as `*.out.txt`.

## Running

```
pip install numpy sympy
python3 checks/octonions.py
```

Python 3 with numpy is enough for the octonion, Okubo and E8 checks; the Eguchi-Hanson scripts also need sympy.

## Corresponding author

Deep Bhattacharjee (itsdeep@live.com)
