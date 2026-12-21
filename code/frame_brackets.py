"""Check of the theorem "Choosing the idempotent does not separate" (Section 14).
In the octonion algebra (P, <>_X) defined by the Okubo idempotent X = diag(2,-1,-1), with frame F = T_X E (the
off-diagonal block coupling index 0 with indices 1, 2) and quaternion subalgebra Q_X, compute dimensions of
   N(S, I) = { psi : (a <> psi) <> b = a <> (psi <> b) for all a in S, b in I }
as the null space of the stacked linear maps psi -> associator-type differences, for:
   S = F with I = Im Q_X, I = F, I = {b} for random b (expected dims 1, 1, 2), and I = {b, b'} (expected 1);
   S = Im Q_X with I = Im Q_X (expected 4: the quaternion Q_X, as in Corollary 10.8(a)).
Also checks that R X + R b is contained in N(F, {b})."""
import numpy as np
mu = (3 + 1j * np.sqrt(3)) / 6
def ok(x, y): return mu * x @ y + (1 - mu) * y @ x - np.trace(x @ y) / 3 * np.eye(3)
X = np.diag([2., -1, -1]).astype(complex)
def dm(x, y): return ok(ok(X, x), ok(y, X))
B = []
for i in range(3):
    for j in range(i + 1, 3):
        m = np.zeros((3, 3), complex); m[i, j] = m[j, i] = 1; B.append(m)
        m = np.zeros((3, 3), complex); m[i, j] = -1j; m[j, i] = 1j; B.append(m)
B.append(np.diag([1, -1, 0]).astype(complex)); B.append(np.diag([1, 1, -2]).astype(complex) / np.sqrt(3))
# real coordinates on Herm_0(3) (8-dim) via least squares in the basis B
M = np.array([b.flatten() for b in B]).T
def coords(z): c = np.linalg.lstsq(M, z.flatten(), rcond=None)[0]; return c.real
F = [B[0], B[1], B[2], B[3]]                                   # frame T_X E
ImQ = [B[4], B[5], np.diag([0, 1, -1]).astype(complex)]         # Im Q_X = Q_X ∩ X^perp
Q = [X] + ImQ                                                    # quaternion subalgebra Q_X (unit X)
def Ndim(S, I):
    rows = []
    for a in S:
        for b in I:
            cols = []
            for e in B:
                d = dm(dm(a, e), b) - dm(a, dm(e, b))
                cols.append(coords(d))
            rows.append(np.array(cols).T)
    A = np.vstack(rows)
    s = np.linalg.svd(A, compute_uv=False)
    return int(sum(s < 1e-9 * s.max())) + max(0, 8 - len(s)), A
rng = np.random.default_rng(1)
def rnd(): c = rng.normal(size=8); return sum(ci * b for ci, b in zip(c, B))
print("dim N(F, Im Q_X)          =", Ndim(F, ImQ)[0], " (expected 1: R X)")
print("dim N(F, F)               =", Ndim(F, F)[0], " (expected 1: R X)")
print("dim N(Im Q_X, Im Q_X)     =", Ndim(ImQ, ImQ)[0], " (expected 4: Q_X)")
for t in range(5):
    b = rnd(); b2 = rnd()
    d1, A = Ndim(F, [b]); d2, _ = Ndim(F, [b, b2])
    res = max(np.abs(A @ coords(v)).max() for v in (X, b))
    print("random b #%d: dim N(F,{b}) = %d (expected 2), dim N(F,{b,b'}) = %d (expected 1), |X, b in kernel residual| = %.1e" % (t, d1, d2, res))
