"""Checks of "Step 6 in exact form" (Theorem 10.10), "The chosen idempotent parts space from the frame"
(Corollary 14.3) and "Three copies of the 27" (Corollary 12.2).

For a three-dimensional space S orthogonal to the unit e, with inner directions V = (Re + S)^perp:
  - 'part' tests the three inclusions (Re+S)(Re+S) in Re+S, (Re+S)V + V(Re+S) in V, VV in Re+S;
  - dim N(S,S) is the dimension of { psi : (a psi) b = a (psi b) for all a, b in S }.
Expected: for S = Im H (octonions) and S = Im Q_X (Okubo algebra with unit X): part = True, dim N(S,S) = 4;
for random S, and for random three-dimensional S inside the frame F_X: part = False, dim N(S,S) = 1.
Families: E8 roots grouped by Dynkin labels of an A2 give each weight of 3 and of 3bar exactly 27 times."""
import numpy as np
from itertools import product
rng = np.random.default_rng(7)

# ---------- octonions by Cayley-Dickson from quaternions ----------
def qm(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return np.array([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0])
def qc(a): return a * np.array([1, -1, -1, -1])
def om(x, y):  # (a + b l)(c + d l) = (ac - conj(d) b) + (d a + b conj(c)) l
    a, b, c, d = x[:4], x[4:], y[:4], y[4:]
    return np.concatenate([qm(a, c) - qm(qc(d), b), qm(d, a) + qm(b, qc(c))])
E8 = np.eye(8)

def analyse(mul, basis, unit, S):
    """basis: orthonormal basis (list of vectors, coordinates as arrays); unit e; S: list of 3 vectors orthogonal to e."""
    n = len(basis)
    W = np.array([unit] + list(S)).T                     # columns span Re+S
    Pw = W @ np.linalg.pinv(W)                           # orthogonal projector onto Re+S (orthonormal inner product)
    V = np.linalg.svd(np.eye(n) - Pw)[0][:, :4]          # basis of V = (Re+S)^perp
    Pv = V @ V.T
    def inside(P, z): return np.linalg.norm(z - P @ z) < 1e-9 * max(1, np.linalg.norm(z))
    A = [W[:, k] for k in range(4)]; Vv = [V[:, k] for k in range(4)]
    part = all(inside(Pw, mul(x, y)) for x in A for y in A) and \
           all(inside(Pv, mul(x, v)) and inside(Pv, mul(v, x)) for x in A for v in Vv) and \
           all(inside(Pw, mul(v, w)) for v in Vv for w in Vv)
    rows = []
    for a in S:
        for b in S:
            rows.append(np.array([mul(mul(a, e), b) - mul(a, mul(e, b)) for e in basis]).T)
    M = np.vstack(rows); s = np.linalg.svd(M, compute_uv=False)
    dimN = int(sum(s < 1e-9 * s.max())) + max(0, n - len(s))
    return part, dimN

print("Octonions:")
ImH = [E8[1], E8[2], E8[3]]
print("  S = Im H              : part = %s, dim N(S,S) = %d  (expected True, 4)" % analyse(om, list(E8), E8[0], ImH))
for t in range(3):
    S = np.linalg.qr(np.column_stack([np.r_[0, rng.normal(size=7)] for _ in range(3)]))[0].T
    print("  random S #%d           : part = %s, dim N(S,S) = %d  (expected False, 1)" % ((t,) + analyse(om, list(E8), E8[0], list(S))))

# ---------- Okubo algebra and the octonion product of an idempotent X ----------
mu = (3 + 1j * np.sqrt(3)) / 6
def ok(x, y): return mu * x @ y + (1 - mu) * y @ x - np.trace(x @ y) / 3 * np.eye(3)
B = []
for i in range(3):
    for j in range(i + 1, 3):
        m = np.zeros((3, 3), complex); m[i, j] = m[j, i] = 1; B.append(m)
        m = np.zeros((3, 3), complex); m[i, j] = -1j; m[j, i] = 1j; B.append(m)
B.append(np.diag([1, -1, 0]).astype(complex) / np.sqrt(1)); B.append(np.diag([1, 1, -2]).astype(complex) / np.sqrt(3))
def ip(x, y): return (np.trace(x @ y) / 6).real          # Okubo inner product, N(X) = 1 for X = diag(2,-1,-1)
G = np.array([[ip(a, b) for b in B] for a in B]); L = np.linalg.cholesky(G)
Bo = [sum(c * b for c, b in zip(np.linalg.inv(L)[k], B)) for k in range(8)]   # orthonormal basis
def to_c(z): return np.array([ip(z, b) for b in Bo])
def to_m(c): return sum(ci * b for ci, b in zip(c, Bo))
def run(Xm, label):
    def mul(x, y): xm, ym = to_m(x), to_m(y); return to_c(ok(ok(Xm, xm), ok(ym, Xm)))
    e = to_c(Xm)
    # Q_X = commutant of X; F_X = Q_X^perp
    Cm = np.array([(Xm @ to_m(v) - to_m(v) @ Xm).flatten() for v in np.eye(8)]).T
    Cr = np.vstack([Cm.real, Cm.imag]); Q = np.linalg.svd(Cr)[2][-4:].T            # null space, dim 4
    Pq = Q @ Q.T; F = np.linalg.svd(np.eye(8) - Pq)[0][:, :4]
    ImQ = np.linalg.svd((np.eye(8) - np.outer(e, e)) @ Pq)[0][:, :3]
    print("  %s, S = Im Q_X : part = %s, dim N(S,S) = %d  (expected True, 4)" % ((label,) + analyse(mul, list(np.eye(8)), e, [ImQ[:, k] for k in range(3)])))
    for t in range(2):
        S = F @ np.linalg.qr(rng.normal(size=(4, 3)))[0]
        print("  %s, random 3-dim S in F_X #%d: part = %s, dim N(S,S) = %d  (expected False, 1)" % ((label, t) + analyse(mul, list(np.eye(8)), e, [S[:, k] for k in range(3)])))
print("Okubo algebra, octonion product of an idempotent X:")
run(np.diag([2., -1, -1]).astype(complex), "X = diag(2,-1,-1)")
v = rng.normal(size=3) + 1j * rng.normal(size=3); v /= np.linalg.norm(v)
run(3 * np.outer(v, v.conj()) - np.eye(3), "random X = 3P - I")

# ---------- E8 roots under SU(3) x E6 ----------
roots = []
for i in range(8):
    for j in range(i + 1, 8):
        for s1, s2 in product([1, -1], repeat=2):
            r = np.zeros(8); r[i] = s1; r[j] = s2; roots.append(r)
for s in product([0.5, -0.5], repeat=8):
    if sum(1 for t in s if t < 0) % 2 == 0: roots.append(np.array(s))
roots = np.array(roots)
a1 = np.array([1, -1, 0, 0, 0, 0, 0, 0.]); a2 = np.array([0, 1, -1, 0, 0, 0, 0, 0.])
from collections import Counter
cnt = Counter((int(round(r @ a1)), int(round(r @ a2))) for r in roots)
three = [(1, 0), (-1, 1), (0, -1)]; threebar = [(0, 1), (1, -1), (-1, 0)]
print("E8: %d roots; orthogonal to A2: %d; A2 roots: %d" % (len(roots), cnt[(0, 0)], sum(cnt[w] for w in [(2, -1), (-1, 2), (1, 1), (-2, 1), (1, -2), (-1, -1)])))
print("  multiplicities of the weights of 3   :", [cnt[w] for w in three], " (expected 27 each)")
print("  multiplicities of the weights of 3bar:", [cnt[w] for w in threebar], " (expected 27 each)")
print("  so the 27 of E6 occurs %d times" % (sum(cnt[w] for w in three) // 27))
