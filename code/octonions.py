# Octonion checks via Cayley-Dickson: O = H + H l, (a,b)(c,d) = (ac - conj(d) b, d a + b conj(c))
import numpy as np
rng=np.random.default_rng(1)
def qmul(p,q):
    a1,b1,c1,d1=p; a2,b2,c2,d2=q
    return np.array([a1*a2-b1*b2-c1*c2-d1*d2, a1*b2+b1*a2+c1*d2-d1*c2, a1*c2-b1*d2+c1*a2+d1*b2, a1*d2+b1*c2-c1*b2+d1*a2])
def qc(p): return np.array([p[0],-p[1],-p[2],-p[3]])
def omul(x,y):
    a,b=x[:4],x[4:]; c,d=y[:4],y[4:]
    return np.concatenate([qmul(a,c)-qmul(qc(d),b), qmul(d,a)+qmul(b,qc(c))])
def ass(x,y,z): return omul(omul(x,y),z)-omul(x,omul(y,z))
R=lambda: rng.normal(size=8)
# norm multiplicative
x,y=R(),R(); print("norm mult err", abs(np.linalg.norm(omul(x,y))-np.linalg.norm(x)*np.linalg.norm(y)))
# alternativity
print("alt err", np.abs(ass(x,x,y)).max(), np.abs(ass(x,y,y)).max())
# Thm C: phi_{p,q}(a,b) = (p a pbar, q b pbar) automorphism
def unitq(): v=rng.normal(size=4); return v/np.linalg.norm(v)
p,q=unitq(),unitq()
def phi(x): a,b=x[:4],x[4:]; return np.concatenate([qmul(qmul(p,a),qc(p)), qmul(qmul(q,b),qc(p))])
print("phi aut err", np.abs(phi(omul(x,y))-omul(phi(x),phi(y))).max())
# Thm D: for a,b in H (generic), N(a,b) = {psi: [a,psi,b]=0} has dim 4 = H
a=np.concatenate([R()[:4],np.zeros(4)]); b=np.concatenate([R()[:4],np.zeros(4)])
M=np.array([ass(a,np.eye(8)[i],b) for i in range(8)]).T
print("dim N(a,b) for a,b in H:", 8-np.linalg.matrix_rank(M,1e-9))
# generic a,b in O
a,b=R(),R(); M=np.array([ass(a,np.eye(8)[i],b) for i in range(8)]).T
print("dim N(a,b) generic:", 8-np.linalg.matrix_rank(M,1e-9))
# intersections: all space a in Im H, inner b = l
E=np.eye(8); l=E[4]
rows=[]
for i in [1,2,3]:
    rows+= [ass(E[i],E[j],l) for j in range(8)]
M=np.concatenate([np.array([ass(E[i],E[j],l) for j in range(8)]).T for i in [1,2,3]])
print("dim N(ImH, l):", 8-np.linalg.matrix_rank(M,1e-9))
M=np.concatenate([np.array([ass(E[1],E[j],E[k]) for j in range(8)]).T for k in [4,5,6,7]])
print("dim N(i, Hl):", 8-np.linalg.matrix_rank(M,1e-9))
M=np.concatenate([np.array([ass(E[i],E[j],E[k]) for j in range(8)]).T for i in [1,2,3] for k in [4,5,6,7]])
print("dim N(ImH, Hl):", 8-np.linalg.matrix_rank(M,1e-9))
# Thm H: associator of orthonormal triple in H l lies in H l with norm 2
for t in range(3):
    V=np.linalg.qr(rng.normal(size=(4,4)))[0]
    u=[np.concatenate([np.zeros(4),V[:,k]]) for k in range(4)]
    A=ass(u[0],u[1],u[2]); print("assoc in Hl: H-part", np.abs(A[:4]).max().round(12), "norm", np.linalg.norm(A).round(12), "<A,u3>", np.dot(A,u[3]).round(10), "det", np.linalg.det(V).round(6))
# Thm C rigidity: elements acting trivially on Hl must be trivial on Im H
# N(ImH, {b}) for generic b not in H, and two b's
def Nspace(S,I):
    M=np.concatenate([np.array([ass(a,E[j],b) for j in range(8)]).T for a in S for b in I])
    return 8-np.linalg.matrix_rank(M,1e-9)
b=R(); b2=R()
print("dim N(ImH,{b}) generic b:", Nspace([E[1],E[2],E[3]],[b]))
print("dim N(ImH,{b,b2}):", Nspace([E[1],E[2],E[3]],[b,b2]))
h=np.concatenate([R()[:4],np.zeros(4)]); h[0]=0
print("dim N(ImH,{h,b}) h in ImH:", Nspace([E[1],E[2],E[3]],[h,b]))
print("dim N(ImH,{h}):", Nspace([E[1],E[2],E[3]],[h]))
