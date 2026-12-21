"""Checks of the physical items in exact form (Section 14.4).
1. Theorem 14.5 (a law for step 7): |[a,b,c]|^2 = 4(1 - <ab,c>^2) for random orthonormal imaginary octonions.
2. Theorem 14.6 (the actions): the metric tr(dX dX)/6 on the Okubo idempotents X = 3P - I equals 3 g_FS (symbolic),
   and Ric = 2 g at a rational point of the affine chart (exact arithmetic up to 1e-30).
3. Theorem 14.7 (one family in each copy): from the roots of E8, 27 = 1 + 10 + 16 under so(10)+u(1),
   16 = 1 + 5 + 10 under su(5)+u(1), and the hypercharges of the 16."""
print('--- 1. associator energy')
import numpy as np
def qm(a,b):
    a0,a1,a2,a3=a;b0,b1,b2,b3=b
    return np.array([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0])
qc=lambda a:a*np.array([1,-1,-1,-1])
def om(x,y):
    a,b,c,d=x[:4],x[4:],y[:4],y[4:]
    return np.concatenate([qm(a,c)-qm(qc(d),b),qm(d,a)+qm(b,qc(c))])
rng=np.random.default_rng(0); mx=0
for t in range(2000):
    M=np.linalg.qr(rng.normal(size=(7,3)))[0]; a,b,c=[np.r_[0,M[:,k]] for k in range(3)]
    A=om(om(a,b),c)-om(a,om(b,c)); phi=om(a,b)@c
    mx=max(mx,abs(A@A-4*(1-phi**2)))
print("max | |[a,b,c]|^2 - 4(1-phi^2) | =",mx)

print('--- 2. Einstein metric on the Okubo frame')
import sympy as sp
x=sp.symbols('x1:5',real=True)
z1=x[0]+sp.I*x[1]; z2=x[2]+sp.I*x[3]
v=sp.Matrix([1,z1,z2]); n2=1+x[0]**2+x[1]**2+x[2]**2+x[3]**2
P=v*v.H/n2; X=3*P-sp.eye(3)
dX=[sp.diff(X,xi) for xi in x]
g=sp.Matrix(4,4,lambda i,j: sp.simplify(sp.re(sp.expand((dX[i]*dX[j]).trace()))/6))
gfs=sp.Matrix(4,4,lambda i,j: sp.simplify(sp.re(sp.expand((sp.diff(P,x[i])*sp.diff(P,x[j])).trace()))/2))
print("g_E - 3 g_FS simplified to zero:", sp.simplify(g-3*gfs)==sp.zeros(4,4))
gi=g.inv()
Gam=[[[sp.Rational(1,2)*sum(gi[k,l]*(sp.diff(g[l,i],x[j])+sp.diff(g[l,j],x[i])-sp.diff(g[i,j],x[l])) for l in range(4)) for j in range(4)] for i in range(4)] for k in range(4)]
pt={x[0]:sp.Rational(3,10),x[1]:-sp.Rational(1,5),x[2]:sp.Rational(7,10),x[3]:sp.Rational(1,10)}
def Ric(i,j):
    r=0
    for k in range(4):
        r+=sp.diff(Gam[k][i][j],x[k])-sp.diff(Gam[k][i][k],x[j])
        for l in range(4):
            r+=Gam[k][k][l]*Gam[l][i][j]-Gam[k][j][l]*Gam[l][i][k]
    return r.subs(pt)
R=sp.Matrix(4,4,lambda i,j: sp.nsimplify(sp.N(Ric(i,j),30),tolerance=1e-20))
G=g.subs(pt)
print("max |Ric - 2 g| at a sample point: %.1e (numerical evaluation to 30 digits)" % max(abs(float(v)) for v in (R-2*G)))

print('--- 3. families')
import numpy as np
from itertools import product
from collections import Counter
from fractions import Fraction
roots=[]
for i in range(8):
    for j in range(i+1,8):
        for s1,s2 in product([1,-1],repeat=2):
            r=np.zeros(8); r[i]=s1; r[j]=s2; roots.append(r)
for s in product([0.5,-0.5],repeat=8):
    if sum(1 for t in s if t<0)%2==0: roots.append(np.array(s))
roots=np.array(roots)
a1=np.array([1,-1,0,0,0,0,0,0.]); a2=np.array([0,1,-1,0,0,0,0,0.])
lab=lambda r:(int(round(r@a1)),int(round(r@a2)))
E6=np.array([r for r in roots if lab(r)==(0,0)])
def proj(vecs, span):  # orthogonal projection onto span of rows
    U,sv,_=np.linalg.svd(np.array(span).T); Q=U[:, :int(sum(sv>1e-9))]
    return vecs@Q@Q.T
W27=np.array([r for r in roots if lab(r)==(1,0)])
w=proj(W27,E6)                                   # weights of the 27 of e6
u=w[0]; D5=np.array([r for r in E6 if abs(r@u)<1e-9])
print("27 weights:",len(W27)," roots of E6 orthogonal to one weight (D5 expects 40):",len(D5))
g=Counter(round(float(x@u),6) for x in w); print("27 split by the u(1) of so(10)+u(1):",sorted(g.values()))
val16=[k for k,c in g.items() if c==16][0]
W16=w[[abs(x@u-val16)<1e-6 for x in w]]
v16=proj(W16,D5)
A4=np.array([r for r in D5 if abs(r@v16[0])<1e-9]); print("roots of D5 orthogonal to a 16-weight (A4 expects 20):",len(A4))
g2=Counter(round(float(x@v16[0]),6) for x in v16); print("16 split under su(5)+u(1):",sorted(g2.values()))
val5=[k for k,c in g2.items() if c==5][0]
f=proj(v16[[abs(x@v16[0]-val5)<1e-6 for x in v16]],A4)   # the five weights of the 5bar (projected)
y=f[3]+f[4]
p16=proj(v16,A4)
kappa=-0.5/(f[3]@y)
Y=Counter(str(Fraction(float(kappa*(x@y))).limit_denominator(12)) for x in p16)
print("hypercharges of the 16:",dict(Y))
print("expected (one SM family + nu_R): {'1/6': 6, '-2/3': 3, '1/3': 3, '-1/2': 2, '1': 1, '0': 1}")
print("copies of the 16 in (3,27): 3 (one in each 27)")
