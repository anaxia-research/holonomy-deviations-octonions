import sympy as sp
r,th,ph,ps,a=sp.symbols('r theta phi psi a',positive=True)
X=[r,th,ph,ps]
f=1-a**4/r**4
s1=[0,sp.sin(ps),-sp.cos(ps)*sp.sin(th),0]
s2=[0,sp.cos(ps),sp.sin(ps)*sp.sin(th),0]
s3=[0,0,sp.cos(th),1]
dr=[1,0,0,0]
E=[[c/sp.sqrt(f) for c in dr],[r/2*c for c in s1],[r/2*c for c in s2],[r/2*sp.sqrt(f)*c for c in s3]]
E=sp.Matrix(E)  # rows: coframe e^A_mu
g=sp.simplify(E.T*E)
gi=sp.simplify(g.inv())
n=4
Gam=[[[sp.simplify(sum(gi[i,l]*(sp.diff(g[l,j],X[k])+sp.diff(g[l,k],X[j])-sp.diff(g[j,k],X[l])) for l in range(n))/2) for k in range(n)] for j in range(n)] for i in range(n)]
def Riem(i,j,k,l): # R^i_{jkl}
    return sp.diff(Gam[i][j][l],X[k])-sp.diff(Gam[i][j][k],X[l])+sum(Gam[i][k][m]*Gam[m][j][l]-Gam[i][l][m]*Gam[m][j][k] for m in range(n))
Rl={}
import itertools
Rlow=sp.MutableDenseNDimArray.zeros(n,n,n,n)
for i,j,k,l in itertools.product(range(n),repeat=4):
    if i<j and k<l:
        val=sp.simplify(sum(g[i,m]*Riem(m,j,k,l) for m in range(n)))
        Rlow[i,j,k,l]=val; Rlow[j,i,k,l]=-val; Rlow[i,j,l,k]=-val; Rlow[j,i,l,k]=val
Ei=sp.simplify(E.inv())  # columns: frame vectors e_A^mu
def Rf(A,B,C,D):
    return sp.simplify(sum(Rlow[i,j,k,l]*Ei[i,A]*Ei[j,B]*Ei[k,C]*Ei[l,D] for i,j,k,l in itertools.product(range(n),repeat=4) if Rlow[i,j,k,l]!=0))
pairs=[(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
M=sp.Matrix(6,6,lambda p,q: Rf(*pairs[p],*pairs[q]))
print(sp.simplify(M))
# Ricci
Ric=sp.Matrix(4,4,lambda b,d: sp.simplify(sum(Rf(c,b,c,d) for c in range(4))))
print("Ricci:",Ric)
