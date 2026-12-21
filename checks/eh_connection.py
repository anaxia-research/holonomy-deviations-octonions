import sympy as sp
r,th,ph,ps,a=sp.symbols('r theta phi psi a',positive=True)
X=[r,th,ph,ps]
f=1-a**4/r**4
# 1-forms as coefficient lists; 2-forms as antisymmetric matrices
s1=[0,sp.sin(ps),-sp.cos(ps)*sp.sin(th),0]; s2=[0,sp.cos(ps),sp.sin(ps)*sp.sin(th),0]; s3=[0,0,sp.cos(th),1]
def d(w): return sp.Matrix(4,4,lambda i,j: sp.diff(w[j],X[i])-sp.diff(w[i],X[j]))
def wedge(u,v): return sp.Matrix(4,4,lambda i,j: u[i]*v[j]-u[j]*v[i])
z=lambda M: sp.simplify(M)==sp.zeros(4,4)
print("ds1+s2^s3:",z(d(s1)+wedge(s2,s3)),"ds1-s2^s3:",z(d(s1)-wedge(s2,s3)))
e=[[c/sp.sqrt(f) for c in [1,0,0,0]],[r/2*c for c in s1],[r/2*c for c in s2],[r/2*sp.sqrt(f)*c for c in s3]]
q=sp.sqrt(f)/r; c3=sp.sqrt(f)/r+r*sp.diff(f,r)/(2*sp.sqrt(f)); c12=(2-f)/(r*sp.sqrt(f))
W={}
def setw(A,B,coef,k):
    W[(A,B)]=[coef*x for x in e[k]]; W[(B,A)]=[-coef*x for x in e[k]]
c3=(2-f)/(r*sp.sqrt(f)); setw(1,0,q,1); setw(2,0,q,2); setw(3,0,c3,3); setw(3,2,q,1); setw(1,3,q,2); setw(2,1,c12,3)
for A in range(4): W[(A,A)]=[0]*4
ok=True
for A in range(4):
    S=d(e[A])+sum((wedge(W[(A,B)],e[B]) for B in range(4)),sp.zeros(4,4))
    print(A, sp.simplify(S)==sp.zeros(4,4))
# solve for connection coefficients G[A][B][C], omega_AB = sum_C G e^C, antisym in A,B
G={}
syms=[]
for A in range(4):
    for B in range(A+1,4):
        for C in range(4):
            s=sp.Symbol(f'g{A}{B}{C}'); syms.append(s); G[(A,B,C)]=s; G[(B,A,C)]=-s
for A in range(4):
    for C in range(4): G[(A,A,C)]=0
eqs=[]
for A in range(4):
    om=lambda B: [sum(G[(A,B,C)]*e[C][i] for C in range(4)) for i in range(4)]
    S=d(e[A])+sum((wedge(om(B),e[B]) for B in range(4)),sp.zeros(4,4))
    for i in range(4):
        for j in range(i+1,4): eqs.append(sp.simplify(S[i,j]))
sol=sp.solve(eqs,syms,dict=True)[0]
for (A,B,C),s in G.items():
    if A<B:
        v=sp.simplify(sol[s])
        if v!=0: print(f"omega_{A}{B} has e^{C} coeff:", sp.simplify(v))
