import numpy as np, itertools
mu=(3+1j*np.sqrt(3))/6
def ok(x,y): return mu*x@y+(1-mu)*y@x-np.trace(x@y)/3*np.eye(3)
e=np.diag([2.,-1,-1]).astype(complex)
def dm(x,y): return ok(ok(e,x),ok(y,e))
# basis of Herm_0(3)
B=[]
for i in range(3):
    for j in range(i+1,3):
        m=np.zeros((3,3),complex); m[i,j]=m[j,i]=1; B.append(m)
        m=np.zeros((3,3),complex); m[i,j]=-1j; m[j,i]=1j; B.append(m)
B.append(np.diag([1,-1,0]).astype(complex)); B.append(np.diag([1,1,-2]).astype(complex)/np.sqrt(3))
ip=lambda x,y: np.trace(x@y).real/6
G=np.array([[ip(a,b) for b in B] for a in B]); print("Gram diag",np.round(np.diag(G),3))
print("unit check:", np.abs(dm(e,B[0])-B[0]).max(), np.abs(dm(B[3],e)-B[3]).max())
N=lambda z: ip(z,z)
rng=np.random.default_rng(0)
def rnd(): c=rng.normal(size=8); return sum(ci*b for ci,b in zip(c,B))
x,y=rnd(),rnd(); print("composition:", N(dm(x,y))-N(x)*N(y)/N(e))
# tangent T = off-diagonal blocks coupling index0 with 1,2: B[0..3]; complement Q = span{e, block (1,2) Herm}
T=[B[0],B[1],B[2],B[3]]
Q=[e,B[4],B[5],B[6]]
def inspan(z,S):
    M=np.array([s.flatten() for s in S]).T; c=np.linalg.lstsq(M,z.flatten(),rcond=None)[0]; return np.abs(M@c-z.flatten()).max()
print("Q closed:", max(inspan(dm(a,b),Q) for a in Q for b in Q))
ass=lambda a,b,c: dm(dm(a,b),c)-dm(a,dm(b,c))
print("Q associative:", max(np.abs(ass(a,b,c)).max() for a in Q for b in Q for c in Q))
print("T perp Q:", max(abs(ip(a,b)) for a in T for b in Q))
# associator of orthonormal triple in T lies in T, norm 2*N...
Tn=[t/np.sqrt(N(t)) for t in T]
for (i,j,k,l) in [(0,1,2,3),(0,2,3,1),(1,2,3,0)]:
    A=ass(Tn[i],Tn[j],Tn[k]); print("assoc in T:", inspan(A,T).round(10), "norm", np.sqrt(N(A)/N(e)).round(6) if False else np.sqrt(N(A)).round(6), "along 4th", ip(A,Tn[l]).round(6))
print("N(e)=",N(e))
# symmetric composition identities
x,y=rnd(),rnd(); z=rnd()
print("(x*y)*x - N(x)y:", np.abs(ok(ok(x,y),x)-N(x)*y).max(), " x*(y*x)-N(x)y:", np.abs(ok(x,ok(y,x))-N(x)*y).max())
print("<x*y,z>-<x,y*z>:", ip(ok(x,y),z)-ip(x,ok(y,z)))
