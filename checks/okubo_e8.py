import numpy as np, itertools
rng=np.random.default_rng(2)
mu=(3+1j*np.sqrt(3))/6
def ok(x,y): return mu*x@y+(1-mu)*y@x-np.trace(x@y)/3*np.eye(3)
v=rng.normal(size=3)+1j*rng.normal(size=3); v/=np.linalg.norm(v)
P=np.outer(v,v.conj()); X=3*P-np.eye(3)
print("idempotent err", np.abs(ok(X,X)-X).max())
# composition: N(x*y)=N(x)N(y) with N(x)=tr(x^2)/6
def H():
    a=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)); a=a+a.conj().T; return a-np.trace(a)/3*np.eye(3)
x,y=H(),H(); N=lambda z: np.trace(z@z).real/6
print("Okubo composition err", N(ok(x,y))-N(x)*N(y))
# E8 roots
roots=[]
for i,j in itertools.combinations(range(8),2):
    for s in [(1,1),(1,-1),(-1,1),(-1,-1)]:
        r=np.zeros(8); r[i]=s[0]; r[j]=s[1]; roots.append(r)
for s in itertools.product([0.5,-0.5],repeat=8):
    if sum(1 for t in s if t<0)%2==0: roots.append(np.array(s))
roots=np.array(roots); print("E8 roots", len(roots))
a1=np.array([1,-1,0,0,0,0,0,0.]); a2=np.array([0,1,-1,0,0,0,0,0.])
cent=[r for r in roots if abs(r@a1)<1e-9 and abs(r@a2)<1e-9]
print("roots orthogonal to A2 in E8:", len(cent), "-> centralizer dim", len(cent)+6)
# check these form E6: number 72 and rank 6
print("rank", np.linalg.matrix_rank(np.array(cent)))
# E6 inside E8 = cent; A2 centralizer inside E6
E6=np.array(cent)
# pick an A2 inside E6
for r in E6:
    for s in E6:
        if abs(r@s+1)<1e-9: b1,b2=r,s; break
    else: continue
    break
c2=[r for r in E6 if abs(r@b1)<1e-9 and abs(r@b2)<1e-9]
print("centralizer of A2 in E6: roots", len(c2), "rank", np.linalg.matrix_rank(np.array(c2)), "dim", len(c2)+4)
# branching dims of 248 under SU3 x E6: count roots by inner products with A2 weights
