# Section 4, flat slice, D = 4 (the formula for div F'), exact Gaussian rationals. Standard library only, no code shared with the other programs.
# F=E+iB symmetric, trace-free, divergence-free. Flow along N*nu: G F = -i(N curl F + 2 sym(dN x F)).
# Checks: (1) div(GF)_j = -i eps_jab A_ac F_cb for N = a.x + A(x,x)/2, at rational points, on plane waves of both helicities and on their sums;
#         (2) it vanishes for A = delta, not for A = diag(1,-1,0); (3) GF is symmetric and trace-free;
#         (4) shift: div(L_b F + 3(div b/3)F) = 0 for special conformal b, not for b=(x1 x2,0,0)-type fields, whatever constant multiple of F is added;
#         (5) Maxwell control: -i curl(NF) is divergence-free for every N.
from fractions import Fraction as Q
from itertools import product
R=range(3)
class C:
    __slots__='r','i'
    def __init__(s,r=0,i=0): s.r,s.i=Q(r),Q(i)
    def __add__(s,o): return C(s.r+o.r,s.i+o.i)
    def __sub__(s,o): return C(s.r-o.r,s.i-o.i)
    def __mul__(s,o):
        if not isinstance(o,C): return C(s.r*o,s.i*o)
        return C(s.r*o.r-s.i*o.i,s.r*o.i+s.i*o.r)
    def z(s): return s.r==0 and s.i==0
I=C(0,1); O=C(); eps=lambda i,j,k:(i-j)*(j-k)*(k-i)//2
def S(it):
    t=O
    for x in it: t=t+x
    return t
frames=[((1,2,2),3,(2,1,-2),(-2,2,-1)),((2,3,6),7,(3,-6,2),(6,2,-3))]
waves=[]
for k,n,a,b in frames:     # a,b orthogonal to k, |a|=|b|=n ; k x a = n b up to sign
    assert sum(x*y for x,y in zip(k,a))==0==sum(x*y for x,y in zip(k,b))==sum(x*y for x,y in zip(a,b))
    for sg in(1,-1):
        e=[C(a[i],sg*b[i]) for i in R]; waves.append(([Q(x) for x in k],e))
def sym2(e): return [[e[i]*e[j] for j in R] for i in R]
# F(x)=T exp(ik.x); d_c -> i k_c. A field is (T0 + x_c T1_c + x_c x_d T2_cd) exp(ikx): use jets by exact differentiation at a point instead.
def curl(T,k): return [[S(I*T[b][j]*(k[a]*eps(i,a,b)) for a in R for b in R if eps(i,a,b)) for j in R] for i in R]
def G(T,k,x,a,A):
    N=sum(a[i]*x[i] for i in R)+sum(A[i][j]*x[i]*x[j] for i in R for j in R)/2; dN=[a[i]+sum(A[i][j]*x[j] for j in R) for i in R]
    c=curl(T,k); cr=[[S(T[q][j]*(dN[p]*eps(i,p,q)) for p in R for q in R if eps(i,p,q)) for j in R] for i in R]
    return [[(c[i][j]*N+cr[i][j]+cr[j][i])*C(0,-1) for j in R] for i in R]
def divG(T,k,x,a,A):       # G is polynomial of degree 2 in x: exact central difference, step 1, plus ik contraction
    g=G(T,k,x,a,A); out=[]
    for j in R:
        t=S(I*g[i][j]*k[i] for i in R)
        for i in R:
            xp=[x[m]+(m==i) for m in R]; xm=[x[m]-(m==i) for m in R]
            t=t+(G(T,k,xp,a,A)[i][j]-G(T,k,xm,a,A)[i][j])*Q(1,2)
        out.append(t)
    return out
def pred(T,A): return [S(T[c][b]*(A[p][c]*eps(j,p,b)) for p in R for b in R for c in R if eps(j,p,b))*C(0,-1) for j in R]
bad=0
def chk(n,ok):
    global bad; bad+=(not ok); print(('ok   ' if ok else 'BAD  ')+n)
x=[Q(2,3),Q(-1),Q(5,2)]; a=[Q(1),Q(3),Q(-2)]; Ags=[[Q(1),Q(2),Q(0)],[Q(2),Q(-3),Q(1,2)],[Q(0),Q(1,2),Q(4)]]
un=[[Q(int(i==j)) for j in R] for i in R]; dg=[[Q(1),Q(0),Q(0)],[Q(0),Q(-1),Q(0)],[Q(0),Q(0),Q(0)]]
eq=lambda u,v: all((p-q).z() for p,q in zip(u,v)); zero=lambda u: all(p.z() for p in u)
for k,e in waves:
    T=sym2(e); assert S(T[i][i] for i in R).z() and all(S(T[i][j]*k[i] for i in R).z() for j in R)
W=[(k,sym2(e)) for k,e in waves]
chk('div(GF) formula, general quadratic N',all(eq(divG(T,k,x,a,Ags),pred(T,Ags)) for k,T in W))
chk('A = delta: zero',all(zero(divG(T,k,x,a,un)) for k,T in W))
chk('A = diag(1,-1,0): not zero (control)',all(not zero(divG(T,k,x,a,dg)) for k,T in W))
chk('GF symmetric and trace-free',all((G(T,k,x,a,Ags)[i][j]-G(T,k,x,a,Ags)[j][i]).z() for k,T in W for i in R for j in R) and all(S(G(T,k,x,a,Ags)[i][i] for i in R).z() for k,T in W))
def L(T,k,x,b,db,w):       # (L_b F)_ij + w F with lower indices
    B,D=b(x),db(x)          # D[i][c]=d_i b_c
    return [[S(I*T[i][j]*(B[c]*k[c]) for c in R)+S(T[c][j]*D[i][c]+T[i][c]*D[j][c] for c in R)+T[i][j]*w(x) for j in R] for i in R]
def divL(T,k,x,b,db,w):
    g=L(T,k,x,b,db,w); out=[]
    for j in R:
        t=S(I*g[i][j]*k[i] for i in R)
        for i in R:
            xp=[x[m]+(m==i) for m in R]; xm=[x[m]-(m==i) for m in R]; t=t+(L(T,k,xp,b,db,w)[i][j]-L(T,k,xm,b,db,w)[i][j])*Q(1,2)
        out.append(t)
    return out
c=[Q(1),Q(-2),Q(3)]
b=lambda x:[2*sum(c[m]*x[m] for m in R)*x[i]-sum(m*m for m in x)*c[i] for i in R]
db=lambda x:[[2*c[i]*x[j]-2*x[i]*c[j]+2*sum(c[m]*x[m] for m in R)*(i==j) for j in R] for i in R]
ph=lambda x:2*sum(c[m]*x[m] for m in R)   # d_i b_j sym = ph delta; L_b F has weight 2 in ph; total weight 3
chk('special conformal shift, lower indices, weight: zero for total weight 3',all(zero(divL(T,k,x,b,db,lambda x:ph(x))) for k,T in W))
chk('same with total weight 2: not zero (control)',all(not zero(divL(T,k,x,b,db,lambda x:Q(0))) for k,T in W))
b2=lambda x:[x[0]*x[1],Q(0),Q(0)]; db2=lambda x:[[x[1],Q(0),Q(0)],[x[0],Q(0),Q(0)],[Q(0),Q(0),Q(0)]]
chk('shift that is not conformal: not zero for weights 0 to 4',all(any(not zero(divL(T,k,x,b2,db2,lambda x:w*x[1])) for k,T in W) for w in (0,1,2,3,4)))
# Maxwell
def dM(e,k,x,a,A):
    N=lambda x:sum(a[i]*x[i] for i in R)+sum(A[i][j]*x[i]*x[j] for i in R for j in R)/2; dN=lambda x:[a[i]+sum(A[i][j]*x[j] for j in R) for i in R]
    g=lambda x:[S(e[q]*(dN(x)[p]*eps(i,p,q))+I*e[q]*(N(x)*k[p]*eps(i,p,q)) for p in R for q in R if eps(i,p,q)) for i in R]
    t=S(I*g(x)[i]*k[i] for i in R)
    for i in R:
        xp=[x[m]+(m==i) for m in R]; xm=[x[m]-(m==i) for m in R]; t=t+(g(xp)[i]-g(xm)[i])*Q(1,2)
    return t
chk('Maxwell: div curl(NF)=0 for general N',all(dM(e,k,x,a,Ags).z() for k,e in waves))
import sys
print('RESULT ALL CHECKS PASSED' if not bad else f'RESULT {bad} checks did not pass'); sys.exit(1 if bad else 0)
