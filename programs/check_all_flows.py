# D = 4, flat slice, exact linear algebra modulo the prime 32749 (numpy).
# ALL operators delta F = sum_{|a| <= order} A_a(x) d^a F, A_a arbitrary matrices of polynomials, that map constrained fields to constrained fields
# (spin 2: F complex symmetric trace-free 3x3 with div F = 0; spin 1: F a vector with div F = 0). The operators are sorted by the dilation weight g
# (A_a homogeneous of degree g + |a|); the trivial ones L div are subtracted.
# Spin 2, order 1: 4, 8, 4, 0, 0 for g = -1..3: 15 conformal Killing fields + 1 constant (Theorem 1 on a flat slice for polynomial coefficients; the empty weights 2, 3 stop the Taylor series).
# Spin 2, order 2: 9, 24, 34, 24, 9, 0 for g = -2..3: 100 = 1 + 15 + 84 (conformal Killing tensors of rank 2).
# Control, spin 1: no end, the weights 2 and 3 are not empty. Modulo a prime there can only be more solutions than over Q.
import sys, numpy as np
from itertools import combinations_with_replacement as cwr
from math import comb
P=32749; inv=lambda a: pow(int(a)%P,P-2,P)
mm=lambda A,B: np.rint(np.mod(A.astype(np.float64)@B.astype(np.float64),P)).astype(np.int64)%P
def rref(M):
    M=M.copy()%P; r=0; piv=[]
    for c in range(M.shape[1]):
        if r==M.shape[0]: break
        nz=np.nonzero(M[r:,c])[0]
        if len(nz)==0: continue
        k=r+nz[0]
        if k!=r: M[[r,k]]=M[[k,r]]
        M[r]=M[r]*inv(M[r,c])%P; o=np.nonzero(M[:,c])[0]; o=o[o!=r]
        if len(o): M[o]=(M[o]-M[o,c][:,None]*M[r][None,:])%P
        piv.append(c); r+=1
    return M[:r],piv
def null(M):
    R,piv=rref(np.asarray(M)); n=M.shape[1]; free=[c for c in range(n) if c not in set(piv)]
    N=np.zeros((len(free),n),dtype=np.int64)
    for k,f in enumerate(free): N[k,f]=1; N[k,piv]=(-R[:,f])%P
    return N
class Ech:
    def __init__(s,n): s.R=np.zeros((0,n),dtype=np.int64); s.piv=[]
    def add(s,B):
        for i in range(0,len(B),200):
            b=B[i:i+200]%P
            if s.piv: b=(b-mm(b[:,s.piv],s.R))%P
            b=b[np.any(b,axis=1)]
            if len(b)==0: continue
            r,p=rref(b)
            if not p: continue
            if s.piv: s.R=(s.R-mm(s.R[:,p],r))%P
            s.R=np.vstack([s.R,r]); s.piv+=p
multi=lambda o:list(cwr(range(3),o)); exps=lambda d:[(a,b,d-a-b) for a in range(d+1) for b in range(d+1-a)] if d>=0 else []
nmon=lambda d: comb(d+2,2) if d>=0 else 0
def ev(e,x): return pow(int(x[0]),e[0],P)*pow(int(x[1]),e[1],P)*pow(int(x[2]),e[2],P)%P
def dev(e,k,x):
    if e[k]==0: return 0
    f=list(e); f[k]-=1; return e[k]*ev(f,x)%P
def count(spin,order,g,rng):
    if spin==2:
        sb=[]
        for i,j in((0,1),(0,2),(1,2)): T=np.zeros((3,3),dtype=np.int64); T[i,j]=T[j,i]=1; sb.append(T)
        for k in(1,2): T=np.zeros((3,3),dtype=np.int64); T[0,0]=1; T[k,k]=-1; sb.append(T)
        sb=np.array(sb)                     # basis a, derivative index k, free index m
    else: sb=np.eye(3,dtype=np.int64).reshape(3,3,1)
    q,free=len(sb),sb.shape[2]; jet=[]
    for o in range(order+2):                # jets of constrained fields
        A=multi(o); idx={a:i for i,a in enumerate(A)}
        if o==0: jet.append((idx,np.eye(q,dtype=np.int64).reshape(q,1,q))); continue
        rows=[]
        for b in multi(o-1):
            for m in range(free):
                r=np.zeros((len(A),q),dtype=np.int64)
                for k in range(3): r[idx[tuple(sorted(b+(k,)))]]+=sb[:,k,m]
                rows.append(r.ravel())
        N=null(np.array(rows)); jet.append((idx,N.reshape(len(N),len(A),q)))
    unk=[(a,g+o) for o in range(order+1) for a in multi(o)]; off=[]; n=0
    for a,d in unk: off.append(n); n+=q*q*nmon(d)
    def rows_at(x):
        out=[]
        for o in range(order+2):
            idx,N=jet[o]
            for J in N:
                r=np.zeros((free,n),dtype=np.int64); hit=False
                for (a,d),of in zip(unk,off):
                    E=exps(d); w=q*q*len(E)
                    if not w: continue
                    for k in range(3):
                        if len(a)==o: f=J[idx[a]]; c=np.array([dev(e,k,x) for e in E])
                        elif len(a)+1==o: f=J[idx[tuple(sorted(a+(k,)))]]; c=np.array([ev(e,x) for e in E])
                        else: continue
                        r[:,of:of+w]+=np.einsum('am,b,e->mabe',sb[:,k,:],f,c).reshape(free,-1); hit=True
                if hit: out.append(r%P)
        return np.concatenate(out)
    e=Ech(n); last=-1; same=0
    while same<3: e.add(rows_at(rng.integers(1,P,3))); same=same+1 if len(e.piv)==last else 0; last=len(e.piv)
    return n-last-sum(q*free*len(multi(o))*nmon(g+o+1) for o in range(order))
if __name__=='__main__':
    rng=np.random.default_rng(3); bad=0
    for spin,order,ws,want in ((2,1,range(-1,4),[4,8,4,0,0]),(2,2,range(-2,4),[9,24,34,24,9,0])):
        got=[count(spin,order,g,rng) for g in ws]; ok=got==want; bad+=not ok
        print(f"spin {spin}, order <= {order}, weights {ws[0]}..{ws[-1]}: {got}, sum {sum(got)}, expected {want}: {'ok' if ok else 'BAD'}",flush=True)
    got=[count(1,1,g,rng) for g in range(-1,4)]; ok=got[3]>0 and got[4]>got[3]; bad+=not ok
    print(f"control, spin 1, order <= 1, weights -1..3: {got}, must grow without end: {'ok' if ok else 'BAD'}")
    print('RESULT ALL CHECKS PASSED' if not bad else f'RESULT {bad} checks did not pass'); sys.exit(1 if bad else 0)
