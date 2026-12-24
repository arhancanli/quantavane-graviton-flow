# Theorem 1, the equations of first order and of order zero ("step 3" is equation (2) of the paper, "step 4" is equation (5); D = 4, helicity s = m/2), exact arithmetic modulo the prime 2^31 - 1. Standard library only.
# Unknowns of step 3: sigma in S^4 and a matrix B on S^m; equation sigma(o,o,o,i) o^(m-2) + (B o^m)(o,i,.) = 0.
# Unknowns of step 4: Q in S^4 and v in S^2; equation (m-2) Q^{CDE}_(F phi_{..)CDE} + v^{CD} phi_{CD..} = 0 for all phi in S^m.
# Expected: m >= 3 only B = number, and Q = v = 0. Control m = 2 (photons): sigma and Q are free, dimensions 5 + 1 and 5.
import random,sys
P=2**31-1
from itertools import product
random.seed(5)
def rank(rows):
    rows=[r[:] for r in rows]; rk=0; n=len(rows[0])
    for c in range(n):
        p=next((i for i in range(rk,len(rows)) if rows[i][c]%P),None)
        if p is None: continue
        rows[rk],rows[p]=rows[p],rows[rk]; inv=pow(rows[rk][c],P-2,P); rows[rk]=[x*inv%P for x in rows[rk]]
        for i in range(len(rows)):
            if i!=rk and rows[i][c]:
                f=rows[i][c]; rows[i]=[(x-f*y)%P for x,y in zip(rows[i],rows[rk])]
        rk+=1
        if rk==len(rows): break
    return rk
# symmetric tensors stored by components t[j]=t_{A1..Am} with j ones
def sympow(o,m): return [pow(o[0],m-j,P)*pow(o[1],j,P)%P for j in range(m+1)]
def contract(t,u):            # u^A t_{A...}, u^A lower index raised: value t(u), u given as vector with upper index
    return [(u[0]*t[j]+u[1]*t[j+1])%P for j in range(len(t)-1)]
def up(o): return (o[1],-o[0]%P)   # o^A = eps^{AB} o_B, sign convention fixed
def full(t,vs):
    for v in vs: t=contract(t,v)
    return t
E0=[(1,0),(0,1)]
def symmul(a,b):   # symmetrised product of symmetric tensors by polarisation through polynomials: comps with binomials
    from math import comb
    m,n=len(a)-1,len(b)-1
    pa=[a[j]*comb(m,j) for j in range(m+1)]; pb=[b[j]*comb(n,j) for j in range(n+1)]
    r=[0]*(m+n+1)
    for i,x in enumerate(pa):
        for j,y in enumerate(pb): r[i+j]=(r[i+j]+x*y)%P
    return [r[j]*pow(comb(m+n,j),P-2,P)%P for j in range(m+n+1)]
def rnd(): return (random.randrange(P),random.randrange(P))
def basis(k): return [[int(i==j) for i in range(k+1)] for j in range(k+1)]
def first_order(m):
    # unknown: sigma in S^4 (5), B in End(S^m) ((m+1)^2). condition for phi=o^m, p=o.iota (both ends by symmetry of sampling)
    rows=[]
    for _ in range((m+1)**2+12):
        o,i=rnd(),rnd(); O,I=up(o),up(i); f=sympow(o,m)
        cols=[]
        for s in basis(4):   # sigma^{ABCD} p_CD phi_AB..
            # sigma(.,.,O,I) contracted with phi: phi=o^m -> sigma(O,O,O,I) o^{m-2}
            c=full(s,[O,O,O,I])[0]; cols.append([c*x%P for x in sympow(o,m-2)])
        for a in range(m+1):
            for b in range(m+1):
                chi=[0]*(m+1); chi[a]=f[b]; cols.append(full(chi,[O,I]))
        for k in range(m-1): rows.append([c[k] for c in cols])
    n=len(rows[0]); return n-rank(rows)
def contr3(A,phi):   # A^{CDE}_K phi_{CDE L..}, returned as list over K of sym tensors
    from math import comb
    res=[]
    for K in range(2):
        t=[0]*(len(phi)-3)
        for c in product(range(2),repeat=3):
            # raise: phi^{CDE}: index 0<->1 with sign
            sg=(-1)**sum(c); j=3-sum(c)
            for l in range(len(t)): t[l]=(t[l]+sg*A[sum(c)+K]*phi[j+l])%P
        res.append(t)
    return res
def zero_order(m):
    # unknown: A in S^4 (normal derivative of the shear), v in S^2 (gradient of the free factor)
    rows=[]
    for phi in basis(m):
        cols=[]
        for A in basis(4):
            if m==2: cols.append([0]); continue
            r=contr3(A,phi)     # symmetrise K with the m-3 others -> S^{m-2}
            out=[0]*(m-1)
            for K in range(2):
                e=[int(K==0),int(K==1)]
                out=[(x+y)%P for x,y in zip(out,symmul(e,r[K]))]
            cols.append([(m-2)*x%P for x in out])
        for v in basis(2):
            out=[0]*(m-1)
            for c in product(range(2),repeat=2):
                sg=(-1)**sum(c); j=2-sum(c)
                for l in range(m-1): out[l]=(out[l]+sg*v[sum(c)]*phi[j+l])%P
            cols.append(out)
        for k in range(m-1): rows.append([c[k] for c in cols])
    return len(rows[0])-rank(rows)
bad=0
for m in range(2,8):
    f,z=first_order(m),zero_order(m); want=(6,5) if m==2 else (1,0); ok=(f,z)==want; bad+=not ok
    print("m=2s=%d%s: step 3 has %d solutions, step 4 has %d; expected %d and %d: %s"%(m,' (control)' if m==2 else '',f,z,want[0],want[1],'ok' if ok else 'BAD'))
print('RESULT ALL CHECKS PASSED' if not bad else 'RESULT %d checks did not pass'%bad); sys.exit(1 if bad else 0)
