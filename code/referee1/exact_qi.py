# Referee: exact check of the moment part of Theorem TP on tight frames with entries in Q(i)
# (Cayley transform of random rational skew-Hermitian matrices; unequal weights, generic position),
# with hand-rolled Gaussian-rational arithmetic (fractions.Fraction), no floating point at all.
from fractions import Fraction as Fr
import random, sys
class G:
    __slots__=('r','i')
    def __init__(s,r=0,i=0): s.r=Fr(r); s.i=Fr(i)
    def __add__(s,o): o=o if isinstance(o,G) else G(o); return G(s.r+o.r,s.i+o.i)
    __radd__=__add__
    def __sub__(s,o): o=o if isinstance(o,G) else G(o); return G(s.r-o.r,s.i-o.i)
    def __rsub__(s,o): return G(o)-s
    def __neg__(s): return G(-s.r,-s.i)
    def __mul__(s,o): o=o if isinstance(o,G) else G(o); return G(s.r*o.r-s.i*o.i,s.r*o.i+s.i*o.r)
    __rmul__=__mul__
    def conj(s): return G(s.r,-s.i)
    def n2(s): return s.r*s.r+s.i*s.i
    def inv(s): d=s.n2(); return G(s.r/d,-s.i/d)
    def __truediv__(s,o): o=o if isinstance(o,G) else G(o); return s*o.inv()
    def iszero(s): return s.r==0 and s.i==0
def mm(A,B): return [[sum((A[i][k]*B[k][j] for k in range(len(B))),G()) for j in range(len(B[0]))] for i in range(len(A))]
def madd(A,B,c=1): return [[A[i][j]+B[i][j]*c for j in range(len(A[0]))] for i in range(len(A))]
def msc(A,c): return [[A[i][j]*c for j in range(len(A[0]))] for i in range(len(A))]
def eye(n): return [[G(1 if i==j else 0) for j in range(n)] for i in range(n)]
def tr(A): return sum((A[i][i] for i in range(len(A))),G())
def iszero(A): return all(e.iszero() for r in A for e in r)
def inv(A):
    n=len(A); M=[row[:]+e for row,e in zip(A,eye(n))]
    for c in range(n):
        pv=next(r for r in range(c,n) if not M[r][c].iszero()); M[c],M[pv]=M[pv],M[c]
        d=M[c][c].inv(); M[c]=[e*d for e in M[c]]
        for r in range(n):
            if r!=c and not M[r][c].iszero():
                f=M[r][c]; M[r]=[a-f*b for a,b in zip(M[r],M[c])]
    return [row[n:] for row in M]
def proj(v):
    nn=sum(e.n2() for e in v); return [[v[a]*v[b].conj()*G(1/nn) for b in range(3)] for a in range(3)]
def cayley(n,seed):
    rnd=random.Random(seed); K=[[G() for _ in range(n)] for _ in range(n)]
    for i in range(n):
        K[i][i]=G(0,Fr(rnd.randint(-3,3),4))
        for j in range(i+1,n):
            z=G(Fr(rnd.randint(-4,4),5),Fr(rnd.randint(-4,4),5)); K[i][j]=z; K[j][i]=-z.conj()
    U=mm(madd(eye(n),K,-1),inv(madd(eye(n),K)))
    UhU=mm([[U[j][i].conj() for j in range(n)] for i in range(n)],U)
    assert iszero(madd(UhU,eye(n),-1))
    rows=[[U[i][c].conj() for c in range(3)] for i in range(n)]
    p=[sum(e.n2() for e in r)/3 for r in rows]
    return rows,p
def check(name,rows,p,KAP,AA):
    n=len(rows); P=[proj(r) for r in rows]; I3=eye(3)
    C0=1-Fr(2,3)*(KAP+AA); C2=(KAP-2*AA)/3; GP=C0+3*C2+3*AA
    assert sum(p)==1
    T=[[G() for _ in range(3)] for _ in range(3)]
    for j in range(n): T=madd(T,P[j],p[j])
    assert iszero(madd(T,I3,-Fr(1,3))),'tight'
    c=[[tr(mm(P[j],P[k])).r for k in range(n)] for j in range(n)]
    pairs=[]
    for j in range(n):
        for k in range(j+1,n):
            if c[j][k]==1: continue
            a_,b_=rows[j],rows[k]
            cr=[(a_[1]*b_[2]-a_[2]*b_[1]).conj(),(a_[2]*b_[0]-a_[0]*b_[2]).conj(),(a_[0]*b_[1]-a_[1]*b_[0]).conj()]
            assert sum((cr[i].conj()*a_[i] for i in range(3)),G()).iszero()
            pairs.append((j,k,3*p[j]*p[k]*(1-c[j][k]),proj(cr)))
    assert sum(q[2] for q in pairs)==1
    def Lmom(M,mass):
        out=[[G() for _ in range(3)] for _ in range(3)]
        for (j,k,pi,Pu) in pairs:
            v=tr(mm(P[j],M))*AA+tr(mm(P[k],M))*AA+tr(M)*C2+G(C0*mass)
            out=madd(out,madd(mm(Pu,M),mm(M,Pu)),-KAP/2*pi); out=madd(out,msc(Pu,v*G(pi)))
        return out
    def Dm(M):
        out=[[G() for _ in range(3)] for _ in range(3)]
        for j in range(n): out=madd(out,mm(mm(P[j],M),P[j]),p[j])
        return out
    for i1 in range(3):
        for i2 in range(3):
            M=[[G(1 if (a,b)==(i1,i2) else 0) for b in range(3)] for a in range(3)]
            rhs=madd(madd(msc(M,-KAP/3),msc(I3,tr(M)*G((C2+AA)/3))),Dm(M),-AA)
            assert iszero(madd(Lmom(M,0),rhs,-1)),'L(M)'
            s=G()
            for (j,k,pi,Pu) in pairs: s=s+(tr(M)*C2+tr(mm(P[j],M))*AA+tr(mm(P[k],M))*AA-tr(mm(Pu,M))*KAP)*G(pi)
            assert s.iszero(),'source'
    for a0 in range(n):
        Sa=[[G() for _ in range(3)] for _ in range(3)]; ma=0
        for (j,k,pi,Pu) in pairs:
            if a0 not in (j,k): continue
            o=k if j==a0 else j; Q=madd(I3,Pu,-1)
            term=madd(madd(msc(Q,GP/2),madd(P[a0],P[o],-1),GP/4),madd(madd(P[a0],P[o]),Q,-1),AA/2)
            Sa=madd(Sa,term,pi); ma+=pi/2
        assert ma==p[a0],'mass'
        Ma=madd(msc(I3,Fr(7,12)*p[a0]),P[a0],Fr(5,4)*p[a0])
        res=madd(madd(Ma,Lmom(Ma,p[a0]),-1),Sa,-1)
        assert iszero(res),('stationarity',a0)
    print('EXACT OK  %-18s n=%d pairs=%d kappa=%s a=%s'%(name,n,len(pairs),KAP,AA)); sys.stdout.flush()
for n,seed in ((4,11),(4,21),(5,12),(7,13),(12,14),(20,15)):
    rows,p=cayley(n,seed)
    check('Cayley Q(i) n=%d'%n,rows,p,Fr(3,4),Fr(3,8))
    if n<=5:
        check('Cayley Q(i) n=%d'%n,rows,p,Fr(1),Fr(2,5)); check('Cayley Q(i) n=%d'%n,rows,p,Fr(12,11),Fr(9,22))
