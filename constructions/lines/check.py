"""Explicit real Hadamard construction H_{16 q^2 + 12}, q prime, q = 3 mod 8.
The proof covers all prime powers in that class. This certificate uses only
Python 3.10+ integers. No algebra library or generator database is required.
"""
from itertools import product
from math import isqrt

# Rows k = 0,1,2,3. Columns i = 0,1,2,3. Outer index is a Walsh character.
B = (
 ((0,-1,-1,-1), (-1,0,-1,-1), (-1,1,0,-1), (-1,1,1,0)),
 ((0,-1,-1,-1), (-1,0,-1,1), (-1,1,0,-1), (-1,-1,1,0)),
 ((-1,-1,0,0), (0,-1,0,-1), (0,0,-1,-1), (0,1,0,-1)),
 ((1,1,0,0), (0,-1,0,-1), (0,0,-1,1), (0,1,0,-1)),
)
A = (
 ((1,0,0,0), (1,0,0,0), (1,0,0,0), (-1,0,0,0)),
 ((1,0,0,0), (-1,0,0,0), (-1,0,0,0), (1,0,0,0)),
 ((0,0,1,-1), (0,1,-1,0), (0,-1,1,0), (0,0,-1,1)),
 ((0,0,-1,1), (0,-1,1,0), (0,1,-1,0), (0,0,1,-1)),
)
Q=range(4)
GS=((1,2,3,4),(-2,1,4,-3),(-3,-4,1,2),(-4,3,-2,1))

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def W(r,h):
    return (-1)**((r&h).bit_count())

def inverse(X):
    def at(k,i,h):
        s=sum(W(r,h)*X[r][k][i] for r in Q)
        assert s%2==0
        return s//2
    return [[[at(k,i,h) for h in Q]for i in Q]for k in Q]

a,b=inverse(A),inverse(B)

def seed():
    for k,i,h in product(Q,repeat=3):
        assert abs(a[k][i][h])+abs(b[k][i][h])==1
    for i,h in product(Q,repeat=2):
        assert sum(a[k][i][h]for k in Q)==(i==0)
    for r in Q:
        X=A[r]
        Y=B[r]
        def beta(j):
            return tuple((-1)**(j//4)*v for v in Y[j%4])
        for k in Q:
            assert dot(X[k],X[k])+dot(Y[k],Y[k])==4
            assert sum(X[k][1:])==0
            for j in Q:
                assert dot(beta(k),beta(j))==dot(beta(k+1),beta(j+1))

def border(q):
    def frame(col):
        return [[(-1 if col and i==0 else 1)*W(r,i)*W(1+(l+i//2)%3,h)
                 for i in Q for h in Q] for l in range(3) for r in Q]
    E,F=frame(False),frame(True)
    def d(i,h,j,g):
        t=GS[i][j]
        return (1 if t>0 else -1)*(q if abs(t)==1 else 1-2*(h==g))
    D=[[d(i,h,j,g) for j in Q for g in Q]for i in Q for h in Q]
    C=[[dot(col,x)for col in zip(*D)]for x in E]
    L=[[dot(x,y)for y in F]for x in C]
    assert all(abs(t)==16 for row in L for t in row)
    K=[[-(v//16)for v in col]for col in zip(*L)]
    for H,scale in [(E,16),(F,16),(K,12)]:
        assert all(dot(x,y)==scale*(i==j)for i,x in enumerate(H)for j,y in enumerate(H))
    return E,F,K

def directions(q):
    assert q%4==3 and not any(q%j==0 for j in range(2,isqrt(q)+1))
    def chi(t):
        u=pow(t,(q-1)//2,q)
        return -1 if u==q-1 else u
    for r in range(1,q):
        if chi(r*r+1)!=-1:continue
        v=[]
        x,y=1,0
        for j in range(q+1):
            v.append((x,y))
            x,y=(r*x-y)%q,(x+r*y)%q
            if not y:break
        if len(v)==q+1:
            assert x==(r*r+1)%q and chi(x)==-1
            return r,v
    raise ValueError('no projective generator')

def functions(q):
    assert q%8==3
    r,v=directions(q)
    # Position (h,x,y) has index h*q^2+x*q+y.
    n=q*q
    f=[[0]*(4*n)for i in Q]
    for i,h in product(Q,repeat=2):
        f[i][h*n]=1-2*(i!=0 and h==0)
    for j,(x,y) in enumerate(v):
        k=j%4
        flip=(-1)**(j//4)
        for t in range(1,q):
            sym=1 if pow(t,(q-1)//2,q)==1 else -1
            pos=(t*x%q)*q+t*y%q
            for i,h in product(Q,repeat=2):
                f[i][h*n+pos]=flip*(a[k][i][h]+sym*b[k][i][h])
    for i,h in product(Q,repeat=2):
        row=f[i][h*n:(h+1)*n]
        assert all(abs(t)==1 for t in row)
        assert sum(row)==(q if i==0 else 1-2*(h==0))
    return r,f

def check_correlations(q,f,rays=False):
    """Check either every shift or a representative of each scaling orbit."""
    n=q*q
    mask=(1<<n)-1
    block=(1<<q)-1
    def packed(v):
        return int(''.join('1' if t<0 else '0' for t in reversed(v)),2)
    rows=[packed(row[h*n:(h+1)*n])for row in f for h in Q]
    split=[[(v>>(q*j))&block for j in range(q)]for v in rows]
    for y in range(2 if rays else q):
        rot=[sum((((v>>y)|(v<<(q-y)))&block)<<(q*j)for j,v in enumerate(X))for X in split]
        for x in range(2 if rays and not y else q):
            k=x*q
            z=[((v>>k)|(v<<(n-k)))&mask for v in rot]
            for h in Q:
                d=sum((rows[i]^z[i^h]).bit_count()for i in range(16))
                corr=16*n-2*d
                target=(16*n+12)*(h==x==y==0)-16*(h==0)+4
                assert corr==target, (q,h,x,y,corr,target)

def full_rows(q,f):
    E,F,K=border(q)
    n=q*q
    pts=list(product(Q,range(q),range(q)))
    def sign(i,h,x,y,j,k,r,s):
        t=GS[i][j]
        u,v=(r-x,s-y) if i==j else ((r+x,s+y) if i*j==0 else (-r-x,-s-y))
        return (1 if t>0 else -1)*f[abs(t)-1][(h^k)*n+(u%q)*q+v%q]
    for i in Q:
        for h,x,y in pts:
            yield [sign(i,h,x,y,j,k,r,s) for j in Q for k,r,s in pts]+[e[4*i+h] for e in E]
    for g,bottom in zip(F,K):
        yield [t for t in g for _ in range(n)]+bottom

def check_full(q,f):
    n=16*q*q+12
    rows=[]
    for row in full_rows(q,f):
        assert len(row)==n and set(row)<=set([1,-1])
        rows.append(int(''.join('1' if t<0 else '0' for t in row),2))
    assert len(rows)==n
    for i,row in enumerate(rows):
        assert all((row^r).bit_count()==n//2 for r in rows[:i])

def verify(q,full=False,rays=False):
    seed()
    border(q)
    r,f=functions(q)
    check_correlations(q,f,rays)
    if full:check_full(q,f)
    print(f'q={q} n={16*q*q+12} theta={r}+i shift_count={4*(q+2 if rays else q*q)} full={full}',flush=True)

if __name__=='__main__':
    import sys
    for q in map(int,sys.argv[1:] or [3,11,19,43,59,67,347]):
        verify(q,full=q<=11,rays=q>100)

