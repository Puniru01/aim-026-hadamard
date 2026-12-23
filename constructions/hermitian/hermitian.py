"""Exact real Gram test of a 142 x 142 Hermitian conference input at t=1.
Requires NumPy. All arithmetic in the identities uses integer arrays.
"""
import numpy as np
from math import isqrt

def legendre(x,p):
    t=pow(x%p,(p-1)//2,p)
    return -1 if t==p-1 else t

def circ(v):
    n=len(v)
    i=np.arange(n)
    return np.array(v,dtype=np.int32)[(i[None,:]-i[:,None])%n]

def inputs(q):
    # Two orbits on the projective line under a norm-one element of order h.
    assert q%4==1 and all(q%j for j in range(2,isqrt(q)+1))
    d=next(x for x in range(2,q)if legendre(x,q)==-1)
    h=(q+1)//2
    for v in range(1,q):
        for u in range(q):
            if (u*u-d*v*v)%q!=1:
                continue
            x,y=1,0
            a,b=[],[]
            for j in range(h):
                a.append(legendre(y,q))
                b.append(legendre(x,q))
                x,y=(u*x+d*v*y)%q,(u*y+v*x)%q
                if y==0:
                    break
            if len(a)==h:
                D,E=circ(a),circ(b)
                assert (D==D.T).all() and (E==E.T).all()
                assert np.count_nonzero(D)==h*(h-1) and np.count_nonzero(E)==h*h
                assert (D@D+E@E==q*np.eye(h,dtype=int)).all()
                return D,E
    raise AssertionError('orbit missing')

def conference():
    # bit j = 1 denotes a minus sign at j. Set the first A entry to zero.
    n=71
    m=(1081804053642455590236,1054022330299169113127,1101128321999269081601)
    A,U,W=(circ([1-2*((v>>j)&1)for j in range(n)])for v in m)
    np.fill_diagonal(A,0)
    W=W[:,(-np.arange(n))%n]
    assert (A==A.T).all() and (W==W.T).all()
    assert (2*A@A+U@U.T+W@W.T==282*np.eye(n,dtype=int)).all()
    B=(U+W)//2
    C=(W-U)//2
    Z=np.zeros_like(A)
    R=np.block([[A,B],[B.T,-A]])
    S=np.block([[Z,C],[-C.T,Z]])
    assert (abs(R)+abs(S)==1-np.eye(2*n,dtype=int)).all()
    assert (R@R-S@S==141*np.eye(2*n,dtype=int)).all() and not (R@S+S@R).any()
    # Diagonal unitary normalization. R+iS becomes Hermitian with all-one border.
    a,b=R[1:,0],S[1:,0]
    x=R[1:,1:]*a[:,None]+S[1:,1:]*b[:,None]
    y=S[1:,1:]*a[:,None]-R[1:,1:]*b[:,None]
    B=x*a-y*b
    C=x*b+y*a
    assert not B.sum(1).any() and not C.sum(1).any()
    assert (B==B.T).all() and (C==-C.T).all()
    assert (B@B-C@C==141*np.eye(141,dtype=int)-1).all() and not (B@C+C@B).any()
    return B,C

def arrays():
    I=np.eye(4,dtype=np.int32)
    T=np.roll(I,1,axis=1)
    T[3]*=-1
    P=T-T.T
    Q=T+T.T
    V=T@T
    R=T.copy()
    R[2:]*=-1
    Z=R-R.T
    X=np.array([[0,1,1,1],[-1,0,1,-1],[-1,-1,0,1],[-1,1,-1,0]],dtype=np.int32)
    return I,P,Q,I,V,Z,X

def assemble(B,C,D,E,units):
    L,P,Q,U,V,Z,X=units
    h=len(D)
    t=len(L)//4
    I=np.eye(h,dtype=np.int32)
    A=np.kron(L,I)+np.kron(P,B)+np.kron(Q,C)
    F=np.kron(U,D)+np.kron(V,E)+np.kron(Z,I)
    M=np.block([[A+F,A-F],[A-F,A+F]])
    J=np.tile(np.kron(np.eye(4*t,dtype=np.int32),np.ones((h,1),dtype=np.int32)),(2,1))
    H=np.block([[M,J@(L+X)],[(L+X)@J.T,L-X]])
    assert H.dtype==np.int32 and (abs(H)==1).all()
    assert (H@H.T==len(H)*np.eye(len(H),dtype=int)).all()
    print('Hermitian conference 142, full real Hadamard Gram verified at order',len(H))
    return H

if __name__=='__main__':
    assemble(*conference(),*inputs(281),arrays())
