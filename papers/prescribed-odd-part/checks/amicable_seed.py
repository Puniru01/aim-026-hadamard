"""Integer certificate for the small inputs of Part IV of the prescribed-odd-part paper. Python 3, no imports.
The first four arrays are H. Verma, arXiv:2612.27940, Table 3.1.
Each later array has order eight. Tokens are rows.
"""
def rows(s):
    return [[dict(zip('-.+',(-1,0,1)))[c] for c in line] for line in s.split()]

U = rows("""
.+++++++++++++-+
-.-+-+-++--++-++
-+.--++-+-+-+---
--+.--++++-+----
-+++.---+++---++
---++.+-+----+-+
-+--+-.+-+--+--+
--+-++-.++--+++-
------+-.+++++++
-++--+---.-+-+-+
-+-+-+++-+.--++-
--+-++++--+.--++
---+++---+++.---
-++++-+----++.+-
+-++-++--+--+-.+
--++---+--+-++-.
""")

P = rows("""
--+++++---+++-++
-+---++-++++-+++
+-+--++++---++++
+---+-+-++-++-+-
+--+-+---+-+++-+
+++-++--+--+---+
++++--+----+-++-
--+-----+-++++--
-+++-+-+++-++-+-
-+-++---+---++++
++-----+--+++-++
++-++++++-++++--
+-+++--+++++-+++
-++-+-++-+-+++-+
++++--+-+++-+--+
+++-++---++-+++-
""")

C = rows("""
-+++--++++-++--+
+++-+-+--++-++-+
++++-+--+++-+-+-
+-++++++++++-+--
-+-++++-+---++--
--+++---++---+++
++-++--++-++++++
+--+--+-+-+----+
+-++++++----+-++
++++-+-----+-+-+
-+++--++--+--++-
+--+--+--+-++++-
+++-+-+-+--+--+-
-+-++++--+++--++
--+--++-+-++++++
++---+++++---+++
""")

F = rows("""
++-+++++-+-++++-
+-+--++++++-+-+-
-+---++--++-++-+
+--+-+--+---++--
+---+-+-++++-+--
++++--+-+-++++++
+++-++--++---+++
++-----+--+--++-
+-+----++-+---+-
---+-+-+----+---
+--+--+-+-++++--
-+++--++--+++-++
----+-++-+++----
-+--------+--+-+
--+++---+--+---+
++-++--+---+-++-
""")

V = rows("""
.+++++++
-.-+-+-+
-+.--++-
--+.--++
-+++.---
---++.+-
-+--+-.+
--+-++-.
""")

B = rows("""
-++-++-+
+++-+-+-
++---+++
----+-++
++-++--+
+-+----+
-+++--++
+-++++++
""")

H = rows("""
++-++-+-
+-++++--
---+-++-
----+---
+-+---+-
++---+--
-++-+++-
+---++++
""")

S = rows("""
---+++--
--+-++++
-++--+--
+----+-+
++--+++-
++++++-+
-+--+--+
-+-+-+++
""")

def transpose(a):
    return list(map(list, zip(*a)))

def mul(a,b):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]

def scale(k,a):
    return [[k*x for x in r] for r in a]

def add(a,b):
    return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]

def identity(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]

def require(test):
    if not test:
        raise ArithmeticError("certificate failed")

def full(a,n):
    require(len(a)==n and all(len(row)==n for row in a))
    require(all(abs(x)==1 for row in a for x in row))

def hadamard(a,n):
    full(a,n)
    require(mul(a,transpose(a))==scale(n,identity(n)))

def skew(u,n):
    hadamard(add(identity(n),u),n)
    require(transpose(u)==scale(-1,u))

def sign_rule(a,b,sign):
    require(mul(a,b)==scale(sign,mul(b,a)))

def check():
    skew(U,16)
    for a in [P,C]:
        hadamard(a,16)
        require(a==transpose(a))
        sign_rule(U,a,-1)
    sign_rule(P,C,1)
    full(F,16)
    for a in [U,C]:
        sign_rule(a,F,-1)
    sign_rule(P,F,1)
    require(mul(F,F)==scale(0,F))
    require(mul(F,transpose(F))==add(scale(16,identity(16)),scale(-1,mul(P,C))))
    require(mul(transpose(F),F)==add(scale(16,identity(16)),mul(P,C)))
    skew(V,8)
    for a in [B,H,S]:
        hadamard(a,8)
        sign_rule(V,a,-1)
    require(B==transpose(B))
    sign_rule(B,H,-1)
    sign_rule(B,S,-1)
    require(mul(H,transpose(S))==scale(-1,mul(S,transpose(H))))
    print('All order-16 and order-8 identities passed.')

if __name__=="__main__":
    check()

