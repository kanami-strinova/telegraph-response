"""Exact certificates for the telegraph-noise examples. Python 3.10+, no packages."""
from collections import Counter, defaultdict
from math import cos, sin, pi, isclose
from fractions import Fraction


def string(s):
    if not s or set(s)-set('+-'): raise ValueError("Use a nonempty +/- word")
    return tuple(1 if c=='+' else -1 for c in s)
def printword(s): return ''.join('+' if t==1 else '-' for t in s)
def neg(s): return tuple(-t for t in s)
def tensor(a,b): return tuple(u*v for u in a for v in b)
def corr(s): return tuple(sum(a*b for a,b in zip(s,s[j:])) for j in range(len(s)))
def edge_counts(s,k):
    t=[int(a!=b) for a,b in zip(s,s[1:])]
    return Counter(sum(t[i:i+k]) for i in range(len(t)-k+1))
def from_edges(t):
    s=[1]
    for b in t: s.append(s[-1]*(-1 if b=='1' else 1))
    return tuple(s)

# Polynomial dictionary keys are (power of r, power of z). Integer arithmetic.
one={(0,0):1}
def mono(k=1,r=0,z=0): return {(r,z):k}
def clean(p): return {a:v for a,v in p.items() if v}
def plus(p,q,scale=1):
    a=defaultdict(int,p)
    for k,v in q.items(): a[k]+=scale*v
    return clean(a)
def minus(p,q): return plus(p,q,-1)
def mv(p,c=1,r=0,z=0):
    return {(i+r,j+z):c*v for (i,j),v in p.items() if v*c}
def mult(*args):
    v=one
    for p in args:
        d=defaultdict(int)
        for (a,b),x in v.items():
            for (i,j),y in p.items(): d[a+i,b+j]+=x*y
        v=clean(d)
    return v
def rev(p,n): return {(n-i,j):v for (i,j),v in p.items()}
def slice_z(p,k): return {(i,0):v for (i,j),v in p.items() if j==k}
def fg(s,K=None):
    # Prepend each sign. Optional exact truncation discards all z powers above K.
    f,g=one,{}
    for t in reversed(s):
        f,g=plus(f,mv(g,t,1,1)),plus(mv(f,t),mv(g,1,1))
        if K is not None:
            f={k:v for k,v in f.items() if k[1]<=K}
            g={k:v for k,v in g.items() if k[1]<=K}
    return f,g
def F(s):return fg(s)[0]
def F_edges(s):
    # Independent expansion over selected bonds, weighted by number of runs.
    off,on=one,{}
    for a,b in zip(s,s[1:]):
        off,on=plus(off,on),plus(mv(on,a*b,1),mv(off,a*b,1,1))
    return plus(off,on)
def order(p):return min((j for i,j in p),default=None)
def W(s,r,g):
    a,b=1.,0.
    for t in s:
        a,b=cos(g)*a-t*sin(g)*b,r*(cos(g)*b+t*sin(g)*a)
    return a
def W_pi3(s,r):
    # cos(pi/3)=1/2, z=-3
    return sum(c*r**i*(-3)**j for (i,j),c in F(s).items())/(2**len(s))

H=string('++-')
U,V=string('++'),string('+-')
def block(h):
    x=tensor(H,tensor(h,U))
    y=tensor(H,tensor(h,V))
    return x+y+neg(x)
A,B=block(H),block(H[::-1])
def lift(a,b):
    return tuple(tensor(t,a)+tensor(t,b) for t in (H,H[::-1]))
def E(s):
    a=F(s)
    d=rev(a,len(s))
    return minus(mult(d,d),mult(a,a))
def delta(n):
    return mv(mult(*([minus(one,mono(1,0,1))]*n)),1,n)

def example54():
    assert len(A)==len(B)==54 and sum(A)==sum(B)==0 and corr(A)==corr(B)
    f=F(A); g=F(B)
    assert f==F_edges(A) and g==F_edges(B)
    p=minus(f,g)
    assert order(p)==3 and p[11,3]==192
    t=minus(one,mono(1,2))
    q=plus(t,mono(1,4))
    v=plus(plus(mono(3),mono(5,2)),mono(3,4))
    assert slice_z(p,3)==mult(mono(64,11),t,t,t,q,v)
    P,Q=tensor(H,U),tensor(H,V)
    X=tensor(H,P)
    assert p==mult(mono(4,1,1),t,delta(2),delta(6),F(X),
                   minus(E(U),E(V)),minus(E(P),E(Q)))
    c=sum(v*Fraction(1,2)**i for (i,j),v in p.items() if j==3)
    assert c==Fraction(24921,524288)
    print('A54 =',printword(A));print('B54 =',printword(B))
    print('sums',sum(A),sum(B),'switches', (54-1-corr(A)[1])//2)
    print('All 54-slot polynomial checks passed. Nonzero coefficients:',len(p))
    print('At r=1/2, [z^3] delta F =',c,', delta kappa_6 =',720*c)
    assert edge_counts(A,9)[2]==13 and edge_counts(B,9)[2]==12
    a,b=map(from_edges,('01000101010000100011001','01010100010000110010001'))
    assert all(edge_counts(a,k)==edge_counts(b,k) for k in range(1,24))
    assert corr(a)==corr(b) and minus(F(a),F(b))[7,2]==8
    print('Substring-composition non-implications: both verified')

def check_lift(a,b,k):
    n=len(a)
    fa,ga=fg(a,k); fb,gb=fg(b,k)
    assert order(minus(fa,fb))==k
    q=slice_z(minus(fa,fb),k)
    pred=mult(mono(4,n+1),rev(slice_z(ga,0),n-1),slice_z(gb,0),minus(rev(q,2*n),q))
    x,y=lift(a,b)
    first=minus(fg(x,k+1)[0],fg(y,k+1)[0])
    assert order(first)==k+1 and slice_z(first,k+1)==pred
    if n<=12:
        rhs=mult(mono(2,1,1),delta(n),rev(fg(a)[1],n-1),fg(b)[1],minus(E(a),E(b)))
        assert minus(F(x),F(y))==rhs
    print('Exact lift from',n,'to',6*n,'slots, first cumulant order',2*k,'->',2*k+2)
    return x,y

def run():
    example54()
    a,b=U,V
    for k in (1,2,3):
        a,b=check_lift(a,b,k)
    a,b=map(string,('+-++-+++---+','+-+----++--+'))
    x,y=check_lift(a,b,2)
    assert sum(x)==sum(y)==0 and corr(x)==corr(y)
    r=Fraction(243,250)
    s,t=W_pi3(x,r),W_pi3(y,r)
    assert all(isclose(float(v),W(w,float(r),pi/3),abs_tol=1e-13) for v,w in [(s,x),(t,y)])
    print('72 slots, r=243/250, g=pi/3. Rounded after exact evaluation:')
    print('W_X, W_Y, difference =',float(s),float(t),float(s-t))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O')
    run()
