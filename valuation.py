"""Exact tests for the leading difference at z=1 and the length bound.

Standard library only, Python 3.10+, assertions enabled. No external inputs.
The tests derive the w=1-z expansion from a second-order recurrence, convert
to z by binomial expansion, and separately evaluate the polynomial in x by
the weighted start-position recurrence. Coefficients are in ascending order.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb, gcd, log

def edge_poly(s):
    # After i edges, endpoint occupancy gives F_i=(1+r e_i)F_(i-1)-w r e_i F_(i-2).
    prev = cur = {(0,0):1}
    for a,b in zip(s,s[1:]):
        nxt = defaultdict(int,cur)
        for (p,j),c in cur.items():
            nxt[p+1,j]+=a*b*c
        for (p,j),c in prev.items():
            nxt[p+1,j+1]-=a*b*c
        prev,cur = cur,{i:x for i,x in nxt.items() if x}
    return cur

def start_poly(s,m):
    # A selection of m nonadjacent run starts. At edge 1, include 1+x
    # independently of whether that edge is picked. Include x per start.
    e = [a*b for a,b in zip(s,s[1:])]
    free = {(0,0):1,(0,1):1}
    used = {(1,2):2} if e[0]==1 else {(1,1):-2}
    for a,b in zip(e,e[1:]):
        both = Counter(free)
        both.update(used)
        # equal ++, -- give x^2,-1, unlike signs give b*x.
        used = {(j+1,h+1+(a+b)//2):b*c for (j,h),c in free.items() if j<m and c}
        free = both
    out=Counter(free)
    out.update(used)
    return [(-1)**m*out[m,i] for i in range(2*m+2)]

def sub(f,g):
    return [a-b for a,b in zip(f,g)]

def check(s,t):
    n=len(s)
    assert n==len(t)
    f,g=edge_poly(s),edge_poly(t)
    d={(p,j):f.get((p,j),0)-g.get((p,j),0) for p,j in f.keys()|g.keys()}
    d={i:x for i,x in d.items() if x}
    if not d:
        return None
    m=min(j for p,j in d)
    z=defaultdict(int)
    for (p,j),x in d.items():
        for i in range(j+1):
            z[p,i]+=(-1)**i*comb(j,i)*x
    z={i:x for i,x in z.items() if x}
    k=min(i for p,i in z)
    assert m>=k>=2
    assert all(k+m<=p<=n-k-m for p,j in d)
    assert n>=2*(k+m)+2
    row=[d.get((p,m),0) for p in range(n)]
    divisor=2**(2*k-1)
    gi=gcd(*row)
    assert gi and gi%divisor==0
    slope_base=1600*Q(383,384)*Q(96,97)**2
    assert Q(383,1536)*slope_base**k <= 5**n
    endpoints=[i for i,c in enumerate(row) if c]
    assert endpoints[0]+n-endpoints[-1] <= 4*m+1
    p=min(endpoints,key=lambda i:min(i,n-i))
    assert min(p,n-p)<=2*m
    x,y=Q(1,96),Q(1,4)
    envelope=((1+x)/x)**(2*m)*((1+y)/y)**(n-2*m)*(x*y)**(k+m)/(1-x*y)**(m+1)
    count=sum(comb(m+j,j)*comb(p-1,k+m+j-1)*comb(n-p,k+m+j)
              for j in range(n//2-k-m+1))
    assert 4**(k-1) <= abs(row[p])//2 <= count <= envelope
    v=sub(start_poly(s,m),start_poly(t,m))
    assert any(v)
    for _ in range(k):
        for i in range(len(v)-2):
            v[i+2]+=v[i]
        assert v[-2:]==[0,0]
        v=v[:-2]
    # W_m (1+r)^(2k-1) (1-r)^(2m) =
    # 2^(2k-1) r^(k+m) P(r) U((1-r)/(1+r)).
    # Clear the rational denominator of U by (1+r)^deg.
    R=3
    left=sum(c*R**i for i,c in enumerate(row))*(1+R)**(2*k-1+len(v)-1)*(1-R)**(2*m)
    right=divisor*R**(k+m)
    for a,b in zip(s,s[1:]):
        right*=1+R*a*b
    right*=sum(c*(1-R)**i*(1+R)**(len(v)-1-i) for i,c in enumerate(v))
    assert left==right
    for p,c in enumerate(row):
        inv=sum(comb(m+j,j)*z.get((p,k+m+j),0) for j in range(n//2-k-m+1))
        assert (-1)**m*inv==c
    bound=sum(comb(m+j,j)*comb(n,2*(m+k+j)) for j in range(n//2-k-m+1))
    assert 2*bound>=max(map(abs,row))
    return k,m,gi

def exhaustive(last=18):
    stats=Counter()
    for n in range(2,last+1):
        classes=defaultdict(list)
        for tail in product((1,-1),repeat=n-1):
            s=(1,)+tail
            if s>tuple(x*s[-1] for x in reversed(s)):
                continue
            ac=tuple(sum(x*y for x,y in zip(s,s[d:])) for d in range(1,n))
            classes[ac].append(s)
        for words in classes.values():
            for s,t in combinations(words,2):
                result=check(s,t)
                if result:
                    stats[(n,)+result]+=1
    print('histogram (n,k,m,gcd(row))',dict(sorted(stats.items())))
    assert (12,2,2,8) in stats

def neg(s):
    return tuple(-a for a in s)

def L(s):
    return s+s+neg(s)

def R(s):
    return neg(s)+s+s

def lift(s,t):
    return L(s)+L(t),R(s)+R(t)

def short(h):
    x,y=L(h((1,1))),L(h((1,-1)))
    return x+y+neg(x)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    exhaustive()
    print('54-slot pair (k,m,gcd)',check(short(L),short(R)))
    for a,b in [((1,1),(1,-1)),((-1,1,-1,1),(1,-1,-1,1))]:
        for j in range(2,4):
            s,t=lift(a[::-1],b[::-1])
            print('final reversal',len(s),check(s,t))
            a,b=lift(a,b)
            print('ordinary',len(a),check(a,b))
    print('slope',log(1600*(383/384)*(96/97)**2)/log(5),
          'constant',log(383/1536)/log(5))
