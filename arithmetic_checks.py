"""Divisibility, length constants, and a realizability example. Python 3.10+.

Use the edge expansion, without the noncommutative reduction in the proof.
For short and medium samples a second recurrence works in ordinary Z[r,z].
"""
from math import comb, gcd
from itertools import combinations
from collections import Counter, defaultdict
from fractions import Fraction as Q


def packed(s):
    # The sum of absolute coefficients in any row is at most 2**(n-1).
    # Base 2**(n+2) permits unique signed digits even after subtraction.
    n = len(s)
    a, b = [1] + [0]*(n//2), [0]*(n//2+1)
    for i, (x, y) in enumerate(zip(s, s[1:]), 1):
        for j in range((i+1)//2, 0, -1):
            a[j], b[j] = a[j]+b[j], (x*y*(b[j]+a[j-1])) << (n+2)
    return [u+v for u,v in zip(a,b)]


def second(s):
    f = g = {(0,0): 1}
    for x,y in zip(s, s[1:]):
        a = defaultdict(int,f)
        for (p,j),v in f.items():
            a[p+1,j] += x*y*v
        for (p,j),v in g.items():
            a[p+1,j] -= x*y*v
            a[p+1,j+1] += x*y*v
        g,f = f, {key:u for key,u in a.items() if u}
    return f


def check(s, t):
    assert len(s) == len(t)
    n = len(s)
    if n <= 72:
        x,y = second(s), second(t)
        independent = {i:x.get(i,0)-y.get(i,0) for i in set(x)|set(y) if x.get(i,0)!=y.get(i,0)}
    width = n+2
    base = 1 << width
    delta = {}
    for j, (u,v) in enumerate(zip(packed(s), packed(t))):
        value = u-v
        for p in range(n):
            if not value:
                break
            c = value & (base-1)
            if c >= base//2:
                c -= base
            if c:
                delta[p,j] = c
            value = (value-c) >> width
        assert value == 0
    if n <= 72:
        assert delta == independent
    if not delta:
        return None
    k = min(j for p,j in delta)
    common = gcd(*delta.values())
    power = 2**(2*k-1)
    assert common % power == 0
    if k >= 2:
        assert 1000000*n > 5928678*k - 3591000
        assert min(p for p, j in delta) >= 2*k
    for (p,j), c in delta.items():
        assert 2*comb(p-1,j-1)*comb(n-p,j) >= abs(c) >= power
    return k, common, max(j for p,j in delta)


def short(last=20):
    hits = exact = 0
    counts = Counter()
    for n in range(2,last+1):
        groups = defaultdict(list)
        mask = (1<<n)-1
        for code in range(1<<(n-1)):
            rev = int(f"{code:0{n}b}"[::-1],2)
            if code > (rev ^ (mask if code & 1 else 0)):
                continue
            ac = tuple(((code ^ (code>>i)) & ((1<<(n-i))-1)).bit_count()
                       for i in range(1,n))
            groups[ac].append(code)
        for group in groups.values():
            for x,y in combinations(group,2):
                s,t = [tuple(1-2*int(c) for c in f"{u:0{n}b}") for u in (x,y)]
                result = check(s,t)
                hits += 1
                if result is None:
                    exact += 1
                else:
                    counts[(n,result[0],result[1])] += 1
    print('Nontrivial autocorrelation pairs:',hits,'full equality:',exact)
    print('Histogram (n,k,gcd):',sorted(counts.items()))
    if last == 20:
        assert (hits, exact) == (122, 67)


def step(u,v):
    a,b = tuple(-x for x in u), tuple(-x for x in v)
    return u+u+a+v+v+b, a+u+u+b+v+v


def log_bounds(z):
    """Rational bounds from 2*atanh((z-1)/(z+1)), for z > 1."""
    t = (z-1)/(z+1)
    assert 0 < t < 1
    low = 2*sum(t**i/i for i in range(1, 33, 2))
    return low, low+2*t**33/(33*(1-t*t))


def constants():
    y = Q(231, 500)
    mid = 1-y-y**3/16
    a, b = mid-y*y/2, mid+y*y/2
    x0 = Q("0.52642790")
    assert 0 < a < b < 1 and 0 < 2*x0-mid
    assert a*b > (2*x0-mid)**2
    assert (1-a)*(1-b) == (2*y-(1-mid))**2 and 2*y > 1-mid
    lo, hi = log_bounds(1/y)
    assert 4+2*log_bounds(4*x0)[0]/hi > Q("5.928678")
    assert 2*log_bounds(Q(4))[1]/lo < Q("3.591")
    print("Rational certificate passed for the two constants.")


def power_example():
    a = (1,1,1,-1,-1,1,-1,1,1,-1)
    b = (1,-1,-1,1,1,1,-1,1,1,-1)
    x, y = second(a), second(b)
    diff = {i:x.get(i,0)-y.get(i,0) for i in set(x)|set(y) if x.get(i,0)!=y.get(i,0)}
    assert diff == {(2+2*i,j): 2*comb(3,i)*(-1)**(i+j-1)
                    for i in range(4) for j in (1,2)}
    assert Q(27,16)**4 > 4*Q(4,3)
    print("Power obstruction checked at its seed and smallest excluded power.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    constants()
    power_example()
    short()
    for s,t in [((1,1),(1,-1)),((-1,1,-1,1),(1,-1,-1,1))]:
        for i in range(2,5):
            p,q = step(s[::-1],t[::-1])
            s,t = step(s,t)
            for label, pair in [('ordinary',(s,t)), ('reversed',(p,q))]:
                result = check(*pair)
                assert result[:2] == (i,2**(2*i-1))
                print('n',len(s),label,'(k,gcd,j_max)',result,flush=True)
            if len(s)>72:
                break
    a,b=(tuple(1 if c=='+' else -1 for c in row) for row in
         ('++++--++++------+++-+--++-+--+-+-++-----++----++++++--',
          '--++++--++++++-----++-+--++-+-+--+-+++----++------++++'))
    print('n',len(a),'short (k,gcd,j_max)',check(a,b))
    print('n',6*len(a),'lifted (k,gcd,j_max)',check(*step(a,b)))
