"""Exact enumeration of the all-parameter response class via integer bivariate factors.
Usage: python partners.py ++-++---+      |      python partners.py --test
Requires SymPy. Outputs one representative for overall sign, with reversal retained.
"""
from collections import defaultdict
from itertools import product
from sys import argv
import sympy as S
from results import string, printword, fg, neg, rev, mult, one, mv, minus, tensor, H
r,z=S.symbols('r z')

def divide_one_minus_z(p):
    rows=defaultdict(dict)
    for (i,j),v in p.items(): rows[i][j]=v
    out={}
    for i,row in rows.items():
        s=0
        for j in range(max(row)+1):
            s+=row.get(j,0)
            if s: out[i,j]=s
        assert s==0
    return out

def peel(f,g,n):
    s=[]
    for length in range(n,0,-1):
        a=g.get((0,0),0)
        assert a in (-1,1) and f.get((0,0))==1
        assert all((i or not j) for i,j in g)
        s.append(a)
        b=divide_one_minus_z(minus(f,mv(g,a,0,1)))
        d=divide_one_minus_z(minus(g,mv(f,a)))
        assert all(i>=1 for i,j in d)
        f,g=b,mv(d,1,-1)
    assert f==one and not g
    return tuple(s)

def norm(p):
    assert abs(p[0,0])==1
    return mv(p,p[0,0])

def key(p):return tuple(sorted(p.items()))

def partners(s,details=False):
    n=len(s)
    f,g=fg(s)
    _,fac=S.factor_list(S.Poly.from_dict(g,(r,z),domain=S.ZZ))
    options={key(one):one}
    counts=defaultdict(int)
    for h,e in fac:
        p=norm({k:int(v) for k,v in h.as_dict().items()})
        q=norm(rev(p,h.degree(r)))
        if p!=q:counts[min(key(p),key(q))]+=e
        for _ in range(e):
            temp={}
            for u in options.values():
                for v in [p,q]:
                    w=mult(u,v); temp[key(w)]=w
            options=temp
    expected=1
    for m in counts.values(): expected*=m+1
    assert len(options)==expected
    out=set()
    for b in options.values():
        w=tuple(b.get((i,0),0) for i in range(n))
        assert w==peel(f,b,n) and fg(w)==(f,b)
        out.add(w)
    assert len(out)==expected
    if details:
        print('length',n,'factor degrees and multiplicities',[(h.degree(r),e) for h,e in fac],
              'sign-normalized class size',len(out),'modulo reversal',(len(out)+1)//2)
    return out

def test():
    # Exhaustive comparison against direct grouping. Every member is factored independently.
    total=0
    for n in range(1,11):
        bins=defaultdict(set)
        for t in product([1,-1],repeat=n-1):
            a=(1,)+t
            bins[key(fg(a)[0])].add(a)
        for orbit in bins.values():
            for a in orbit:
                assert partners(a)==orbit
                total+=1
    print('Exact complete-orbit test passed:',total,'sign-normalized words, n <= 10')
    x,y=string('+---++-++'),string('++---+--+')
    cases=[('9-slot example',tensor(H,H),4), ('12-slot example',string('++-++-+++---'),2),
           ('27-slot mixed example',x+neg(y)+y,4), ('27-slot tensor example',tensor(H,tensor(H,H)),8)]
    for name,a,d in cases:
        print(name)
        words=partners(a,True)
        assert len(words)==d
        if name=='27-slot mixed example':assert x+neg(x)+y in words
        for s in sorted(words,reverse=True):print('   ',printword(s))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if '--test' in argv: test()
    else:
        for s in sorted(partners(string(argv[1] if len(argv)>1 else '++-++---+'),True),reverse=True):
            print(printword(s))
