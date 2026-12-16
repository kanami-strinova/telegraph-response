"""Factor test on every class with at least four normalized words through n=27.

Compile affine27.cpp with C++17 and pass the binary path as the only argument.
Conditional noise path counts give F and G without the slot recurrence.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import comb
from pathlib import Path
from subprocess import check_output
from sys import argv
import numpy as np
import sympy as sp

r,z=sp.symbols('r z')
@cache
def transform(n):
    # row m is coefficients of (1+t)^(n-m)(1-t)^m
    mat=np.zeros((n+1,n+1),dtype=object)
    for m in range(n+1):
        for i in range(n-m+1):
            for j in range(m+1):
                mat[m,i+j]+=(-1)**j*comb(n-m,i)*comb(m,j)
    return mat

def fg(n,b):
    # F+yG = conditional expectation given X_1=+1.
    s=[int(c) for c in format(b,'0%db'%n)]
    assert s[0]==0
    paths=Counter({(0,0):1})
    for bit in s[1:]:
        nxt=Counter()
        for (m,d),count in paths.items():
            for f in (m,m+1):
                nxt[f,d+((f&1)^bit)]+=count
        paths=nxt
    mat=np.zeros((n,n+1),dtype=object)
    for (m,d),count in paths.items(): mat[m,d]=count
    expanded=transform(n-1).T @ mat @ transform(n)
    assert not (expanded%(2**(n-1))).any()
    expanded//=2**(n-1)
    assert list(expanded[:,1])==[1-2*k for k in s]
    return tuple(sp.Poly.from_dict({(i,(j-p)//2):int(expanded[i,j]) for i in range(n)
                        for j in range(p,n+1,2) if expanded[i,j]},(r,z),domain=sp.ZZ) for p in [0,1])

def check(n,words):
    classes={w:fg(n,w) for w in words}
    assert len({p[0] for p in classes.values()})==1
    G=classes[words[0]][1]
    def norm(d):
        assert abs(d[0,0])==1
        return sp.Poly.from_dict({k:v*d[0,0] for k,v in d.items()},(r,z),domain=sp.ZZ)
    choices=[]
    seen=set()
    copies=0
    for factor,mul in G.factor_list()[1]:
        d=factor.as_dict()
        a=norm(d)
        b=norm({(a.degree(r)-i,j):v for (i,j),v in d.items()})
        if a==b:
            choices.append((a**mul,))
            copies+=int(mul>1)
        else:
            assert mul==1 and b not in seen and a not in seen
            seen.update((a,b))
            assert all(int(c)%2==0 for c in (a-b).coeffs())
            choices.append((a,b))
    assert 2**(len(seen)//2)==len(words)
    found=set()
    for oriented in product(*choices):
        j=sp.Poly(1,r,z,domain=sp.ZZ)
        for factor in oriented: j*=factor
        bits=0
        for i in range(n):
            c=int(j.nth(i,0))
            assert abs(c)==1
            bits=2*bits+(1-c)//2
        assert bits not in found and j==classes[bits][1]
        found.add(bits)
    assert found==set(words)
    return copies

if __name__=='__main__':
    if not __debug__ or len(argv)!=2:
        raise SystemExit('Use python factor_paths.py /path/to/affine27 (assertions enabled).')
    data=check_output([str(Path(argv[1]).resolve(strict=True)), '--classes'], text=True)
    counts,extras=Counter(),Counter()
    total=0
    for line in data.splitlines():
        if line.startswith('XOR class'):
            a,b=line.strip().split(':')
            n=int(a.split('=')[-1])
            words=list(map(int,b.split()))
            total+=len(words)
            extras[n]+=check(n,words)
            counts[n]+=1
        elif line.startswith('n='):
            print(line.split()[0], sum(counts.values()),'classes tested',sum(extras.values()),'repeated self-reciprocal factors',flush=True)
    assert sum(counts.values())==558 and total==2236
    print('Verified all 558 classes of size at least four, covering 2236 normalized words.')
