"""Run from any directory with Python 3.9+ and a C++17 compiler."""
from pathlib import Path
from collections import Counter
from tempfile import TemporaryDirectory
import subprocess
import sys
from math import comb
from counts import roots, intervals, edges, support, team

folder = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Run this program with Python assertions enabled.")
jobs = (folder / 'cases.txt').read_text().splitlines()
cases = []
vectors = {}
print('Root system, number of positive roots, independent sets, distinct weights, zero-sum subsets')
roots()
intervals()
for line in jobs:
    sizes, mode, total, expected = line.split()
    a = tuple(map(int, sizes))
    es = edges(a, 'path' if mode == 'path' else 'complete')
    if mode == 'del':
        assert a == (2, 2, 1, 1) and es[-1] == (2, 3)
        es = es[:-1]
    elif mode == 'contract':
        assert a == (2, 2, 1)
        es += [(0, 2), (1, 2)]
    s = support(a, es)
    assert len(s) == int(total), (a, mode, len(s), total)
    cases.append((sizes, mode, total, expected))
    vector = list(map(int, expected.split(',')))
    assert len(vector) == 1 + sum(a[i]*a[j] for i,j in es)
    assert sum(vector) == int(total)
    vectors[sizes,mode] = vector
    if mode == 'complete':
        k = len(a)
        assert k >= 3 and vector[2] == comb(k,2) + sum(b >= 2 for b in a)
        t = team(a, es)
        print('team and Schur supports', sizes, len(t), len(s))
        assert t == s
    elif sizes == '222' and mode == 'path':
        t = team(a, es)
        assert t <= s and s-t == {((1, 1), (3, 1), (1, 1))}
        print('path 222', len(t),len(s),'missing',s-t)
for sizes in ('611', '1111', '11111'):
    a = tuple(map(int, sizes))
    s,t = support(a,edges(a)), team(a,edges(a))
    assert t == s
    print('team and Schur supports', sizes, len(t), len(s))
print('All degree-two flag coefficients agree with the formula in Section 6.')
for b in range(1,6):
    # Formula (9.1), cohomology, and the smaller path in Corollary 9.2.
    n = 2*b + 2
    formula, cohomology, shifted = [0]*n, [0]*n, [0]*n
    for i in range(b+1):
        for j in range(i+1):
            d = i+j
            formula[d] += 1
            formula[d+1] += i-j+1
            cohomology[d] += 1
            cohomology[d+1] += 1
            if i < b:
                shifted[d+2] += i-j+1
    assert vectors[str(b)+'11','complete'] == formula
    assert [x-y for x,y in zip(formula,cohomology)] == shifted
    assert sum(shifted) == comb(b+2,3) and shifted[1:] == shifted[1:][::-1]
print('Flag and exact-ideal vectors agree for (b,1,1), 1 <= b <= 5.')
deletion = [0] + vectors['2211','del']
contraction = vectors['221','contract'] + [0]
assert len(deletion) == len(contraction)
assert [x+y for x,y in zip(deletion,contraction)] == vectors['2211','complete']
print('Graded deletion-contraction holds for (2,2,1,1).')
cycle = [(0, 1), (0, 2), (1, 3), (2, 3)]
assert [len(support((3,3,1,1),es)) for es in (cycle,cycle[:-1])] == [1083,690]
print('four-cycle 1331 and deletion',1083,690)
print('sizes, graph, prime, ranks, sum / Schur support')
with TemporaryDirectory() as td:
    path = Path(td)/'ranks'
    subprocess.run(['c++','-std=c++17','-O3',str(folder/'ranks.cpp'),'-o',str(path)],check=True)
    with (Path(td)/'pivots.txt').open('w') as witness:
        for sizes,mode,total,expected in cases:
            for p in (65521,32749):
                r = subprocess.run([str(path),sizes,mode,total,str(p)],
                                   stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
                print(r.stdout.strip(),flush=True)
                if r.returncode:
                    print(r.stderr[-250:],file=sys.stderr)
                    r.check_returncode()
                got = r.stdout.split()[3]
                assert got == expected,(sizes,mode,p,got,expected)
                rows = Counter()
                for row in r.stderr.splitlines():
                    u,g,q,d,f,j,pivot = row.split()
                    assert (u,g,int(q)) == (sizes,mode,p)
                    assert 0 < int(pivot) < p
                    rows[int(d)] += 1
                assert [1]+[rows[i] for i in range(1,len(got.split(',')))] == list(map(int,got.split(',')))
                witness.write(r.stderr)
    data = (Path(td)/'pivots.txt').read_bytes()
    assert data == (folder/'pivots.txt').read_bytes(), 'Pivot files differ'
    print('All recomputed pivots match the saved witnesses.')
print('All checks passed.')
