from itertools import combinations, permutations
from collections import Counter, defaultdict
from functools import cache
def blocks(a):
    return [range(sum(a[:i]),sum(a[:i+1])) for i in range(len(a))]
def edges(a,mode='complete'):
    return list(combinations(range(len(a)),2)) if mode=='complete' else [(i,i+1) for i in range(len(a)-1)]
def support(a,es):
    # Expand in packed exponents with no carries.
    b=blocks(a)
    raw=[(p,q,1) for i,j in es for p in b[i] for q in b[j]]
    raw+= [(p,q,-1) for group in b for p,q in combinations(group,2)]
    assert max(Counter(x for p,q,s in raw for x in (p,q)).values(),default=0)<16
    poly={0:1}
    for p,q,s in raw:
        x,y=1<<(4*p),1<<(4*q)
        d={}
        for m,k in poly.items():
            if k:
                d[m+x]=d.get(m+x,0)+k
                d[m+y]=d.get(m+y,0)+s*k
        poly=d
    out=set()
    for m,k in poly.items():
        if k==0: continue
        ls=[]
        for group in b:
            v=tuple((m>>(4*p)&15)-group.stop+1+p for p in group)
            if any(x<y for x,y in zip(v,v[1:])):break
            ls.append(v)
        else:
            assert k>0
            out.add(tuple(ls))
    return out
@cache
def bip(n,m):
    # All linear orders on one bipartite component give exactly its acyclic orientations.
    ans=set()
    for ps in combinations(range(n+m),n):
        qs=[j for j in range(n+m) if j not in ps]
        s=[p-j for j,p in enumerate(ps)]
        t=[q-j for j,q in enumerate(qs)]
        for u in set(permutations(s)):
            for v in set(permutations(t)):
                ans.add((u,v))
    return ans
def team(a,es):
    b=blocks(a)
    out={0}
    for i,j in es:
        ss={sum(v<<(4*p) for p,v in zip([*b[i],*b[j]],s+t)) for s,t in bip(a[i],a[j])}
        out={p+q for p in out for q in ss}
    return {tuple(tuple(sorted((x>>(4*i)&15 for i in g),reverse=True)) for g in b) for x in out}
def intervals():
    for a in [(2,2,1,1),(3,2,1,1),(2,3,1,1),(3,3,1,1)]:
        rest=edges(a)[:-1]
        count=0
        for k in range(4 if a[0]==a[1]==3 else 6):
            for e in combinations(rest,k):
                groups=defaultdict(set)
                for u,v,(p,),(q,) in support(a,e):
                    groups[u,v,p+q].add(p)
                for x in groups.values():
                    assert max(x)-min(x)+1==len(x)
                count+=1
        assert count == (26 if a[0]==a[1]==3 else 32)
        print('intervals',a,count)
def det(M):
    if not M: return 1
    return sum((-1)**j*v*det(tuple(x[:j]+x[j+1:] for x in M[1:])) for j,v in enumerate(M[0]))
def roots():
    expected = {'A2': (3,7,7,10), 'B2': (4,11,12,24), 'G2': (6,22,31,172),
                'A3': (6,38,38,152), 'B3': (9,114,136,3664), 'C3': (9,114,135,3600)}
    for ty in expected:
        n=int(ty[1])
        d=n+(ty[0]=='A')
        if ty=='G2':
            r=[(1,0),(0,1),(1,1),(2,1),(3,1),(3,2)]
        else:
            r=[tuple(int(k==i)+s*int(k==j) for k in range(d)) for i,j in combinations(range(d),2) for s in ([-1] if d>n else [-1,1])]
            if d==n: r+=[tuple(int(i==j)*(2 if ty=='C3' else 1) for j in range(d)) for i in range(d)]
        w=Counter({(0,)*d:1})
        for row in r:
            w+=Counter({tuple(x+y for x,y in zip(u,row)):c for u,c in w.items()})
        ind=sum(det(tuple(tuple(sum(x*y for x,y in zip(v,u)) for v in sub) for u in sub))!=0 for k in range(n+1) for sub in combinations(r,k))
        row = len(r),ind,len(w),sum(m*m for m in w.values())
        assert row == expected[ty]
        print(ty,*row)
