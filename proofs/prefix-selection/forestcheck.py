"""Finite sanity check of the permutation statements in FOREST.md."""
assert __debug__
from itertools import permutations
def blocks(s):
    out=[]
    seen=set()
    for i in range(len(s)):
        if i not in seen:
            b=set()
            while i not in b:
                b.add(i);i=s[i]
            out.append(b)
            seen.update(b)
    return out
def one(p,pins,reverse):
    n=len(p)
    free=[j for j in range(n)if j not in pins]
    if reverse:free.reverse()
    s=list(p)
    for i,v in zip(free,sorted(p[j]for j in free)):s[i]=v
    q=s.copy()
    for i,row in enumerate(free):
        j=free.index(s.index(p[row]))
        while j>i:
            a,b=free[j-1:j+1]
            assert s[a]<s[b]
            s[a],s[b]=s[b],s[a]
            if not any({a,b}<=c for c in blocks(q)):
                q[a],q[b]=q[b],q[a]
            j-=1
    assert tuple(s)==p
    assert all(q[i]==p[i]for i in pins)
    assert all(max(q[:i])>=i for i in range(1,n))
    for c in blocks(q):
        assert {p[i]for i in c}==c
        u=[];v=[]
        for i in free:
            if i in c:
                u.append(q[i]);v.append(p[i])
                assert all(x<=y for x,y in zip(sorted(u),sorted(v)))
    if len(pins)==1 and not reverse and n>1:
        i=next(iter(pins))
        assert len(blocks(q))==1+(p[i]==i)
    if not pins and not reverse:
        assert len(blocks(q))==1
        k=0
        while k<n-1:
            assert q[k]>k
            k=q[k]
        while k!=0:
            assert q[k]<k
            k=q[k]
for n in range(1,7):
    count=0
    for p in permutations(range(n)):
        if any(max(p[:i])<i for i in range(1,n)):continue
        for mask in range(2**n):
            for rev in (0,1):
                one(p,{i for i in range(n)if mask>>i&1},rev)
                count+=1
    print(n,count)
