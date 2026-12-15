"""Small exact controls on the group diamond construction."""
from itertools import permutations
assert __debug__
def compose(p,q):return tuple(p[i] for i in q)
def apply(p,x):return tuple(x[p.index(i)] for i in range(len(p)))
def add(v):return tuple(map(sum,zip(*v)))
def neg(x):return tuple(-i for i in x)
def dot(x,y):return sum(i*j for i,j in zip(x,y))
count=0
for m in range(4,9):
    u=(1,-1,0,0)+(0,)*(m-4)
    v=(0,0,1,-1)+(0,)*(m-4)
    for k in range(2,m//2+1):
        t=tuple(i^1 if i<2*k else i for i in range(m))
        for rem in permutations([0,3]+list(range(4,m))):
            p=(2,rem[0],1)+rem[1:]
            r=tuple(p.index(i)for i in range(m))
            ops=(p,compose(t,compose(p,t)),compose(r,t),compose(t,r))
            assert all(compose(t,ops[i])==compose(ops[i^1],t) for i in range(4))
            def F(w):return add(apply(g,w) for g in ops)
            assert dot(v,F(u))>=4 and dot(v,F(u))==-dot(u,F(v))
            assert apply(t,F(u))==neg(F(u))
            count+=1
print('PASS',count)
