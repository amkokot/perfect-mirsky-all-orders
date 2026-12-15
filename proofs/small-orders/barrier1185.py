"""Exact obstruction to independently rephased permutation bounds. No dependencies."""
from fractions import Fraction as Q
from math import factorial
assert __debug__
x=[Q(i,1000)for i in [1000,1000,1000,950,950,845,810,632,125]]
D=10**7
a,b=Q(-7483989,D),Q(6075153,D)
P=Q(3141592653589793,10**15)
def cos(q):
    assert -4<q<4
    return sum((-1)**i*q**(2*i)/factorial(2*i)for i in range(16))
for n,j in enumerate([1,3,3,3,5,5,7,7],2):
    u=P*j/n
    assert a*cos(u)+b*cos(P/2-u)-cos(P/n)>Q(3,10**5)
assert 0<b and a*a+b*b<1
groups=[[0,1,2],[3,4],[5],[6],[7],[8]]
records=[
    [[2,3,1,5,0,6,4,8,7],[0,-5066050,41867007,11908237,-43799265,-12751974,4944600,0,-49720655]],
    [[2,4,1,0,5,7,3,6,8],[0,-9688575,24692658,-24386039,4385383,-762584258,9956005,-4579466,0]],
    [[4,0,1,2,5,6,8,3,7],[0,-40022466,5329941,-11027161,40440988,-5215695,11669070,13307726,-5059569]],
    [[2,0,3,6,1,4,7,5,8],[0,-24637368,24637368,-9830658,9657603,-4255693,4061370,237276396,0]],
    [[2,4,1,6,8,3,0,5,7],[0,-5237983,40643078,4676032,11379965,-12655357,-47643243,12172487,-5365569]],
    [[3,2,0,6,1,4,5,8,7],[0,4846848,-43559633,44236777,-12160946,12806886,-4760198,0,-38175343]],
    [[1,3,0,6,2,4,7,5,8],[0,25361240,-25361240,-9423713,9690875,-4468311,4234042,296928451,0]],
    [[1,3,0,5,2,6,4,8,7],[0,42190919,-42190919,-4988849,5063601,12132299,-12408106,0,-45860352]],
    [[3,0,6,2,1,4,5,8,7],[0,-41883028,-4974904,42370032,5007355,-12418801,12254917,0,-57396747]],
    [[1,2,4,0,6,3,8,5,7],[0,38504909,-5569815,-38667251,10536154,5320439,-15540632,-11828171,11797982]],
    [[1,4,6,0,2,3,7,5,8],[0,24445795,4266861,-24562601,-9909777,9538850,2455391407,-4660655,0]],
    [[2,3,1,5,0,6,4,8,7],[0,-5134375,41370327,11691675,-42142889,-13316648,4771676,0,-58166801]],
    [[3,2,0,5,1,7,4,6,8],[0,9852170,-24398680,24144299,-4360933,-10037285,366963022,3791522,0]],
]
def column(p,t,full=False):
    assert sorted(p)==list(range(9)) and len(t)==9
    u=[(Q(D*D-v*v,D*D+v*v),Q(2*D*v,D*D+v*v))for v in t]
    assert all(c*c+s*s==1 for c,s in u)
    def val(i):
        c,s=u[i]
        e,f=u[p[i]]
        return (x[p[i]]*(c*e+s*f),x[p[i]]*(c*f-s*e))
    if full:return [val(i) for i in range(9)]
    return [Q(1)]+[sum(val(i)[k]for i in g)/len(g)for g in groups for k in range(2)]
cols=[column(*r)for r in records]
rhs=[Q(1)]+[x[g[0]]*v for g in groups for v in (a,b)]
n=len(rhs)
assert len(cols)==n==13
M=[list(row)for row in zip(*cols,rhs)]
for i in range(n):
    j=next(j for j in range(i,n) if M[j][i])
    M[i],M[j]=M[j],M[i]
    M[i]=[v/M[i][i] for v in M[i]]
    for j in range(n):
        if j!=i:M[j]=[v-M[j][i]*w for v,w in zip(M[j],M[i])]
weights=[row[-1] for row in M]
assert min(weights)>Q(1,10**6)
assert all(sum(w*c[i] for w,c in zip(weights,cols))==v for i,v in enumerate(rhs))
print("PASS",n,"min weight in millionths rounded down",int(10**6*min(weights)))

# Differences under generators of the relabeling group.
for g in groups[:2]:
    for j in g[1:]:
        def delta(r):
            y=column(*r,full=True)
            return [u-v for u,v in zip(y[j],y[g[0]])]
        u,v=delta(records[0])
        assert any(u*t-v*s for s,t in map(delta,records[1:]))
print('PASS full affine dimension',2*len(x))
