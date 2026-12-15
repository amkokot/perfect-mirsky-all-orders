"""Exact obstruction to independently rephased permutation bounds. No dependencies."""
from fractions import Fraction as Q
from math import factorial
assert __debug__
x=[Q(i,1000)for i in [1000,1000,1000,965,965,845,810,632,125]]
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
    [[3,0,1,6,5,8,7,4,2],[0,-32456818,6808325,32649662,26461895,-6099842,-5218127,62427326,-51387840]],
    [[4,0,5,1,2,6,3,8,7],[0,-42404239,-5138238,5176602,42986929,12094593,-12116950,0,-51340405]],
    [[2,3,1,5,0,6,7,4,8],[0,-9698622,24674289,4383650,-24815299,-577661072,-4159132,9140670,0]],
    [[3,0,1,5,2,7,4,6,8],[0,-24721514,9672838,24558942,-4454594,-9918550,360578852,3619257,0]],
    [[1,3,0,5,2,6,4,8,7],[0,40902555,-40902555,-5163359,5167402,11898304,-12439072,0,-52341559]],
    [[3,6,1,2,0,4,7,5,8],[0,4338235,-9798580,24423207,-24564719,9817196,-1299264481,-4577242,0]],
    [[2,0,4,1,6,3,7,5,8],[0,-24837591,24837591,9560551,-9656570,-4419969,4311400,254843220,0]],
    [[4,2,0,1,6,3,7,5,8],[0,9472337,-25098427,-4483683,24910741,387381929,-10083352,3417964,0]],
    [[1,3,4,2,0,6,8,5,7],[0,31079546,7287336,-7178699,-30335760,0,41419127,-56015107,3602237]],
    [[1,5,3,0,2,6,7,4,8],[0,25164694,9620737,-24654242,-4458441,-9679407,4017177,153992160,0]],
    [[1,2,4,0,5,6,3,8,7],[0,41208973,-5156990,-40187376,11600685,-13730182,4694644,0,-47145794]],
    [[4,5,1,0,2,6,3,8,7],[0,11413620,-5194880,-40604389,41284807,-13868070,4725540,0,-50442874]],
    [[2,3,1,5,0,6,4,8,7],[0,-5233050,40677019,11394401,-41366312,-13778708,4708634,0,-47837936]],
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

# For k>=5 even all power-direction ratios are vacuous.
assert a*a+b*b<Q(965,1000)**2
c,d=Q(1),Q(0)
for k in range(1,7):
    c,d=c*a-d*b,c*b+d*a
    if k<=2:
        # Membership in a triangle on zero and two short roots.
        i,j=(Q(2,3),Q(4,5)) if k==1 else (-Q(1,2),-Q(2,5))
        u,v=cos(P*i),cos(P/2-P*i)
        w,y=cos(P*j),cos(P/2-P*j)
        det=u*y-v*w
        left,right=c*y-d*w,d*u-c*v
        assert min(left,right,det-left-right)>Q(1,1000)
    elif k<6:
        for j in (-3,-1,1,3,5):
            phi=P*j/5
            assert c*cos(phi)+d*cos(P/2-phi)<cos(P/5)-Q(1,1000)
    else:
        assert c*c+d*d<Q(808,1000)**2
print("PASS all power-direction ratios")
