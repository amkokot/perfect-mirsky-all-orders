"""A ten-vertex hull at order 19. All comparisons are rational."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import bridge51 as w
from fractions import Fraction as Q
assert __debug__
P=w.P
B=P+Q(1,10**12)
r=Q('.99357')
tau=Q('.32765')
H=Q('.894')
D=Q('.553')
b=Q('.850')
for i in range(3000,4600):
    t0=Q(i,10000)
    t1=Q(i+1,10000)
    # The nearest normals are 7*pi/10 and 7*pi/13.
    q=max(w.cs(B/10)/w.cu(P/10-2*B*t1/130),
          w.cs(B/13)/w.cu(P/13-2*B*(1-t0)/130))
    A=2*P*(Q(1,10)-3*t1/130)
    C=2*B*(Q(1,10)-3*t0/130)
    assert q>=r
    assert (q**-3-w.cs(C))/w.sn(A)<tau,(i,float((q**-3-w.cs(C))/w.sn(A)))
    assert w.su(C)<D
print("return")
debit=tau**2/2
assert r**9*(1-debit+debit**2/2-debit**3/6)>=H
assert (2*B*Q('.46')/13)**2/2<debit
L=P/5
eta=sum((-1)**i*tau**(2*i+1)/(2*i+1) for i in range(5))
S=20*eta-2*P
T=tau*S-S*S/20
assert 0<S<10*tau and T<L**2*5/9
Z=Q('.027')
assert Z<L*10/9 and L*Z-Q(9,20)*Z**2>T
A=tau-tau**3/3-Z
assert A>0 and H>Q('.930')*w.cu(A)
print("vertices")
floors=[1000,993,987,980,974,968,962,955]
angles=[]
for i,x in enumerate(floors):
    assert 1000*r**i>=x
    t=w.sqrt(2*(1-r**i))/(1-(1-r**i)/3)
    assert t<1 and (not i or w.cu(t)<r**i)
    for j,u in enumerate(angles):
        a=(i-j)*(Q(3,10)+Q('.30')/130)
        c=(i-j)*(Q(3,10)+Q('.46')/130)
        assert 2*P*min(a-int(a),int(a)+1-c)>t+u
    angles.append(t)
print("orbit")
step=Q(1,10000)
i=0
while i*step<=T:
    v=i*step
    V=v+step
    W=L-w.sqrt(Q(9,5)*V)
    assert W>0
    G=D*(1+tau*tau)*(T-v)/W
    drop=max(tau*(k*S/10+w.sqrt(V*k*(10-k)/5)) for k in range(1,10))
    h=max(H,w.cs(eta)*(1-drop+drop**2/2-drop**3/6))
    assert G*h/(h-b)<1-(1-Q('.015')/(1-b))**3,(i,float(G),float(h))
    i+=1
print("PASS",i)
