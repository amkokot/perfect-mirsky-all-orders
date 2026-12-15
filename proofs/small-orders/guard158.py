from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from price81 import *
guard(17,5,[1000,990,981,970,961,952,942,934,925,915,906,898,810,810],710,'.8','.88','.43','.6',Q(1,6),Q(1,3),340)
B=P+Q(1,10**12)
r=Q('.9908')
H=Q('.854')
b=Q('.775')
L=P/7
for i in range(4500,5800):
    t0=Q(i,10000)
    t1=Q(i+1,10000)
    A=2*P*t0/17
    C=2*B*t1/17
    q=max(w.cs(B/18)/w.cu(P/18-2*B*t1/51),w.cs(B/17)/w.cu(P/17-2*B*(1-t0)/51))
    assert q>=r
    tau=Q('.2432') if i<5300 else Q('.241')
    assert (q**-3-w.cs(C))/w.sn(A)<tau,(i,float((q**-3-w.cs(C))/w.sn(A)))
    D=Q('.196') if i<5300 else Q('.215')
    assert w.su(C)<D
for tau,D in [(Q('.2432'),Q('.196')),(Q('.241'),Q('.215'))]:
    debit=14*tau**2/6
    assert r**2*(1-debit+debit**2/2-debit**3/6)>=H
    assert D**2/2<debit
    eta=sum((-1)**i*tau**(2*i+1)/(2*i+1) for i in range(5))
    S=28*eta-2*P
    t=tau*S-S*S/28
    assert S<14*tau
    assert t<L**2*7/13
    Z=(L-1/w.sqrt(1/(L**2-Q(13,7)*t)))*Q(14,13)
    assert Z<2*(tau-tau**3/3)
    G=D*(1+tau*tau)*Z
    print(float(tau),float(G),float(G*H/(H-b)))
    assert G*H/(H-b)<1-(1-Q('.069')/(1-b))**3
print('PASS')
