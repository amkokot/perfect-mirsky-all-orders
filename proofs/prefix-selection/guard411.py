"""Spectral projection on the long odd cycle, order 16."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from price81 import w,P,Q,guard
assert __debug__
U=P+Q(1,10**12)
def coslo(x):return w.cs(x*U)
def coshi(x):return w.cu(x*P)
c=coslo(Q(1,16))
for h,v in [(1,'.287'),(3,'.2365'),(5,'.1676'),(7,'.06820')]:
    a=16-h
    assert a*(coshi(Q(1,a)-Q(1,16))-c)<Q(v)
assert 2*c*Q('.383')**2>Q('.287')
for h,g,d,L,B in [(3,'.3379','.32143',[635,383,383],'.2365'), (5,'.2293','.07264',[824,710,635,473,473],'.1676')]:
    g,d=Q(g),Q(d)
    L=[Q(v,1000) for v in L]
    assert c-coshi(Q(1,h)-Q(1,16))>d
    assert 2*w.sn(P/h)*w.sn(P/16)>g
    D=[(d+g)*v-g*sum(L)/h for v in L]
    assert all(v>=0 for v in D[:3])
    lower=L[:3]+[Q('.383')]*(h-3)
    assert sum(v*((2*t if v>=0 else 2)-x) for t,v,x in zip(lower,D,L))>Q(B)
assert c-coshi(Q(1,7)-Q(1,16))>Q('.01248')
assert c-coshi(Q(1,9)+Q(1,16))>Q('.1258')
assert 2*w.sn(P/7)*w.sn(P/16)>Q('.1692')
assert 9*(coslo(Q(1,15))-coshi(Q(1,9)))>Q('.345')
assert Q('.939')<coslo(Q(1,9))<coshi(Q(1,9))<Q('.940')
assert w.su(U/9)<Q('.3421')
L=[Q('.85'),Q('.83'),Q('.80')]+[Q(0)]*4
assert (Q('.06820')-Q('.01248')*sum(x*x for x in L))/Q('.1258')<Q('.6')**2
assert w.sn(2*P/9)>Q('.6')
for m in range(8):
    k=Q('.94')**2*m*(9-m)/9+Q('.3421')**2*(9-m)
    q=[[660,569,432],[0,725,540],[0,0,599]][m] if m<3 else [0]*3
    mu=[Q(i,1000) for i in q]+[Q(0)]*4
    a=[x+int(i<m) for i,x in enumerate(mu)]
    dual=(sum(x*x for x in a)+Q('.1692')*sum(a)**2/(7*Q('.01248')))/Q('.18168')
    assert Q('.06820')*(k/Q('.1258')+dual)<(Q('.345')+m*Q('.939')+sum(x*y for x,y in zip(mu,L)))**2
L=[1000,983,966,950,934,918,902,887,871,856,840,824]
for z,g in [(705,504),(715,465),(725,430),(735,399),(740,385),(745,371),(750,359)]:guard(15,7,L,z,'.58','.88','.20','.73',0,Q(1,2),g)
print("PASS")
