"""Run python3 -I -S -B grid13.py alongside grid13.cpp and flat1091.json."""
from pathlib import Path
from fractions import Fraction as Q
from math import floor,ceil,factorial
from tempfile import TemporaryDirectory
import hashlib,json,subprocess
assert __debug__
root=Path(__file__).resolve().parent
S=10**7
M=10**6
K=64
P=Q(3141592653589793,10**15)
def atan(i):
    return sum(Q((-1)**j,(2*j+1)*i**(2*j+1)) for j in range(24))
mid=16*atan(5)-4*atan(239)
assert abs(P-mid)+16*Q(1,49*5**49)+4*Q(1,49*239**49)<Q(1,10**15)
assert Q(4**32,factorial(32))<Q(1,10**15)
B=(Q(7,11)+Q(9,12))*P/2
D=B-7*P/11
def trig(x,j=0):
    assert abs(x)<4
    return sum((-1)**i*x**(2*i+j)/factorial(2*i+j) for i in range(16))
def rates(a):
    s=lambda x:trig(x,1)
    return (Q(978249,M)*trig(a)+Q(18115,M)*s(a),
       trig(P/11)*trig(a+D)+Q(286,1000)*s(a+D),
       trig(P/12)*trig(D-a)+Q(262,1000)*s(D-a))
def cosup(x):
    # Round argument down, then evaluate the degree 20 upper bound
    # at that rational argument with integer arithmetic.
    R=10**9
    t=floor(R*x)
    v=sum((-1)**i*t**(2*i)*R**(20-2*i)*(factorial(20)//factorial(2*i)) for i in range(11))
    return -((-S*v)//(R**20*factorial(20)))
raw=(root/'flat1091.json').read_bytes()
assert hashlib.sha256(raw).hexdigest()=='6f1f0b50f0255206afd5ef1af74d010e2b89a5e9cbc0b14e178522e824b6e043'
data=[]
eps=Q(1,10**10)
assert len(json.loads(raw))==4
for box,(L,U,h,y) in enumerate(json.loads(raw)):
    assert L==[1000]+[910]*4+[827]*4+[710]*2+[235,[0,120,185,235][box]]
    assert U==[1000]*10+[760,285,[120,185,235,285][box]]
    b=[M]*h+y[13:-2]
    w,u=y[-2:]
    assert b==sorted(b,reverse=True) and min(b)>0 and min(w,u)>=0
    ang=[Q(i,M) for i in y[:13]]
    data+=L+U+b
    rt=[rates(x) for x in ang]
    for g in range(3):data.extend(floor(S*b[i]*(rt[i][g]-eps))for i in range(13))
    c=trig(P/12)-eps
    d=trig(9*P/12)+eps
    for l in range(13):
        for h in range(l,13):
            t=[0]*13
            if h==12:
                if l==12:t[12]=floor(S*(-w*Q(182,100)+u*(c-d)))
                else:
                    t[l]=S*((w-u) if l==11 else -w-u)
                    t[12]=floor(S*(u*c-w))
            v=sum(ang[l:h+1])+(h-l+1)*B
            assert 0<v<40
            T=max(0,min(abs(v-2*j*P) for j in range(9))-eps)
            data+=t+[ceil(S*T*T*sum(b[j]*U[j]for j in range(l,h+1))/(8*K*K))]
            data.extend(cosup(T*j/K)for j in range(K+1))
with TemporaryDirectory() as tmp:
    exe=tmp+'/grid'
    subprocess.run(['g++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',root/'grid13.cpp','-o',exe],check=True)
    subprocess.run([exe],input=' '.join(map(str,data)),text=True,check=True)

