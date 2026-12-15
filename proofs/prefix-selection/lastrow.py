"""Run python3 -I -S -B lastrow.py alongside lastrow.cpp, flat1091.json and seven1107.json."""
from pathlib import Path
from fractions import Fraction as Q
from math import floor,ceil,factorial
from tempfile import TemporaryDirectory
import hashlib,json,subprocess
assert __debug__
root=Path(__file__).resolve().parent
S=10**7
M=10**6
K=96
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
def cosup(x):
    # Round argument down, then evaluate the degree 20 upper bound
    # at that rational argument with integer arithmetic.
    R=10**9
    t=floor(R*x)
    v=sum((-1)**i*t**(2*i)*R**(20-2*i)*(factorial(20)//factorial(2*i)) for i in range(11))
    return -((-S*v)//(R**20*factorial(20)))
raw=(root/'flat1091.json').read_bytes()
assert hashlib.sha256(raw).hexdigest()=='6f1f0b50f0255206afd5ef1af74d010e2b89a5e9cbc0b14e178522e824b6e043'
seven=(root/'seven1107.json').read_bytes()
assert hashlib.sha256(seven).hexdigest()=='8ac4a46ad3a85f670be83614d41dd96ea38ca3dacd5367b7b0e156b4f3a9d4af'
def rates(a):
    x=trig(a)
    y=trig(a,1)
    return (Q(978249,M)*x+Q(18115,M)*y,x+Q(139,1000)*y,x-Q(103,1000)*y)
eps=Q(1,10**10)
C,Y=Q(978249,M),Q(18115,M)
# Check triangle containment and the bound on |1-lambda|.
assert C*trig(D)-Y*trig(D,1)+eps<trig(P/11)
assert C*trig(D)+Y*trig(D,1)+eps<trig(P/12)
assert trig(D)-Q('.139')*trig(D,1)+eps<trig(P/11)
assert trig(D)-Q('.103')*trig(D,1)+eps<trig(P/12)
assert 2*trig(4*P/11,1)+eps<Q('1.820')
records=json.loads(raw)+[(L,U,11,y)for L,U,y in json.loads(seven)]
data=[len(records)]
for box,(L,U,h,y) in enumerate(records):
    ends=([0,120,185,235,285] if box<4 else [0,58,80,105,130,170,300])
    j=box if box<4 else box-4
    L=[1000]+[800]*8+[710]*2+[(235 if box<4 else 285),ends[j]]
    U=[1000]*11+[(285 if box<4 else 300),ends[j+1]]
    b=[M]*h+y[13:-2]
    w,u=y[-2:]
    assert b==sorted(b,reverse=True) and min(b)>0 and min(w,u)>=0
    assert max(b)<=M and b[-1]+w+u<=M and u==0
    ang=[Q(i,M) for i in y[:13]]
    data+=L+U+b
    rt=[rates(x) for x in ang]
    for g in range(3):data.extend(floor(S*b[i]*(rt[i][g]-eps))for i in range(13))


    for l in range(13):
        for h in range(l,13):
            t=[0]*13
            if h==12:
                if l==12:t[12]=floor(S*(-w*Q(182,100)))
                else:t[12]=-S*w
            v=sum(ang[l:h+1])+(h-l+1)*B
            assert 0<v<40
            T=max(0,min(abs(v-2*j*P) for j in range(9))-eps)
            if l<h:
                for j in range(l,h+1):
                    t[j]-=ceil(S*T*T*b[j]/(8*K*K))
            data+=[w*S]+t
            data.extend(cosup(T*j/K)for j in range(K+1))
with TemporaryDirectory() as tmp:
    exe=tmp+'/grid'
    subprocess.run(['g++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',root/'lastrow.cpp','-o',exe],check=True)
    subprocess.run([exe],input=' '.join(map(str,data)),text=True,check=True)
