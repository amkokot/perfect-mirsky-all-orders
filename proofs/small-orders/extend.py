"""Replay the 150..159 extension from the 160 packet using the Python standard library."""
from pathlib import Path
import tempfile,sys,subprocess,re,hashlib
assert __debug__
base=Path(__file__).resolve().parent
pins={"general.cpp":"ae116eecb4c6da6a887723548fcede29b3fcd42005e920484f6bc59cbaedb905","guard.py":"6bb3f3bb3ce6a592843033f72321863bdc51740da1a8e6021ffbe2cb86d8fa7d","verify.py":"923820efec86481efd6593bdf9efa27e6c0e4540babb3605ffd793ad6e45bbd8","upper.cpp":"5e9266ebf9fdffcde99a51e74d2e1323536cede21f6dd839db64bcc9bad60bbf","upper.py":"08662d33362c647aee224aca9bf7a336949a2ffb6e84451b73914006c90931bb"}
def src(name):
    data=(base/name).read_bytes()
    assert hashlib.sha256(data).hexdigest()==pins[name]
    return data.decode()
low=[[120,810,1030,1100,81],[130,730,1050,1120,81],[140,640,1060,1130,81],[144,620,1060,1130,83],[145,600,1060,1130,84],[146,590,1055,1120,85],[148,580,1050,1120,86],[150,575,1050,1120,86]]
terminal=[[150,580,1060,1130,86],[150,575,1055,1130,86]]
high=[[66,940,1005,1070,81],[72,900,1015,1090,81],[76,870,1015,1090,81],[80,850,1020,1120,81],[85,820,1035,1140,81],[95,790,1040,1140,81],[105,760,1050,1150,81],[120,710,1060,1160,81],[140,680,1060,1160,81],[150,620,1070,1160,81],[150,670,1060,1220,81],[150,680,1065,1220,81],[132,670,1060,1160,81],[140,630,1065,1150,83],[144,620,1065,1150,83]]

def once(s,old,new):
    assert s.count(old)==1,old
    return s.replace(old,new)

def build(tmp,is_high):
    name='upper.cpp' if is_high else 'general.cpp'
    code=once(src(name),'160<=n && n<=254','150<=n && n<=159')
    rows=high if is_high else low
    raw=re.search(r'const Bank banks\[\]=.*?;',code)[0]
    table='const Bank banks[]={'+','.join('{'+','.join(map(str,row[:4]))+'}' for row in rows)+'};'
    code=once(code,raw,table)
    if not is_high:
        checks=' || '.join('(h>=%d && z>=%d*m && Z<=%d*m && V<=%d*m)'%tuple(r[:4]) for r in terminal)
        code=once(code,'if(!signedok && !bank)return res;',
        'if(inputs && h==n && ('+checks+'))bank=h;\n        if(!signedok && !bank)return res;')
    print(name,hashlib.sha256(code.encode()).hexdigest(),flush=True)
    exe=str(Path(tmp)/'proof')
    subprocess.run(['g++','-x','c++','-std=c++17','-Wall','-O2','-fsanitize=undefined','-fno-sanitize-recover=all','-','-o',exe],input=code,text=True,check=True)
    return exe

def env(s):
    d=dict(__name__='extension',__file__=__file__)
    exec(s,d)
    return d

def upper(tmp):
    s=once(src('upper.py'),'    n=160','    n=150')
    s=once(s,"Q('.333')","Q('.330')")
    s=once(s,'range(160,255)','range(150,160)')
    s=s[:s.index('    root=Path(__file__)')]+'\n'+s[s.index('import hashlib,sys,subprocess'):]
    ns=env(s)
    ns['banks']()
    for b in high:
        assert b[1]>=600 and b[2]<=1080
        print(b,ns['test'](*b,False))
    ns['bridges'](build(tmp,True))

def lower(tmp):
    s=once(src('guard.py'),'    n=160','    n=150')
    s=once(s,"Q('.333')","Q('.331')")
    s=once(s,"Q('.85')","Q('.89')")
    s=once(s,'h*rho>=86','h*rho>=81')
    s=once(s,"aa<Q('.037')","aa<Q('.039')")
    s=once(s,"Q('.72')","Q('.76')")
    ordinary=env(s)
    full=env(once(s,'(1+V*n/22)','1'))
    ordinary['bad']()
    for rows,tests in [(low,ordinary),(terminal,full)]:
        for b in rows:print(b,[tests['test'](*b,w) for w in (0,1)])
    verifier=env(src('verify.py'))
    exe=build(tmp,False)
    rows=[]
    for n in range(150,160):
        row=verifier['replay'](n,exe)
        rows.append(row)
        print(row,flush=True)
    print('low',sum(row[1] for row in rows),hashlib.sha256(str(rows).encode()).hexdigest())

with tempfile.TemporaryDirectory() as tmp:
    if 'upper' in sys.argv or len(sys.argv)==1:upper(tmp)
    if 'lower' in sys.argv or len(sys.argv)==1:lower(tmp)
