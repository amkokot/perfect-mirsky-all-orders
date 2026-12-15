"""From this directory run python3 -I -S -B replay1280.py. No external data."""
from pathlib import Path
from math import gcd
from tempfile import TemporaryDirectory
import hashlib,subprocess,sys
assert __debug__
root=Path(__file__).resolve().parent

def groups():
    # m=e,...,min(d+e-1,449), truncated below at 160.
    for e in range(3,450):
        for d in range(2,e):
            if gcd(d,e)!=1:continue
            a=max(e,160)
            while a<=min(d+e-1,449):
                n=min((a//d+1)*d-1,d+e-1,449)
                assert a<=n and n//d*d<=a
                yield n,d,e,n-a+1
                a=n+1

def roster():
    data=list(groups())
    # Independent enumeration at the actual order.
    expected={}
    for n in range(160,450):
        for d in range(2,n):
            for e in range(max(n+1-d,d+1),n+1):
                if gcd(d,e)==1:
                    k=d,e,n//d
                    prev,w=expected.get(k,(n-1,0))
                    assert prev==n-1
                    expected[k]=n,w+1
    assert len(data)==len(expected)==91469
    for n,d,e,w in data:assert expected.pop((d,e,n//d))==(n,w)
    assert not expected and sum(w for n,d,e,w in data)==4408592
    return data

def build(tmp,finer):
    source=(root/'compact1280.cpp').read_bytes()
    assert hashlib.sha256(source).hexdigest()=='b73ca1c26ca8e08d950269f6c83abcdf027971b9fb5c2c6b7896c77e6ec36017'
    if finer:
        assert source.count(b'd==2?384')==1
        source=source.replace(b'd==2?384',b'd==2?1024')
    exe=Path(tmp)/('fine' if finer else 'regular')
    subprocess.run(['g++','-std=c++17','-O3','-Wall','-fsanitize=undefined',
                    '-fno-sanitize-recover=all','-x','c++','-','-o',exe],input=source,check=True)
    return exe

def check(exe,rows):
    msg=''.join(f'{n} {d} {e}\n' for n,d,e,w in rows)
    out=subprocess.check_output([exe],input=msg,text=True).splitlines()
    assert out[-1].startswith('TOTAL ')
    count,passed,visits,fine=map(int,out[-1].split()[1:])
    assert count==len(rows) and count-passed==len(out)-1
    active={row[:3]:row for row in rows}
    left=[]
    for line in out[:-1]:
        assert line.startswith('OPEN ')
        left.append(active.pop(tuple(map(int,line.split()[1:4]))))
    return left,visits

if __name__=='__main__':
    subprocess.run([sys.executable,'-I','-S','-B',root/'scalar1280.py'],check=True)
    data=roster()
    with TemporaryDirectory() as tmp:
        exe=build(tmp,False)
        rest=[];visits=0
        for i in range(24):
            left,v=check(exe,data[i::24])
            rest.extend(left);visits+=v
            print('batch',i,'refine',left,flush=True)
        print('regular',len(data)-len(rest),'visits',visits,flush=True)
        if rest:
            unpaid,v=check(build(tmp,True),rest)
            print('fine visits',v,flush=True)
            assert not unpaid,unpaid
    print('PASS 91469 groups, 4408592 noninitial chambers at 160..449')
