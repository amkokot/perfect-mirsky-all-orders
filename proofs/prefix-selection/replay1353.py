"""Run python3 -I -S -B replay1353.py here. Add --explore to include 40 through 63."""
from math import gcd
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib,subprocess,sys
assert __debug__
root=Path(__file__).resolve().parent

def roster(minimum):
    # First enumerate at each original order. Check that the retained
    # orders for each fixed pair and M form a single interval.
    counts={}
    for n in range(minimum,450):
        for d in range(2,n):
            for e in range(max(n+1-d,d+1),n+1):
                if gcd(d,e)==1:
                    k=d,e,n//d
                    prev,w=counts.get(k,(n-1,0))
                    assert prev==n-1
                    counts[k]=n,w+1
    # Independently construct the endpoints used by the sharded check.
    rows=[]
    for e in range(3,450):
        for d in range(2,e):
            if gcd(d,e)!=1:continue
            a=max(e,minimum)
            while a<=min(d+e-1,449):
                n=min((a//d+1)*d-1,d+e-1,449)
                assert a<=n and n//d*d<=a
                assert counts.pop((d,e,n//d))==(n,n-a+1)
                rows.append((n,d,e,n-a+1))
                a=n+1
    assert not counts
    assert (len(rows),sum(x[-1] for x in rows))=={50:(99338,4609655),40:(99631,4612740)}[minimum]
    return rows

def windows(tmp):
    source=(root/'scaled1321.cpp').read_bytes()
    assert hashlib.sha256(source).hexdigest()=='facadbe7bc839e28d72a7fd3344ed85fb545bbf3cf0d2c25e380f5362e8a233a'
    exe=Path(tmp)/'large'
    subprocess.run(['g++','-std=c++17','-O3','-Wall','-fsanitize=undefined',
                    '-fno-sanitize-recover=all','-x','c++','-','-o',exe],input=source,check=True)
    s=subprocess.check_output([exe],text=True).strip()
    assert s=='PASS 615 32960 1024'
    print('Bounded denominators from order 450',s,flush=True)

def build(tmp):
    source=(root/'prefix1353.cpp').read_bytes()
    assert hashlib.sha256(source).hexdigest()=='6055b25fe7ce1794fdedb2efd3ccd8d25374dfeac1f8333a21235657a3cee99c'
    exe=Path(tmp)/'prefix'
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
    return left,visits,fine

if __name__=='__main__':
    assert sys.argv[1:] in ([],['--explore'])
    subprocess.run([sys.executable,'-I','-S','-B',root/'guard1353.py'],check=True)
    minimum=40 if len(sys.argv)>1 else 50
    with TemporaryDirectory() as tmp:
        windows(tmp)
    data=roster(minimum)
    with TemporaryDirectory() as tmp:
        exe=build(tmp)
        rest=[];visits=0;fine=0
        for i in range(24):
            left,v,f=check(exe,data[i::24])
            rest.extend(left);visits+=v;fine+=f
            print('batch',i,'unresolved',left,flush=True)
            assert all(x[0]<50 for x in left)
    assert len({x[:3] for x in rest})==len(rest)
    if minimum==40:
        assert (len(rest),sum(x[-1] for x in rest),visits,fine)==(51,118,177165,47552)
    print('PASS from 50 including the unbounded tail. Finite part used 99338 groups for 4609655 noninitial incidences.')
