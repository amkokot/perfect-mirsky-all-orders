"""Run python3 -I -S -B replay1376.py here. Add --setup to test the guards, builds, roster and three finite inputs."""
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
    assert (len(rows),sum(x[-1] for x in rows))==(99631,4612740)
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
    source=(root/'prefix1376.cpp').read_bytes()
    assert hashlib.sha256(source).hexdigest()=='98a9c156dafa4f9933e2859c1cc295b2ed377269f4b65a4a24177e0fcad20b84'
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
    assert sys.argv[1:] in ([],['--setup'])
    subprocess.run([sys.executable,'-I','-S','-B',root/'guard1376.py'],check=True)
    minimum=40
    with TemporaryDirectory() as tmp:
        windows(tmp)
    data=roster(minimum)
    with TemporaryDirectory() as tmp:
        exe=build(tmp)
        if len(sys.argv)>1:
            sample=[t for t in data if t[:3] in {(40,20,21),(101,2,101),(449,223,227)}]
            assert len(sample)==3
            assert not check(exe,sample)[0]
            print('PASS setup only, finite samples',sample)
            sys.exit(0)
        visits=0
        fine=0
        for i in range(24):
            left,v,f=check(exe,data[i::24])
            visits+=v
            fine+=f
            print('batch',i,'unresolved',left,flush=True)
            assert not left
    assert (visits,fine)==(174731,45543)
    print('PASS from 40 including the unbounded tail. Finite part used 99631 groups for 4612740 noninitial incidences.')
