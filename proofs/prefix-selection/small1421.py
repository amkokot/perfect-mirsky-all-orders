"""Replay all groups, or use --upper (N>=32), --lower (N<32), --setup (build, guard, roster and smoke tests)."""
from collections import Counter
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
    for n in range(minimum,40):
        for d in range(2,n):
            for e in range(max(n+1-d,d+1),n+1):
                if gcd(d,e)==1:
                    k=d,e,n//d
                    prev,w=counts.get(k,(n-1,0))
                    assert prev==n-1
                    counts[k]=n,w+1
    # Independently construct the endpoints used by the sharded check.
    rows=[]
    for e in range(3,40):
        for d in range(2,e):
            if gcd(d,e)!=1:continue
            a=max(e,minimum)
            while a<=min(d+e-1,39):
                n=min((a//d+1)*d-1,d+e-1,39)
                assert a<=n and n//d*d<=a
                assert counts.pop((d,e,n//d))==(n,n-a+1)
                rows.append((n,d,e,n-a+1))
                a=n+1
    assert not counts
    assert (len(rows),sum(x[-1] for x in rows))=={7:(696,3194),32:(399,1574)}[minimum]
    return rows

def build(tmp,variant="base"):
    # The upper proof only uses the base kernel. Two optional changes of
    # constants below 32 are reconstructed here and pinned to the checked files.
    source=(root/'prefix1421.cpp').read_bytes()
    assert hashlib.sha256(source).hexdigest()=='9c082196198c830f7be420cd7b5ce89a06f8a65a780f8fcd82d73e256ab355dd'
    src=source.decode()
    if variant=="rank16":
        src=src.replace('if(h<=39)for(const auto& row:extra){',"""if(h==16 && V<=1160*m && Z<=1032*m && R>=14350*m &&
                    w>=16*(1800*m+up(225*m,res.V)*h))return true;
                 if(h<=39)for(const auto& row:extra){""")
        assert hashlib.sha256(src.encode()).hexdigest()=="76263ee005180935b3efe5fa9f30520431362b0a16338593182564d1144ba6fd"
    elif variant=="leakage":
        src=src.replace('if(zz>2*F && V<=1400*m', """if(d==2 && h<n && h>=16){
                I b=divq(2*V*h,10,true);
                cost=min(cost,ratio(up(900*m,sq(b)),b-F));
            }
            if(zz>2*F && V<=1400*m""")
        assert hashlib.sha256(src.encode()).hexdigest()=="62b4a9f2939c14c5a1ec6003a200c5d04659a961fcb24fd8acc08752220ec264"
    else:assert variant=="base"
    source=src.encode()
    exe=Path(tmp)/variant
    subprocess.run(['g++','-std=c++17','-O3','-Wall','-fsanitize=undefined',
                    '-fno-sanitize-recover=all','-x','c++','-','-o',exe],input=source,check=True)
    return exe

def check(exe,rows):
    msg=''.join(f'{n} {d} {e}\n' for n,d,e,w in rows)
    out=subprocess.check_output([exe],input=msg,text=True).splitlines()
    assert out[-1].startswith('TOTAL ')
    count,passed,visits,fine=map(int,out[-1].split()[1:])
    assert count==len(rows) and count-passed==len(out)-1
    active={row[:3] for row in rows}
    left={}
    for line in out[:-1]:
        assert line.startswith('OPEN ')
        n,d,e,i=map(int,line.split()[1:5])
        active.remove((n,d,e))
        assert 0<=i<(16384 if n>=32 else 1024 if n>=30 else 256)
        left[n,d,e]=i
    return left,visits,fine

def audit(rows,failed):
    counts=Counter()
    paid=Counter()
    assert set(failed)<={r[:3] for r in rows}
    for n,d,e,w in rows:
        counts.update(range(n-w+1,n+1))
        if (n,d,e) not in failed:paid.update(range(n-w+1,n+1))
    print('Covered',sum(paid.values()),'of',sum(counts.values()),'incidences')
    print(' '.join(f'{n}={paid[n]}/{counts[n]}' for n in sorted(counts)))

def expected():
    entries={}
    for line in (root/'open1421.txt').read_text().splitlines():
        if line.startswith('#'):continue
        n,d,e,i=map(int,line.split())
        assert (n,d,e) not in entries
        entries[n,d,e]=i
    return entries

if __name__=='__main__':
    assert sys.argv[1:] in ([],['--setup'],['--upper'],['--lower'])
    for guard in ('guard1376.py','guard1421.py'):
        subprocess.run([sys.executable,'-I','-S','-B',root/guard],check=True)
    data=roster(7)
    lower=[r for r in data if r[0]<32]
    upper=[r for r in data if r[0]>=32]
    assert len(upper)==399 and len(lower)==297
    assert [(n,d,e,min(w,n-31))for n,d,e,w in upper]==roster(32)
    assert sum(r[3]for r in lower)==1027
    with TemporaryDirectory() as tmp:
        exe=build(tmp)
        if '--setup' in sys.argv:
            sample=[t for t in data if t[:3] in {(7,2,7),(32,2,31),(32,4,29),(39,38,39)}]
            assert len(sample)==4
            left,v,f=check(exe,sample)
            assert set(left)=={(7,2,7)}
            for tag in ('rank16','leakage'):build(tmp,tag)
            print('PASS setup only, one unresolved and three covered groups',sample)
            sys.exit(0)
        known=expected()
        assert len(known)==259 and all(n<32 for n,d,e in known)
        assert set(k[1:]for k in known if k[0]==31)=={(3,29),(11,21),(16,19)}
        combined={}
        used=[]
        visits=fine=0
        for i in range(40):
            rows=data[i::40]
            if '--upper' in sys.argv:rows=[r for r in rows if r[0]>=32]
            if '--lower' in sys.argv:rows=[r for r in rows if r[0]<32]
            if not rows:continue
            left,v,f=check(exe,rows)
            combined.update(left)
            visits+=v
            fine+=f
            print('batch',i,'unresolved groups',len(left),flush=True)
            used.extend(rows)
        print('visited leaves',visits,'fine',fine)
        if not sys.argv[1:]:assert (len(combined),visits,fine)==(267,10670,8884)
        if '--upper' not in sys.argv:
            for tag,targets in [
                ('rank16',[(30,15,16)]+[(31,16,e) for e in range(17,32,2)]),
                ('leakage',[(n,2,n) for n in (27,29,31)])]:
                rows=[r for r in lower if r[:3] in targets]
                assert len(rows)==len(targets)
                extra,v,f=check(build(tmp,tag),rows)
                print(tag,v,'leaves',f,'fine',extra)
                assert (len(extra),v,f)=={'rank16':(1,275,242),'leakage':(2,146,136)}[tag]
                for key in targets:
                    if key not in extra:combined.pop(key,None)
        assert combined=={r[:3]:known[r[:3]] for r in used if r[:3] in known}
        if not sys.argv[1:]:assert combined==known
        audit(used,combined)
