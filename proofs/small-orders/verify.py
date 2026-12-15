"""Audit the order/chamber join and the compact committed digest.
python3 -I -S -B verify.py --kernel /path/to/compiled/general
python3 -I -S -B verify.py /path/to/driver-record.json
"""
import sys,json,hashlib,subprocess
from pathlib import Path
from math import gcd
assert __debug__
here=Path(__file__).resolve().parent
def sha(data):
    return hashlib.sha256(data).hexdigest()
def pairs(n):
    return [(u,v) for u in range(2,16) for v in range(u+1,n+1)
            if u+v>n and gcd(u,v)==1]
def summarize(n,ch):
    assert [(q["d"],q["e"]) for q in ch]==pairs(n) and len(ch)==71
    assert all(q["n"]==n and q["pending"]==[] and q["paid"]>=8 for q in ch)
    return [n,sum(q["paid"] for q in ch),sha(json.dumps(ch,sort_keys=True).encode())]
def from_file(src):
    d=json.loads(Path(src).read_text())
    assert d['inputs']=={p:sha((here/p).read_bytes()) for p in ('general.cpp','general.py')}
    assert sorted(map(int,d['report']))==list(range(160,255))
    for k,item in d['report'].items():
        assert len(item['banks'])==(16 if int(k)<168 else 18)
        assert all(len(v)==3 and min(v)>0 for v in item['banks'])
    return [summarize(n,d['report'][str(n)]['chambers']) for n in range(160,255)]
def replay(n,exe):
    # Batch independently by whole-order level. Count elementary arcs with
    # multiplicities, requiring exactly one hit on every open 1/2048 interval.
    blocks={p:[] for p in pairs(n)}
    active=[(d,e,i) for d,e in blocks for i in range(8)]
    T=8
    while active:
        assert T<=2048
        cmd=[]
        bins=1+(T>256)
        for d,e,i in active:
            step=5000 if d>=7 else 1000//bins
            cmd.append((n,d,e,i,i+1,T,bins,step,0))
        data=''.join(' '.join(map(str,row))+'\n' for row in cmd)
        rows=subprocess.check_output([exe],input=data,text=True).splitlines()
        assert len(rows)==len(cmd)
        active=[]
        for a,b in zip(cmd,rows):
            v=list(map(int,b.split()))
            assert len(v)==15 and tuple(v[:6])==a[:6] and v[6] in [0,1]
            _,d,e,i,j,_,_,start,last,*_=v
            if v[6]:
                assert (start>n and last==0) or (n//2<start<=n and last==n)
                blocks[d,e].append([i,j,T,bins,a[7]]+v[7:])
            else:
                active.extend([(d,e,2*i),(d,e,2*i+1)])
        T*=2
    ch=[]
    for (d,e),rows in blocks.items():
        coverage=[0]*2048
        for i,j,D,*_ in rows:
            for a in range(i*2048//D,j*2048//D):coverage[a]+=1
        assert min(coverage)==max(coverage)==1
        ch.append(dict(n=n,d=d,e=e,paid=len(rows),pending=[],digest=sha(json.dumps(rows).encode())))
    return summarize(n,ch)
def report(rows):
    return dict(sources={p:sha((here/p).read_bytes()) for p in ('general.cpp','general.py','guard.py','verify.py')},
                orders=len(rows),chambers=71*len(rows),leaves=sum(q[1] for q in rows),rows=rows)
if __name__=='__main__':
    expected=json.loads((here/'receipt.json').read_text())
    subprocess.run([sys.executable,'-I','-S','-B',str(here/'guard.py')],check=True)
    if sys.argv[1]=='--kernel':
        assert len(sys.argv)==3
        rows=[]
        for n in range(160,255):
            row=replay(n,sys.argv[2])
            assert row==expected['rows'][n-160]
            rows.append(row)
            if n%10==0:print('replayed through',n,flush=True)
    else:
        assert len(sys.argv)==2
        rows=from_file(sys.argv[1])
    out=report(rows)
    assert out==expected
    print('PASS',out['orders'],out['chambers'],out['leaves'])
