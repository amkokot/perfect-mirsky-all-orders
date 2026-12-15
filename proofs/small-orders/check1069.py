"""Audit order-14 coverage, distinct from repeating any mathematical verification."""
from pathlib import Path
import math,json,hashlib
assert __debug__
root=Path(__file__).resolve().parent
def pin(f):return hashlib.sha256((root/f).read_bytes()).hexdigest()
def pairs(n):
    return {(d,e) for d in range(2,n)for e in range(max(n+1-d,d+1),n+1) if math.gcd(d,e)==1}
def inherited(n):
    return {(d,e)for d,e in pairs(n+1)&pairs(n) if (n+1)%d}
direct=set()
total=0
for name in "fifth889 four910 fourth881 seven930 sixth895 third877 three918 three934 two998".split():
    rows=(root/(name+"-receipts.txt")).read_text().splitlines()
    assert len(rows)==1 and rows[0].startswith("receipt ")
    r=json.loads(rows[0][8:])
    assert r["pin"]==[pin(name+s)for s in (".cpp",".py")]
    assert r["paid"]>0 and not r["residual"]
    n,d,e=r["pair"]
    assert n==14 and (d,e)not in direct
    direct.add((d,e))
    total+=r["paid"]
assert total==3339 and len(pairs(14))==31 and len(inherited(14))==22
assert pairs(14)-inherited(14)==direct
assert len(pairs(13))==28 and len(inherited(13))==19
assert direct&inherited(13)=={(3,13),(4,11),(5,11),(5,12),(5,13)}
expected={912:range(3,9),914:[0,1],954:range(3),978:[0,1,2,3,6,7,10,11,13,14,15],
          1038:[4],1047:[0,2,3,4,5,6],1051:range(3),1062:range(3)}
records=json.loads((root/"records1069.json").read_text())
for name,ids in expected.items():
    code=pin(f"guard{name}.py")
    rows=[v for v in records if v["sha256"]==code]
    assert sorted(v["shard"]for v in rows)==list(ids)
    assert all(v["paid"]and v["exit_code"]==0 and v["output"].startswith("PASS ")for v in rows)
assert len(records)==sum(map(len,expected.values()))==35
print("PASS",len(direct),len(inherited(14)),total,len(records),sum(int(r["output"].split()[-1])for r in records))
