"""Count graph types with two distinct nonsplit predecessors of the merge."""
from pathlib import Path
import runpy,sys,contextlib,io
assert __debug__
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from fan1217 import endpoints,ancestors,patterns
with contextlib.redirect_stdout(io.StringIO()):
    tasks=runpy.run_path(str(root/'map1215.py'))['packet']
small=conflicts=0
for n,d,e in tasks:
    for p,q in ancestors(n,*endpoints(d,e)):
        count=0
        for t,g,r,A,B in patterns(n,p,q):
            if t==max(len(A),len(B)):
                small+=1;count+=1
                continue
            shared=set(A)&set(B)
            left={(x,y)for x,y in zip(A,A[1:]+A[:1]) if x not in shared and y in shared}
            right={(x,y)for x,y in zip(B,B[1:]+B[:1]) if x not in shared and y in shared}
            (i,m),=left
            (j,l),=right
            assert m==l and i!=j and i!=0 and j!=0
            conflicts+=1
        assert count==1
assert (small,conflicts)==(53,95)
print("PASS",len(tasks),small,conflicts)
