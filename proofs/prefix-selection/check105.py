"""Audit one or more table-driven interval programs without executing them."""
from pathlib import Path
import ast,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import joint101 as m
assert __debug__
def verify(file):
    expr=ast.parse(Path(file).read_text())
    lines=[x.value for x in expr.body if isinstance(x,ast.Assign) and len(x.targets)==1 and getattr(x.targets[0],'id',None)=='rows']
    assert len(lines)==1
    data=ast.literal_eval(lines[0]).splitlines()
    assert len(data)==int(data[0])+1
    for line in data[1:]:
        h,r,z,w=map(int,line.split())
        assert 9<=h<=20 and 1<=r<=(h-1)//2 and 740<=z<=1000 and w>=1
        g=m.test(h,r,m.Q(z,1000))
        assert g and g<=w
    print(file,'verified',len(data)-1)
if __name__=="__main__":
    m.uniform()
    for arg in sys.argv[1:]:verify(arg)
