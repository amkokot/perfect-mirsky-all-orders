"""Order 12 in (3,11) with just the immediate twelfth floor."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import small1157 as g
g.kup=2000
rows=[(800,609),(800,543),(800,490),(800,459)]
g.setup(12,(7,9,11,12,286),[(i,w,c,(1000*(1000000-w*w)+(1000-c)**2-1)//(1000-c)**2)for i,(w,c)in enumerate(rows,8)],negative=-750)
assert g.adaptive([1000,977,955,932,911,890,870,850,827,710,710,235],{11:475},0,790)
