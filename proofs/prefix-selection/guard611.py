"""Nested rotation and elementary endpoints for the 6,11 verifier."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from guard546 import *
prove(11,2,12,2,[(1,1,195),(1,2,271),(1,5,355),(2,1,252),(5,1,311)])
prove(12,2,13,2,[(1,1,163),(2,1,206),(5,1,245),(1,2,230),(1,5,304)])
prove(12,2,16,3,[(1,1,164),(2,1,205),(5,1,241),(1,2,234),(1,5,316)])
for i in [417,667]:
    T=2*P*(Q(1,6)+Q(i,1024*66))
    assert cosq(T)-ERR>Q(40,100)
    assert Q(985,1000)*(-cosq(2*T)-ERR)>Q(54,100)
    for k,j in [(11,2),(12,2),(13,2),(16,3)]:
        assert abs(k*T-2*P*j)+ERR<2
assert cosq(P/11)-ERR>Q(9879,10000)*(cosq(P/11-Q(445,10000))+ERR)
print("PASS step")
