"""Small fixed-price certificate for the order-13 (3,11) radius floor."""
import json,hashlib
from pathlib import Path
import flat1094 as f
assert __debug__
root=Path(__file__).parent
records=json.loads((root/'flat1091.json').read_text())
assert len(records)==4
for i,(L,U,h,y) in enumerate(records):
    assert L==[1000]+[910]*4+[827]*4+[710]*2+[235,[0,120,185,235][i]]
    assert U==[1000]*10+[760,285,[120,185,235,285][i]]
    assert h==9
    L[-2]=285;U[-3]=738;U[-2]=292
    if i==3:U[-1]=292
    if i==0:y=[-145958]*8+[-159503,-194323,-218717,-553735,-144746,998805,981260,124066,28582,22375,0]
    print(i,*f.check(L,U,h,y))
