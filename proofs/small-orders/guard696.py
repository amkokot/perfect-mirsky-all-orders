"""Height-eight floors for n=15. Run with assertions."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import joint101
from price81 import guard,Q
assert __debug__
for r in (1,2,3):
    assert joint101.test(8,r,Q(82,100))<=609
for e,r,cap in [(11,6,508),(13,4,441),(15,1,0)]:
    guard(e,r,[1000-12*j for j in range(8)],800,'.88','.95',Q(200,1024),Q(512,1024),Q(3,8),Q(1,8),cap)
print("PASS")
