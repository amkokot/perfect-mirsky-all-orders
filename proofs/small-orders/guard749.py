"""High last radius for the trial at order 15. Run with assertions."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from price81 import guard,Q
assert __debug__
guard(15,1,[1000,983,966,949,932,820,820,820,820],720,'.715','.825',Q(684,1024),Q(300,1024),Q(3,8),Q(-15,72),0)
print("PASS")
