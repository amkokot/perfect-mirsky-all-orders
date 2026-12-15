"""High last radius for the trial at order 15. Run with assertions."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from price81 import guard,Q
assert __debug__
guard(14,6,[1000,986,972,958,944,930,916,830,830],750,'.09','.18',Q(460,1024),Q(790,1024),Q(-1,2),Q(2,9),415)
print('PASS')
