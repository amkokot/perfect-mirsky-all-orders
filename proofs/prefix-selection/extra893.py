from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from joint861 import Q,test
assert __debug__
price=test(10,4,Q(79,100))
assert price and price<=490
print('PASS',10,4,790,price)
