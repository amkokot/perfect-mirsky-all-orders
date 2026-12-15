from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
assert __debug__
from price81 import *
L=[1000,985,975,960,949,940,925,915,905,890,750,750,750]
guard(16,10,L,720,'.80','.86',Q(463,1024),Q(559,1024),Q(1,6),Q(1,3),400)
guard(15,10,L,720,'.13','.18',Q(463,1024),Q(559,1024),Q(-1,2),Q(15,48),400)
