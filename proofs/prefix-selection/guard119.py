from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from price81 import *
guard(18,8,[1000,992,986,980,973,967,960,955,949,890,890,870,855,840,810,795,760,750],750,'.08','.14','.48','.7',Q(-1,2),Q(2,11),305)
