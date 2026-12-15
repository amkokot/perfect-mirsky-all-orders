from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from price81 import *
L=[1000,990,982,974,962,955,948,940,928,920,910,820,820]
guard(16,12,L,740,'.08','.15','.38','.6',Q(-1,2),Q(4,17),350)
guard(17,12,L,740,'.83','.91','.36','.6',Q(1,4),Q(1,4),340)
