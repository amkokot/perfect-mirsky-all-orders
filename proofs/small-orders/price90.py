from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from price81 import proof,guard,Q
K=[1000,991,983,973,965,957,948,940,932,923,915,908,898,820,820]
proof(11,K,1000,{11:[1400,753,119,236,1984,1850,0,0,0,0,0],4:[16000,0,0,0]})
for n,z,p,q in [(18,730,'.125','.17'),(19,720,'.79','.85'),(20,720,'.46','.52')]:
 guard(n,12 if n<20 else 13,K,z,p,q,'.41','.50',Q(2*n,3)-Q(25 if n<20 else 27,2),Q(n,57),300 if n==18 else 310)
