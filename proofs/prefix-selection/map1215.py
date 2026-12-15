"""Bookkeeping for the next direct tasks, with local sector overrides."""
from math import gcd
assert __debug__
def pairs(n):
    return {(d,e)for d in range(2,n)for e in range(d+1,n+1) if d+e>n and gcd(d,e)==1}
def top(n,d,e):
    return min(d+e,(n//d+1)*d)-1
def key(n,v):return top(n,*v),*v
# Direct packets still wanted at the indicated largest order.
# (6,7) at 11 is kept, even though a smaller-order proof exists.
packet={key(n,v) for n in range(9,14) for v in pairs(n)if key(n,v)[0]==n}
packet-={(13,7,e)for e in range(10,14)}
packet.remove((9,5,9))
packet-={(12,3,10),(12,4,9)}
packet-={(13, 7, 8),(12, 6, 7)}
assert len(packet)==23
# Lower-only checks. None settles its whole packet.
lower={(10,5,8),(10,7,8),(11,7,8),(12,7,8),(12,7,9),(11,7,9),(11,5,9),(12,3,11),(9,7,9),(10,7,9),(10,5,9)}
prior={(9,6,7),(9,7,8),(10,6,7)}
open_pairs=set()
for n in range(13,8,-1):
    tasks={v for v in pairs(n)if key(n,v)in packet and (n,*v)not in lower|prior}
    open_pairs.update(key(n,v)for v in tasks)
    print(n,len(pairs(n))-len(tasks),len(pairs(n)),sorted(tasks))
assert packet==open_pairs
for n in range(13,8,-1):
    print("top",n,sorted((d,e)for m,d,e in packet if m==n))
