"""Generate chord witnesses, audit them exactly, then replay each sector separately."""
import argparse
import hashlib
import importlib.util
import os
from math import gcd
from pathlib import Path
import subprocess
import tempfile

assert __debug__
ROOT = Path(__file__).resolve().parent
DIGESTS = (
    ('358043d08f5e65ecf6dee2dd5cffed0423ce390b67e03331a0542f1018c80f45',
     '52beffb9a8a69e83f971fd3b0e82f530f5de41d58e87c459b694b0e55e80fd2b'),
    ('74f78077d0d4928a6e9f1b6ac1baab64156a473dfdf01657de5052322e57373d',
     '960714dc43404817ecb7447e5e6fe66009e917a8a9b1d46a7fd3395cef76e59c'),
)
ORDINARY = '''                 if(h>=20 && R>=17*F && !balance && propose(h,R,V,Z,false,0,false,true))return true;
                 if(h==n ? w<26*v : w<16*v8)return false;
                 return propose(h,R,V,Z,h==n,nu,balance);'''
EXPANDED = '''                 if(h>=20 && R>=17*F && propose(h,R,V,Z,false,0,false,true))return true;
                 if(w>=16*v8 && propose(h,R,V,Z,false,0,false))return true;
                 if(h==n && w>=26*v && propose(h,R,V,Z,true,0,false))return true;
                 if(!balance)return false;
                 return (w>=16*v8 && propose(h,R,V,Z,false,nu,true)) ||
                        (h==n && w>=26*v && propose(h,R,V,Z,true,nu,true));'''


def sources(level):
    proof = (ROOT/'one1451.cpp').read_text()
    proposals = (ROOT/'one1451-proposals.inc').read_text()
    if level:
        assert proof.count(ORDINARY)==1
        proof = proof.replace(ORDINARY,EXPANDED)
        for old,new in (('divq(vv,5*m,true)*5','divq(vv,m,true)'),
                        ('divq(zz,2*m,true)*2','divq(zz,m,true)'),
                        ('nu/(2*m)*2','nu/m'),('bal?740:1000','bal?720:1000'),
                        ('sk+=10','sk+=5'),('y=30;y<=165;y+=2','y=20;y<=170;y++')):
            assert proposals.count(old)==1
            proposals = proposals.replace(old,new)
    start, stop = proof.index('struct Box'), proof.index('I stochastic_deficit')
    seek = proof[:start]+proposals+proof[stop:]
    result = proof, seek
    assert tuple(hashlib.sha256(s.encode()).hexdigest() for s in result)==DIGESTS[level]
    return result


def roster():
    groups = {}
    for n in range(29,40):
        for d in range(2,n):
            for e in range(max(d+1,n+1-d),n+1):
                if gcd(d,e)==1:
                    groups.setdefault((d,e,n//d),[]).append(n)
    result = []
    for (d,e,multiple), orders in groups.items():
        assert orders==list(range(orders[0],orders[-1]+1))
        assert multiple*d<=orders[0]
        result.append((orders[-1],d,e))
    assert len(result)==459 and sum(map(len,groups.values()))==1999
    return sorted(result)


def reduce_rows(rows):
    groups = {}
    for row in sorted(set(rows),key=lambda a:(a[1],-a[2],-a[3],a[5],a)):
        h,r,v,z,full,turn,scale,y = row
        keep = groups.setdefault((h,full,scale<1000),[])
        if any(a[1]<=r and a[2]>=v and a[3]>=z and a[5]<=turn for a in keep):
            continue
        keep.append(row)
    return sorted(row for group in groups.values() for row in group)


def build(tmp,level):
    result = []
    for name,src in zip(('proof','seek'),sources(level)):
        exe = tmp/f'{name}-{level}'
        subprocess.run(['g++','-std=c++17','-O3','-UNDEBUG','-fsanitize=undefined',
                        '-fno-sanitize-recover=all','-x','c++','-','-o',exe],input=src,text=True,check=True)
        result.append(exe)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choose = parser.add_mutually_exclusive_group()
    choose.add_argument('--one',nargs=3,type=int,metavar=('N','D','E'))
    choose.add_argument('--shard',nargs=2,type=int,metavar=('INDEX','COUNT'))
    choose.add_argument('--setup',action='store_true')
    args = parser.parse_args()
    cases = roster()
    if args.one:
        case = tuple(args.one)
        assert case in cases
        cases = [case]
    if args.shard:
        index,count = args.shard
        assert 0<=index<count<=len(cases)
        cases = cases[index::count]
    sources(0)
    sources(1)
    if args.setup:
        print('459 sectors, 1999 incidences, four source hashes verified.')
        return
    spec = importlib.util.spec_from_file_location('rational',ROOT/'upper1445-replay.py')
    rational = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rational)
    env = dict(os.environ)
    env.pop('PM_READ_CERT',None)
    audited = set()
    with tempfile.TemporaryDirectory() as name:
        tmp = Path(name)
        cert = tmp/'rows.txt'
        binaries = {}
        for case in cases:
            query = '%d %d %d\n'%case
            for level in (0,1):
                if level not in binaries:
                    binaries[level] = build(tmp,level)
                proof,seek = binaries[level]
                text = subprocess.check_output([seek],input=query,text=True,env=env)
                rows = reduce_rows(tuple(map(int,line[4:].split())) for line in text.splitlines() if line.startswith('ROW '))
                fresh = set(rows)-audited
                rational.audit_boxes(fresh)
                audited.update(fresh)
                cert.write_text(''.join(' '.join(map(str,row))+'\n' for row in rows))
                replay = subprocess.check_output([proof],input=query,text=True,env=dict(env,PM_READ_CERT=str(cert)))
                if len(replay.splitlines())==1 and replay.startswith('TOTAL 1 1 '):
                    print(*case,level,*replay.split()[3:],flush=True)
                    break
            else:
                raise RuntimeError(f'Sector {case} remains uncertified on this run.')
    print('Certified groups:',len(cases))


if __name__=='__main__':
    main()
