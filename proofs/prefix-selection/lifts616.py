import math,sys,hashlib,subprocess,tempfile
from pathlib import Path
assert __debug__
rows='147\n9 1 780 782\n9 1 800 653\n9 1 820 547\n9 1 840 543\n9 2 780 644\n9 2 800 543\n9 3 780 613\n9 3 800 543\n9 4 820 607\n9 4 840 543\n10 1 780 737\n10 1 800 619\n10 1 820 520\n10 1 840 490\n10 2 780 567\n10 2 800 490\n10 3 800 492\n10 3 820 490\n10 4 800 519\n10 4 820 490\n11 1 780 700\n11 1 800 589\n11 1 820 496\n11 1 840 446\n11 2 800 446\n11 3 800 459\n11 3 820 446\n11 4 780 485\n11 4 800 446\n11 5 820 552\n11 5 840 447\n11 5 865 446\n12 1 780 678\n12 1 800 572\n12 1 820 481\n12 1 840 409\n12 2 800 416\n12 2 820 409\n12 3 800 409\n12 4 800 409\n12 5 800 456\n12 5 820 409\n13 1 780 655\n13 1 800 552\n13 1 820 465\n13 1 840 390\n13 1 865 378\n13 2 800 395\n13 2 820 378\n13 3 800 378\n13 4 820 378\n13 5 800 378\n13 6 820 517\n13 6 840 418\n13 6 865 378\n14 1 780 640\n14 1 800 541\n14 1 820 456\n14 1 840 382\n14 1 865 352\n14 2 800 384\n14 2 820 352\n14 3 820 352\n14 4 820 352\n14 5 800 352\n14 6 800 418\n14 6 820 352\n15 1 780 627\n15 1 800 530\n15 1 820 447\n15 1 840 374\n15 1 865 328\n15 2 800 371\n15 2 820 328\n15 3 800 328\n15 4 800 328\n15 5 800 328\n15 6 800 328\n15 7 820 498\n15 7 840 402\n15 7 865 328\n16 1 780 619\n16 1 800 523\n16 1 820 441\n16 1 840 370\n16 1 865 308\n16 2 800 363\n16 2 820 308\n16 3 800 309\n16 3 820 308\n16 4 800 308\n16 5 820 308\n16 6 800 308\n16 7 800 391\n16 7 820 323\n16 7 840 308\n17 1 780 609\n17 1 800 515\n17 1 820 434\n17 1 840 364\n17 1 865 290\n17 2 800 353\n17 2 820 299\n17 2 840 290\n17 3 820 290\n17 4 820 290\n17 5 820 290\n17 6 800 290\n17 7 800 290\n17 8 840 390\n17 8 865 295\n17 8 890 290\n18 1 780 603\n18 1 800 510\n18 1 820 430\n18 1 840 361\n18 1 865 285\n18 1 890 274\n18 2 800 347\n18 2 820 293\n18 2 840 274\n18 3 820 274\n18 4 820 274\n18 5 820 274\n18 6 820 274\n18 7 820 274\n18 8 820 306\n18 8 840 274\n19 1 800 505\n19 1 820 426\n19 1 840 357\n19 1 865 282\n19 1 890 260\n19 2 800 340\n19 2 820 288\n19 2 840 260\n19 3 820 260\n19 4 820 260\n19 5 820 260\n19 6 820 263\n19 6 840 260\n19 7 820 260\n19 8 800 271\n19 8 820 260\n19 9 840 383\n19 9 865 289\n19 9 890 260\n'
def run(part,cases,rows,exe=None,last=8,detail=0):
    head=rows
    todo=[(*c,i) for c in cases for i in range(417+part,667,20)]
    digest=hashlib.sha256()
    paid=0
    for level in range(10,last+1):
        T=2**level
        inputs=[]
        for n,d,e,i in todo:
            bins,step=1,0
            if level>=3 and d<=15 or level>=6:
                step=2000 if d<=6 else 5000
                if level>=8 and d<=6:step=1000
                if level>=10:bins,step=2,500 if d<=6 else 5000
                if level>=11:bins=3
                if level>=12:bins=4
            inputs.append((n,d,e,i,i+1,T,bins,step,0))
        data=head+''.join(' '.join(map(str,row))+'\n' for row in inputs)
        lines=subprocess.check_output([exe],input=data,text=True).splitlines()
        assert len(lines)==len(todo)
        todo=[];bad=[]
        for w,line in zip(inputs,lines):
            v=list(map(int,line.split()))
            assert len(v)==15 and v[:6]==list(w[:6]) and v[6] in (0,1)
            n,d,e,i=w[:4]
            if v[6]:
                assert v[7]>n and v[8]==0 or 9<=v[7]<=n and v[8]==n
                paid+=1
                digest.update((line+'\n').encode())
            else:
                bad.append(v)
                todo.extend([(n,d,e,2*i),(n,d,e,2*i+1)])
        if T>=256 and bad:print('step',T,len(lines),len(bad),[r[3] for r in bad[:8]],flush=True)
        if not todo:break
        if len(todo)>50000 or (len(todo)>2500 and level>=6):break
    print(len(cases),paid,len(bad),len(set(tuple(t[:3]) for t in bad)),digest.hexdigest()[:12],flush=True)
    return bad,paid,digest.hexdigest()
def chambers(first,last,d0=2,d1=150):
    groups={}
    for n in range(first,last+1):
        for d in range(d0,min(n,d1)):
            for e in range(max(n+1-d,d+1),n+1):
                if math.gcd(d,e)==1:groups[d,e,n//d if d>=16 else n]=n
    return [(n,d,e) for (d,e,_),n in groups.items()]
def check(lo,hi):
    with tempfile.TemporaryDirectory() as tmp:
        exe=str(Path(tmp)/'proof')
        src=Path(__file__).with_suffix('.cpp')
        for f in [src,Path(__file__)]:print(f.name,hashlib.sha256(f.read_bytes()).hexdigest(),flush=True)
        subprocess.run(['g++','-std=c++17','-Wall','-O2','-fsanitize=undefined','-fno-sanitize-recover=all',str(src),'-o',exe],check=True)
        allpairs=chambers(lo,hi)
        import json
        total=sum(math.gcd(a,b)==1 for b in range(2,lo+1) for a in range(1,b))
        assert len(allpairs)+1==(total+1)//2
        old=chambers(lo+1,lo+1)
        reused=[(lo,d,e) for _,d,e in old if e<=lo and (lo+1)//d==lo//d]
        assert set(reused)<=set(allpairs)
        allpairs=sorted(set(allpairs)-set(reused))
        assert all(d+e==lo+1 or (lo+1)%d==0 for _,d,e in allpairs)
        assert len(allpairs)==lo-1-sum(math.gcd(lo+1,d)==1 for d in range(1,lo+1))//2
        print('frontier',len(allpairs),'inherited',len(reused),flush=True)
        assert all((lo,d,e) in allpairs for d,e in [[6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11]])
        allpairs=[(lo,d,e) for d,e in [[6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11], [6, 11]]]
        print('requested',len(allpairs),flush=True)
        stamps=[hashlib.sha256(f.read_bytes()).hexdigest() for f in (src,Path(__file__))]
        def joined(records):
            assert len(records)==len(allpairs)
            assert all(r["pin"]==stamps for r in records)
            assert sorted(tuple(r["pair"]) for r in records)==sorted(allpairs)
            assert all(r["paid"]>0 and not r["residual"] for r in records)
            summary=json.dumps(sorted(records,key=lambda r:r["pair"]),sort_keys=True)
            print('part-pass',lo,len(records),sum(r["paid"] for r in records),hashlib.sha256(summary.encode()).hexdigest(),flush=True)
        args=sys.argv[1:]
        if args and args[0]=='join':
            assert len(set(args[1:]))==len(args)-1
            joined([json.loads(l[8:]) for name in args[1:] for l in Path(name).read_text().splitlines() if l.startswith('receipt ')])
            return
        assert len(args) in (0,2)
        shard,count=map(int,args or [0,1])
        assert 0<=shard<count==20
        todo=allpairs[shard::count]
        records=[]
        for pair in todo:
            print("pair",*pair,flush=True)
            b,paid,digest=run(shard,[pair],rows,exe,last=10)
            res=[v[3:6] for v in b]
            r=dict(part=shard,pair=pair,pin=stamps,paid=paid,digest=digest,residual=res)
            records.append(r)
            print("receipt "+json.dumps(r,separators=(',',':')),flush=True)
        if count==1:joined(records)
        else:
            assert all(not r["residual"] for r in records)
            print("subset",shard,count,len(records),flush=True)
if __name__=='__main__':check(16,16)
