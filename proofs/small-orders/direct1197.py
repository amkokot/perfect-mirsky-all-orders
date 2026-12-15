"""Recreate the exact order-12 programs in a temporary directory, with SHA pins."""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib,subprocess,sys
assert __debug__
root=Path(__file__).resolve().parent
def sources(d):
    assert d in (3,4)
    code=(root/'first1044.cpp').read_text()
    driver=(root/'first1044.py').read_text()
    proof=(root/'nine1177.py').read_text()
    a=code.index('                if(d==7 && e==8 && floorok(')
    b=code.index('                if(a[13]>=790',a)
    code=(code[:a]+"""                if(d==2 && floorok({1000,970,940,910,880,850,820,770,740,630,630}))return true;
                if(d==3 && floorok({1000,975,950,925,900,850,790,710,710,710}))return true;
                if(d==4 && floorok({1000,977,954,931,908,850,805,750,750}))return true;
                if(d==5 && floorok({1000,975,950,925,900,760,760,760}))return true;
                if(d==6 && floorok({1000,978,956,934,912,890,770}))return true;
"""+code[b:]).replace('if(n==13){','if(n==12){').replace('if(a[13]>=790','if(a[12]>=790')
    driver=driver.replace('[[3, 11], [7, 9], [7, 8], [5, 9], [2, 13]]','[[2,11],[3,10],[4,9]]').replace('check(13,13)','check(12,12)')
    proof=proof.split('    kup=2000\n')[0]+'    kup=2000\n'+"""    a=int(sys.argv[1])
    i=a%5
    L=[
    [1000,970,940,910,880,850,820,770,740,630,630],
    [1000,975,950,925,900,850,790,710,710,710],
    [1000,977,954,931,908,850,805,750,750],
    [1000,975,950,925,900,760,760,760],
    [1000,978,956,934,912,890,770]][i]
    sides=[(11,11,12,11,262),(7,7,12,10,262),(5,5,12,9,262),(7,7,10,8,315),(3,3,12,7,262)][i]
    rows=[(820,694),(800,609)]+[
    [(820,607),(820,490),(840,447)],
    [(800,543),(820,490),(800,459)],
    [(800,543),(800,490),(800,446)],
    [(800,543),(820,490),(780,485)],
    [(820,547),(820,520),(820,496)]][i]
    setup(12,sides,[(j,w,c,ceil(Q(1000*w*w,w*w-c*c) if c*1000>=w*w else Q(1000*(1000000-w*w),(1000-c)**2)))for j,(w,c)in enumerate(rows,7)],negative=-750)
    assert adaptive(L+[0]*(12-len(L)),{},0,790)
"""
    if d==4:
        for x,y in [('970,940,910,880,850,820,770,740,630,630','970,940,910,880,850,820,770,710,610,610'),('977,954,931,908,850,805,750,750','977,954,931,750,750,750,750,750')]:
            code=code.replace(x,y)
            proof=proof.replace(x,y)
        driver=driver.replace('[[2,11],[3,10],[4,9]]','[[2,11],[4,9]]')
        proof=proof.replace('i=a%5','i=[0,2][a]')
    return code,driver,proof
pins={3: ['c7bed05d41600f308adbb5479d010a902422da895336208c7196f996a36da812', 'cc20d79ba6d71e5f12a0efdc6c634eb72c8f805df3979d7a03aed35ffffa427f', '0d2edf65e4e4103b50e7eebda40723566408fd073f42cb04ff3238b52569cee3'], 4: ['74a5514bb07e78b4dfcafbba158d6c76b3c7f7fea29294f998cf669543328928', 'a04e982fd5868072f97a24bdc19a43d50f53025a6472f96324dd9f1d07dd2aad', '7c3b77a3b88de39f939e7017f3c73c22a3e358a2d54cea756ca0acb301215248']}
def replay(d,action):
    assert action in ('pins','angle','price')
    with TemporaryDirectory() as work:
        paths=[Path(work,f) for f in ('angular.cpp','angular.py','profile.py')]
        for p,data,stamp in zip(paths,sources(d),pins[d]):
            p.write_text(data)
            assert hashlib.sha256(p.read_bytes()).hexdigest()==stamp
        print("pins",d,"pass",flush=True)
        if action=='angle':
            subprocess.run([sys.executable,'-I','-B',str(root/'check105.py'),str(paths[1])],check=True)
            subprocess.run([sys.executable,'-I','-S','-B',str(paths[1]),'1',str(6-d)],check=True)
        elif action=='price':
            subprocess.run([sys.executable,'-I','-B',str(paths[2]),'1'],check=True)
if __name__=="__main__":replay(int(sys.argv[1]),sys.argv[2])
