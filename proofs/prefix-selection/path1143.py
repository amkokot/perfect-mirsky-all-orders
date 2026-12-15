"""Broken path certificates. Run with assertions enabled."""
import gate1121 as g
from gate1121 import P,Q,E,cos,sin,F,up,linprog,np
from math import isqrt
assert __debug__
C=Q(900968867,F)
S=Q(433883739,F)
H=Q('.795')
T=10**6
q=Q('.926')
cert={(m,j):row for m,j,row in [
[1,2,[550000,1450000,550000,1450000,1450000,1450000,1450000,-59161,220000,-69657,-36139,75717,13580,-45093]],
[1,3,[797149,970327,1450000,833687,862113,1166993,1450000,-83382,81340,45545,-13688,94574,38383,-21198]],
[1,4,[1450000,550000,1450000,1450000,550000,1077776,1273762,-168590,43461,65335,-6360,-41182,220000,158250]],
[1,6,[1450000,993580,1450000,645071,1450000,1450000,1450000,-141391,220000,-64872,-74680,84435,76242,20600]],
[2,3,[1413426,1027383,1450000,1343422,1394331,550000,1450000,-131215,11357,121660,-21914,-74045,122834,107199]],
[2,4,[1450000,600466,550000,1450000,761182,550000,1038772,-106150,-34734,39251,51692,-27784,16131,171267]],
[3,4,[1450000,753010,1028711,1450000,550000,550000,1029914,-72387,-54567,31110,86913,220000,220000,220000]],
[3,5,[1450000,1450000,792774,550000,1421653,550000,550000,50647,-38791,-81234,41833,69077,220000,220000]],
[4,5,[1148712,1450000,1180097,930079,1450000,1080302,1197832,73348,-2387,-35719,-30736,121138,-7206,-50072]],
[4,6,[1048469,1243382,1450000,782817,1008695,1450000,870023,41072,57382,-23437,-73673,80080,47248,-18501]],
[5,3,[935513,1450000,1450000,1450000,1393339,550000,1450000,-129009,78516,86739,120905,-220000,220000,17409]],
[5,6,[550000,709487,1450000,1358994,756699,1450000,550000,-53500,85909,108792,-163906,39721,93342,13898]]
]}
def line(c,b):
    v=[0]*28
    for i,x in c.items():
        a=round(x*F)
        b+=abs(x-Q(a,F))
        v[i]=a
    return v,up(b*F)
def system(l,u):
    data=[(r+[0]*7,b) for r,b in g.lines()]
    for i in range(7):
        a,b=Q(l[i+7],1000),Q(u[i+7],1000)
        assert a<0<b
        data.append(line({i+14:1,i+7:-(b-q*a)/(b-a)},-a*b*(1-q)/(b-a)))
        data.append(line({i+14:-1,i+7:(q*b-a)/(b-a)},-a*b*(1-q)/(b-a)))
        data.append(line({i:1,i+7:-(a+b)/2,i+21:-1},-1-a*b/2))
        data.append(line({i:-1,i+21:1},1+Q('.07')**2/2))
    return data
def verify(data,l,u,tests):
    M,b=zip(*data)
    a=np.asarray(M)/F;d=np.asarray(b)/F
    bounds=list(zip(np.array(l)/1000,np.array(u)/1000))
    if not tests:
        a=np.c_[a,-np.ones(len(a))]
        bounds+=[(None,None)]
    for row,rhs in tests or [([0]*28,0)]:
        cost=np.asarray(row)/F if tests else np.r_[np.zeros(28),1.]
        res=linprog(cost,A_ub=a,b_ub=d,bounds=bounds,method="highs-ds",options={"threads":1})
        assert res.success
        z=[v*F for v in row];r=F*rhs
        for t,y,p in zip(M,b,-res.ineqlin.marginals):
            w=max(0,round(float(p)*F))
            if w:
                for k,v in enumerate(t):z[k]+=w*v
                r+=w*y
        assert sum(v*(h if v<0 else m)for m,h,v in zip(l,u,z))>1000*r,(res.fun,rhs/F)
def following(l,k):
    return (l+k+1)%7
def audit_paths():
    from itertools import product
    count=0
    for v in product("LRX",repeat=7):
        a=[(i+(s=="R"))%7 for i,s in enumerate(v)if s!="X"]
        if len(set(a))!=len(a):continue
        count+=1
        if "X" not in v:
            assert len(set(v))==1
            continue
        paid=[]
        for i,s in enumerate(v):
            if s!="X":continue
            for k in range(6):
                j=following(i,k)
                if v[j]!="L":break
                paid.append(j)
        assert sorted(paid)==[i for i,s in enumerate(v)if s=="L"]
    print("path audit",count)
def checks(row):
    x=[Q(t,T)for t in row]
    assert all(Q('.55')<=a<=Q('1.45')for a in x[:7])
    assert all(abs(a)<=Q('.22')for a in x[7:])
    def score(l,j,a,b):
        # q_l dot (a+i b) (A_j+i B_j)
        v=[Q(0)]*28
        v[21+j]=x[l]*a+x[l+7]*b
        v[14+j]=x[l+7]*a-x[l]*b
        return np.array(v,dtype=object)
    L=[score(i,i,C,-S)for i in range(7)]
    R=[score(i,(i+1)%7,C,S)for i in range(7)]
    err=Q(100,F)
    for t in (Q('.382'),Q('.417')):
        target=sum(score(i,(i-3)%7,C,t)for i in range(7))
        for ref in (L,R):
            yield line(dict(enumerate(target-sum(ref))),err)
    for l in range(7):
        v=R[l].copy()
        h=H*Q(isqrt(row[l]**2+row[l+7]**2)+1,T)
        for k in range(7):
            yield line(dict(enumerate(v)),h+err)
            i=following(l,k)
            v+=R[i]-L[i]
def tan(x):return sin(x)/cos(x)
def main():
    audit_paths()
    assert abs(C-cos(P/7))+E<1/Q(F) and abs(S-sin(P/7))+E<1/Q(F)
    t=Q('.4494')
    a=tan(Q('.402'));b=tan(Q('.43'));z=Q('.981')**-2
    assert ((z-1)/a+(z+1)*a)/2+100*E<tan(t)
    assert (tan(P/7)**2/b+b)/2+100*E<tan(t)
    assert Q('.981')*sin(Q('.402'))-E>Q('.382') and sin(Q('.43'))+E<Q('.417')
    g.eta=t
    g.lines.cache_clear()
    assert sum(g.test(mx,j,H)for mx in range(7)for j in range(7))>0
    g.eta=Q('.451252')
    g.lines.cache_clear()
    upper=[89,66,57,64,66,59,61]
    lower=[-22,-77,-89,-89,-55,-85,-84]
    l=[0]+[-70]*6+[-180]*14+[910]*7
    u=[0]*7+[180]*14+[1000]*7
    verify(system(l,u),l,u,[line({i+7:k},Q(k*B[i],1000))for B,k in [(upper,-1),(lower,1)]for i in range(7)])
    assert cos(Q('.089'))*Q('.932')-E>Q('.922')
    for m in range(7):
        l=[-70]*7+lower[-m:]+lower[:-m]+[-89]*7+[922]*7
        u=[0]*7+upper[-m:]+upper[:-m]+[89]*7+[1000]*7
        l[m]=0
        data=system(l,u)
        for j in range(7):
            v={21+j:C,14+j:-S if j else S}
            for k in range(1,j):v[k+14]=-2*S
            tests=list(checks(cert[m,j]))if (m,j)in cert else []
            verify(data+[line(v,H+Q(20,F))],l,u,tests)
    print("PASS",len(cert),49-len(cert),53*len(cert))
if __name__=="__main__":main()
