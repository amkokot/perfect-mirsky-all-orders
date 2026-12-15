#include <fstream>
#include <set>
#include <array>
#include <map>
// Exact prefix propagation. Fixed point nonnegative arithmetic. Build with signed overflow checks and assertions enabled.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>
#include <numeric>
using namespace std;
using I=long long;
using W=__int128;
constexpr I F=1000000000000LL, PL=3141592653589LL, PU=PL+1;
struct HugeBound {};
long long skipped_large_quotients=0;
I divq(W a,W b,bool hi=false){
    assert(a>=0 && b>0);
    W x=(a+(hi? b-1:0))/b;
    if(x>=9000000000000000000LL)throw HugeBound{};
    return I(x);
}
I lo(I a,I b){return divq(W(a)*b,F);}
I up(I a,I b){return divq(W(a)*b,F,true);}
I ratio(I a,I b){return divq(W(a)*F,b,true);}
I root(W a){
    I r=sqrt((long double)a);
    while(W(r)*r<a)++r;
    while(r && W(r-1)*(r-1)>=a)--r;
    return r;
}
I downroot(W a){I r=root(a);return r-(W(r)*r>a);}
I sq(I a){return up(a,a);}
// min(old,ceil(a*b/c)) with a single wide quotient. A near-zero positive c
// can make a discarded intermediate ratio enormous when the cut is bisected.
I debit_cap(I old,I a,I b,I c){
    assert(old>=0 && a>=0 && b>=0 && c>0);
    if(W(a)*b>=W(old)*c)return old;
    return divq(W(a)*b,c,true);
}

I pospart(I a){return max(0LL,a);}
constexpr I m=F/1000;
bool block(int n,int d,int e,int ii,int jj,int den){
    assert(7<=n && n<=39 && 2<=d && d<=n && d<e && e<=n && d+e>n && gcd(d,e)==1);
    assert(0<=ii && ii<jj && jj<=den && den<=32768);

    int p=1;while((p*e+1)%d)++p;
    const I M=n/d*d;
    I t0=ii*F/den,t1=divq(W(jj)*F,den,true);
    // Loss <= f_d(t)*t and <= f_e(t)*(1-t).
    I c=2*sq(PU),ce=F-divq(sq(PU),2*e*e,true);
    I f=ratio(divq(W(c)*(d*e*F-M*t0),W(d)*d*e*e*M*F,true),ce);
    I g=ratio(divq(W(c)*((d-1)*F+t1),W(d)*d*e*e*F,true),ce);
    // cos(pi/M) may be smaller than cos(pi/e)
    if(M<e) f=ratio(up(f,ce),F-divq(sq(PU),2*M*M,true));
    I E=min(up(f,t1),up(g,F-t0));
    // Exact polygon deficits via both sine factors and a lower bound for the denominator.
    auto edge=[&](I order,I low,I high){
        I y=lo(PL,low)/order,z=lo(PL,F-high)/order;
        I a=divq(up(PU,max(F-2*low,2*high-F)),order,true);
        auto sinc=[](I w){return F-lo(w,w)/6+divq(sq(sq(w)),120,true);};
        return ratio(up(sinc(y),sinc(z)),F-divq(sq(a),2,true));
    };
    if(n>=28){
        I fm=divq(W(c)*(d*e*F-M*t0),W(d)*d*e*e*M*F,true);
        I ge=divq(W(c)*((d-1)*F+t1),W(d)*d*e*e*F,true);
        f=min(f,up(fm,edge(M,M*t0/(d*e),divq(M*t1,d*e,true))));
        g=min(g,up(ge,edge(e,(F-t1)/d,divq(F-t0,d,true))));
        E=min(up(f,t1),up(g,F-t0));
    }
    if(t0>0) f=min(f,ratio(E,t0));
    if(E<=0||d*E>=F)return false;
    // delta = 2 pi t/e. With r>=1-E, r^-d-1 <= dE/(1-dE).
    I D=divq(W(2)*PU*t1,W(e)*F,true);
    I tau=ratio(ratio(ratio(d*f,F-divq((d+1)*E,2,true)),2*PL/e)+(D+1)/2,F-divq(sq(D),6,true));
    I tau0=tau;
    // Reverse return at k=e-d. Distance in turns is t/e+(1-t)/d.
    I loD=lo(2*PL,t1/e+(F-t1)/d);
    I hiD=up(2*PU,divq(t0,e,true)+divq(F-t0,d,true));
    int k=e-d;
    if(k*E>=F || (n<32 && tau>8*F))return false;
    if(d>=8 && hiD<F)tau=min(tau,ratio(ratio(k*E,F-divq((k+1)*E,2,true))+divq(sq(hiD),2,true),lo(loD,F-divq(sq(hiD),6,true))));
    auto angleup=[&](I t){
        if(t>=500*m)return t;
        return t-lo(lo(lo(t,t),t),F/3-divq(sq(t),5,true));
    };
    int start=divq(PL,angleup(tau),true);
    if(e==d+1)start=max(start,d+1);
    
    
    // Bound the loss by support variation or by the variance of angular gaps.
    I H=F-(d-1)*E-max(divq(n*sq(tau),2*d,true),divq(sq(D),2,true));
    I extra=pospart(n*angleup(tau0)-PL);
    I drop=up(tau0,root(W(PU)*extra));
    I bound=max(up(tau0,D),divq(drop,d,true)+divq(sq(tau0),2,true));
    H=max(H,F-(d-1)*E-bound);
    // Orbit through the second endpoint. Its largest spacing is at most twice arc.
    I arc=up(divq(PU,e,true),F+divq((e-d)*(F-t0),d,true));
    if(arc<F && (e-1)*E<F)H=max(H,lo(F-(e-1)*E,F-divq(sq(arc),2,true)));
    // All coordinates are on the boundary of the actual unit-circumradius hull.
    if(start>n)return true;
    if(H<=0 || H>F)return false;
    I unit=I(d)*e*den,left=I(p)*e*den+ii,right=I(p)*e*den+jj;
    auto cosine_upper=[](I x){return F-lo(x,x)/2+divq(sq(sq(x)),24,true);};
    I l=0,u=1600*m;
    if(cosine_upper(u)>H)return false;
    for(int k=0;k<32;k++){I v=(l+u)/2;if(cosine_upper(v)<=H)u=v;else l=v;}
    I plus=min(u,angleup(tau0)),minus=u;
    // The opposite return: e steps turn backwards through 2*pi*(1-t)/d.
    I D2=divq(W(2)*PU*(F-t0),W(d)*F,true);
    if(D2<=2000*m && e*E<F){
        I tau2=ratio(e*g,F-divq((e+1)*E,2,true));
        tau2=ratio(ratio(tau2,2*PL/d)+(D2+1)/2,F-divq(sq(D2),6,true));
        minus=min(minus,angleup(tau2));
    }
    if(d>=8 && hiD<F)minus=min(minus,angleup(ratio(ratio(k*E,F-divq((k+1)*E,2,true))+divq(sq(hiD),2,true),lo(loD,F-divq(sq(hiD),6,true)))));
    I radius=F-E;
    if(den>=8){
       I pw=F;
       for(int a=1;a<=2*n;a++){
          pw=lo(pw,radius);
          I A=a*left,B=a*right,off=A/unit;
          A-=off*unit;B-=off*unit;
          if(B>unit || 2*A<=unit && 2*B>=unit)continue;
          bool neg=2*A>unit;
          if(neg){I v=unit-B;B=unit-A;A=v;}
          I al=divq(W(2)*PL*A,unit),ah=divq(W(2)*PU*B,unit,true);
          if(!al || ah>=2*F)continue;
          I sn=lo(al,F-divq(sq(ah),6,true));
          if(sn && pw){I beta=ratio(ratio(F,pw)-F+divq(sq(ah),2,true),sn);
              if(neg)minus=min(minus,angleup(beta));else plus=min(plus,angleup(beta));}
       }
    }
    I cutoff=PL/2-plus-minus;
    if(cutoff<=0)return false;
    I H2=lo(H,H),zu=ratio(sq(F+H2),4*H2)-H2/n;
    auto dist=[&](I a){I x=(n*a)%unit;return min(x,unit-x);};
    I nu=divq(W(min(dist(left),dist(right)))*F,unit);
    I dev=divq(up(2*PU,F/2-nu),n,true);
    I budget=min(sq(PU),2*n*n*(E+up(F-E,divq(sq(dev),2,true))));
    auto sinlow=[](I a){I a2=sq(a);return lo(a,F-divq(a2,6,true)+lo(lo(a,a),lo(a,a))/120-divq(up(sq(a2),a2),5040,true));};
    const int bins=24;
    for(int j=0;j<bins;j++){
        I yl=cutoff+(PL-cutoff)*j/bins,yu=cutoff+divq((PU-cutoff)*(j+1),bins,true);
        I s=sinlow(yl/2),sinc=F-divq(sq(yu),24,true);
        I rem=lo(sinc,pospart(PL-yu));
        I price=4*n*lo(H2,lo(s,s))+divq(W(lo(rem,rem))*F,zu);
        if(price<budget)return false;
    }
    return true;
}
long long visits=0;
bool cover(int n,int d,int e,int i=0,int T=1){
    if(block(n,d,e,i,i+1,T)){visits++;return true;}
    if(T>=256)return false;
    return cover(n,d,e,2*i,T*2)&&cover(n,d,e,2*i+1,T*2);
}
int main(){int n,d,e;while(cin>>n>>d>>e){visits=0;bool ok=cover(n,d,e);cout<<n<<" "<<d<<" "<<e<<" "<<ok<<" "<<visits<<'\n';}}
