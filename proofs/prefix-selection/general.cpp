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
I divq(W a,W b,bool hi=false){
    assert(a>=0 && b>0);
    W x=(a+(hi? b-1:0))/b;
    assert(x<9000000000000000000LL);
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
I pospart(I a){return max(0LL,a);}
struct Bank{int h,r,z,v;};
const Bank banks[]={{120,810,1030,1100},{130,730,1050,1120},{140,680,1060,1130},{145,640,1060,1130},{150,610,1060,1130},{155,590,1060,1130},{157,580,1060,1130},{158,570,1055,1120},{168,560,1060,1130}};
constexpr I m=F/1000;
struct Result{int start=0,last=0,phys=0;I z=0,H=0,Z=0,V=0,E=0;bool ok=false;};
Result block(int n,int d,int e,int ii,int jj,int den,int bins,int step,int trace){
    assert(160<=n && n<=254 && 2<=d && d<=15 && d<e && e<=n && d+e>n && gcd(d,e)==1);
    assert(0<=ii && ii<jj && jj<=den && den<=1048576);
    assert(1<=bins && bins<=16 && step>=100 && step<=5000);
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
    if(t0>0) f=min(f,ratio(E,t0));
    assert(E>0 && d*E<F);
    // delta = 2 pi t/e. With r>=1-E, r^-d-1 <= dE/(1-dE).
    I D=divq(W(2)*PU*t1,W(e)*F,true), D0=lo(2*PL,t0)/e;
    I sn=lo(D0,F-divq(sq(D),6,true));
    I tau=ratio(ratio(ratio(d*f,F-d*E),2*PL/e)+(D+1)/2,F-divq(sq(D),6,true));
    I H=F-e*f-3*d*E-divq(sq(D),8,true);
    H=max(H,F-(2*d-2)*E-max(divq(n*sq(tau),2*d,true),divq(sq(D),2,true)));
    int start=divq(PL,tau,true);
    Result res;res.start=start;res.H=H;res.E=E;
    if(start>n){res.ok=true;return res;}
    if(2*start<=n || H<950*m)return res;
    bool inputs=100*start>=56*n && H>=970*m && 2*n*n*E<=5800*m && 2*n*n*d*E<80*F;
    // d|1-z|>=2r*pi(1-1/e)(1-pi²/(6d²)), d|1-z²|>=4r²(1-2/e)
    I chord=lo(lo(2*PL,F-ratio(1,e)),lo(F-E,F-divq(sq(PU),6*d*d,true)));
    inputs=inputs && 2*n*n*d*E<=13*chord && 4*lo(lo(F-E,F-E),F-ratio(2,e))>3800*m;
    if(d==2){
        I zz=lo(lo(F-2*E,2*PL/e),F-divq(sq(D),6,true));
        inputs=100*start>=75*n && H>=960*m && 2*n*n*E<=7700*m &&
               zz>=up(315*m*n,2*f) && 2*n*n*E<=4*(F+lo(F-E,F-divq(sq(D),8,true)));
    }
    int N=n*bins+1,K=d>=9?1:40000/step+1;
    vector<I> hist(start,H),best(N,0);
    vector<vector<I>> series;
    for(int h=start;h<=n;h++){
        I z=hist.back();res.last=h;res.z=z;
        if(z<400*m)return res;
        I L=h*F,Q=L,T=h*h*F,L2=L,Q2=L,Z=F;
        for(auto it=hist.rbegin();it!=hist.rend();++it){
            I b=*it,b2=lo(b,b);
            L-=F-b;Q+=ratio(F,b)-F;T=max(T,up(L,Q));
            L2-=F-b2;Q2+=ratio(F,b2)-F;Z=max(Z,divq(W(L2)*Q2,W(h)*h*F,true));
        }
        I V=ratio(h*F,L2);
        res.V=V;res.Z=Z;
        I A=ratio(up(E,T),2*lo(PL,PL));
        I unit=I(d)*e*den;
        auto dist=[&](I j){I x=(h*(p*I(e)*den+j))%unit;return min(x,unit-x);};
        I nu=divq(W(min(dist(ii),dist(jj)))*F,unit);
        // sinc^2(angle/2)>=1-angle²/12, |angle|<=asin(pi/(h z))
        I a2=sq(ratio(PU,h*z));
        assert(a2<F && sq(PU)<2*h*z);
        I sig=F-divq(ratio(a2,F-a2),12,true);
        I cap=F;
        bool signedok=false;
        if(nu>0){
            I x=F/2-nu;
            if(lo(sig,lo(nu+x,nu+x))>A+sq(x)){
                signedok=true;
                I bottom=0;
                while(x>bottom+1){
                    I y=(x+bottom)/2;
                    if(lo(sig,lo(nu+y,nu+y))>A+sq(y))x=y;
                    else bottom=y;
                }
                cap=E*h+divq(up(c,sq(x)),h,true);
            }
        }
        int bank=0;
        if(inputs)for(auto b:banks)if(h>=b.h && z>=b.r*m && Z<=b.z*m && V<=b.v*m){bank=b.h;break;}
        if(!signedok && !bank)return res;
        if(!signedok)++res.phys;
        if(h==n){res.ok=true;return res;}
        if(bank){
            I gap=divq(11*F+15*(Z-F),h,true);
            assert(lo(z,z)>gap);
            cap=min(cap,z-downroot(W(z)*z-W(gap)*F));
        }
        // Last short tail. All tail labels at least z-cap if tail length one;
        // otherwise one cycle containing h+1 uses kinetic energy.
        if(n-h<d && cap<z){
            I dist=F/d-divq((d-1)*t1,d*e,true);
            I mincost=lo(lo(16*dist/(n-h),dist/(n-h)),lo(F-E,lo(z-cap,z-cap)));
            if(mincost>2*n*E){
                I bound=ratio(2*n*E,mincost);
                if(bound<F)cap=min(cap,ratio(h*E,F-bound));
            }
        }
        // Half gaps have sum pi, squared sum at most pi*tau.
        I var=pospart(up(PU,tau)-lo(PL,PL)/h);
        W sqsum=0;for(I b:hist)sqsum+=W(b)*b;
        I radialvar=divq(sqsum-W(L)*L/h,F,true);
        I paid=pospart(lo(PL,L/h)-root(W(radialvar)*var));
        // Relative variation
        I vr=ratio(divq(T-h*h*F,h*h,true),L/h);
        I center=pospart(PL-root(W(h)*vr*var));
        vector<pair<I,I>> stops;
        for(I s=12*m;s<=90*m;s+=2*m){
            I dev=max(abs(PL-h*s),abs(PU-h*s));
            I ov=pospart(PU-h*s+root(W(dev)*dev+W(h)*var*F)+1)/2;
            I wt=max(pospart(paid-ov),lo(z,pospart(PL-ov)));
            wt=max(wt,pospart(center-ratio(ov,L/h)));
            I gain=pospart(lo(sn,wt)-h*divq(sq(D),2,true));
            I B=lo(F-d*E,gain)/d;
            I a=ratio(F,F-divq(sq(s),2,true))-F;
            stops.emplace_back(B,a);
        }
        I shortcost=lo(z,divq(W(8)*lo(F/d-divq((d-1)*t1,d*e,true),F/d-divq((d-1)*t1,d*e,true)),d-1));
        assert(shortcost>0);
        I P=F+ratio(h*E,shortcost);
        vector<I> price(N*K,0);
        for(int j=0;j<=h*bins;j++){
            I W0=I(j)*F/bins,W1=min(h*F,divq(W(j+1)*F,bins,true));
            I B=up(E,h*F-W0),energy=up(E,W1);
            I G=cap;
            if(n-h<d && cap<z){
                I dist=F/d-divq((d-1)*t1,d*e,true);
                I mincost=lo(lo(16*dist/(n-h),dist/(n-h)),lo(F-E,lo(z-cap,z-cap)));
                if(mincost>2*n*E){
                    I bound=ratio(2*n*E,mincost);
                    if(bound<F)G=min(G,ratio(B,F-bound));
                }
            }
            I uA=divq(W(A)*W1,h*F,true);
            I x=nu ? min(F/2-nu,ratio(uA,nu)):F/2;
            I y=lo(sig,lo(nu+x,nu+x));
            if(y>uA+sq(x))G=min(G,divq(W(B)*y,y-uA-sq(x),true));
            for(auto [b,a]:stops)if(b>energy)G=min(G,divq(W(a)*B,b-energy,true));
            I q=G>B?F-ratio(B,G):0;
            for(int k=0;k<K;k++){
                I lam=k*step*(F/1000000);
                price[k*N+j]=min(G,max(B,G-lo(lam,q)));
            }
        }
        vector<vector<I>> next;
        vector<I> cur(N,2*F);
        for(int width=1;width<=min(d>=9?1:d,h-start+1);width++){
            vector<I> row(N*K);
            auto const& prev=width==1?best:series[width-2];
            for(int k=0;k<K;k++){
                I charge=up(k*step*(F/1000000),P),mx=0;
                for(int j=0;j<N;j++){
                    int loc=k*N+j;
                    mx=max(mx,prev[width==1?j:loc]);
                    row[loc]=mx+price[loc];
                    cur[j]=min(cur[j],row[loc]+charge);
                }
            }
            next.push_back(move(row));
        }
        series=move(next);best=move(cur);
        I worst=*max_element(best.begin(),best.begin()+h*bins+1);
        hist.push_back(min(z,H-worst));
        if(trace)cout<<h<<" "<<z<<" "<<Z<<" "<<V<<" "<<bank<<" "<<signedok<<" "<<cap<<" "<<H-worst<<"\n";
    }
    assert(false);
}
int main(){
    int n,d,e,i,j,T,bins,step,trace;
    while(cin>>n>>d>>e>>i>>j>>T>>bins>>step>>trace){
        auto r=block(n,d,e,i,j,T,bins,step,trace);
        cout<<n<<" "<<d<<" "<<e<<" "<<i<<" "<<j<<" "<<T<<" "<<r.ok<<" "<<r.start<<" "<<r.last<<" "<<r.z<<" "<<r.H<<" "<<r.Z<<" "<<r.V<<" "<<r.E<<" "<<r.phys<<endl;
    }
}
