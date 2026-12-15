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
// Karpelevic vertex bound. The original open Farey sector contains no rational of order <= n.
int vertex_floor(int n,int d,int e,int p,int first,int last,int den,I E,int base){
    if(den<8 || base>=n)return base;
    I D=I(d)*e*den, left=I(p)*e*den+first,right=I(p)*e*den+last;
    auto outside=[&](int k){
        I a=0,q=1,b=1,s=1;
        for(int h=1;h<=k;h++){
            I lower=left*h/D, upper=divq(right*h,D,true);
            if(lower*q>a*h){a=lower;q=h;}
            if(upper*s<b*h){b=upper;s=h;}
        }
        assert(b*q-a*s==1 && q+s>k);
        if(q>s){swap(q,s);swap(a,b);}
        I m=k/q;
        auto angles=[&](I num,I order,I mult){
            I l=abs(order*left-num*D), h=abs(order*right-num*D);
            return pair<I,I>{divq(W(2)*PL*min(l,h),D*mult),
                             divq(W(2)*PU*max(l,h),D*mult,true)};
        };
        auto [u,U]=angles(a,q,1);
        auto [v,V]=angles(b,s,m);
        if(max(U,V)>3*F)return false;
        auto sinlow=[](I l,I h){return lo(l,pospart(F-divq(sq(h),6,true)));};
        auto sinhigh=[](I l,I h){
            I c=F-lo(l,l)/6+divq(sq(sq(h)),120,true);
            return min(F,up(h,c));
        };
        auto vers=[](I l,I h){return lo(lo(l,l)/2,pospart(F-divq(sq(h),12,true)));};
        I pos=lo(sinlow(v,V),vers(u,U))+lo(sinlow(u,U),vers(v,V));
        I neg=up(E,q*sinhigh(v,V)+divq(s*sinhigh(u,U),m,true));
        return pos>neg;
    };
    // A positive test at k excludes all smaller orders by stochastic padding.
    for(int k=n-1;k>=max(3,base);k--)if(outside(k))return k+1;
    return base;
}
// A row certifies one rectangle in radius, variation, reciprocal moments and angular distance.
struct Box {int r,v,z,turn;};
bool propose(int h,I rad,I vv,I zz,bool full,I nu,bool bal){
    if(h<12 || rad<9*F || vv>1330*m || zz>1165*m)return false;
    static vector<Box> boxes[40][2][2];
    static bool loaded=false;
    if(!loaded){
        const char* path=getenv("PM_READ_CERT");assert(path);
        ifstream input(path);assert(input);
        int rank,r,v,z,f,turn,sk,y;
        while(input>>rank>>r>>v>>z>>f>>turn>>sk>>y){
            assert(12<=rank && rank<=39 && (f==0 || f==1));
            boxes[rank][f][sk<1000].push_back({r,v,z,turn});
        }
        assert(input.eof());loaded=true;
    }
    for(const Box& box:boxes[h][full][bal])
        if(rad>=box.r*100*m && vv<=box.v*m && zz<=box.z*m && nu>=box.turn*m)return true;
    return false;
}
I stochastic_deficit(int k,I D,I left,I right){
    I a=0,q=1,b=1,s=1;
    for(int h=1;h<=k;h++){
        I l=left*h/D,u=divq(right*h,D,true);
        if(l*q>a*h){a=l;q=h;}
        if(u*s<b*h){b=u;s=h;}
    }
    assert(b*q-a*s==1 && q+s>k);
    if(q>s){swap(q,s);swap(a,b);}
    I m=k/q;
    auto angle=[&](I num,I order,I mult){
        I x=abs(order*left-num*D),y=abs(order*right-num*D);
        return pair<I,I>{divq(W(2)*PL*min(x,y),D*mult),divq(W(2)*PU*max(x,y),D*mult,true)};
    };
    auto [u,U]=angle(a,q,1);auto [v,V]=angle(b,s,m);
    if(max(U,V)>F)return 0;
    auto sinlow=[](I l,I h){return lo(l,F-divq(sq(h),6,true)+lo(lo(l,l),lo(l,l))/120-divq(up(sq(sq(h)),sq(h)),5040,true));};
    auto vers=[](I l,I h){return lo(lo(l,l)/2,F-divq(sq(h),12,true)+lo(lo(l,l),lo(l,l))/360-divq(up(sq(sq(h)),sq(h)),20160,true));};
    auto sinhi=[](I l,I h){return up(h,F-lo(l,l)/6+divq(sq(sq(h)),120,true));};
    I pos=lo(sinlow(v,V),vers(u,U))+lo(sinlow(u,U),vers(v,V));
    I su=sinhi(u,U),sv=sinhi(v,V);
    auto loss=[](I num,I den,I x){
        I al=divq(W(num)*F,den),ah=divq(W(num)*F,den,true);
        I curvature=lo(al,al-F);
        I floor_d2=lo(curvature,pospart(F-divq(num,den,true)*x));
        return up(ah,x)-lo(floor_d2,lo(x,x))/2;
    };
    I l=0,h=F/12;
    for(int j=0;j<33;j++){
        I x=(l+h)/2;
        if(pos>up(loss(q,1,x),sv)+up(loss(s,m,x),su))l=x;else h=x;
    }
    return l;
}
// A positive lower bound on each gap between adjacent directions in the polar polygon.
I normal_budget(int n,int d,int e,int p,int first,int last,int den,int k,I E,I vertex,I eta){
    if(k<4 || k>n || den<256)return F;
    I D=I(d)*e*den,left=I(p)*e*den+first,right=I(p)*e*den+last;
    I x=stochastic_deficit(k,D,left,right);
    if(x>E)return -1;
    I var=pospart(up(PU,eta)-lo(PL,PL)/k);
    I normal_gap=pospart(2*PL/k-2*root((W(k-1)*var*F+k-1)/k));
    I denominator=lo(vertex,normal_gap);
    if(denominator<=0)return F;
    return min(F,ratio(up(2*PU,ratio(E-x,F-x)),denominator));
}
I orbit_vertex_radius(int n,int d,int e,int p,int first,int last,int den,int k,I E,I tau,I eta){
    if(den<32 || tau>450*m || k>n || k<3)return 0;
    using Key=array<int,7>;static map<Key,I> cache;
    Key key={n,d,e,first,last,den,k};auto it=cache.find(key);
    if(it!=cache.end())return it->second;
    I D=I(d)*e*den,A=I(p)*e*den+first,B=I(p)*e*den+last;
    int J=min(n,30);
    for(int q=1;q<=2*J;q++)if((q*A/D+1)*D<q*B){J=(q-1)/2;break;}
    I M=2*D,phase=A+B;
    vector<I> cuts;
    for(int i=0;i<=2*J;i++)cuts.push_back((i*phase)%M);
    sort(cuts.begin(),cuts.end());cuts.erase(unique(cuts.begin(),cuts.end()),cuts.end());
    cuts.push_back(M);
    vector<vector<int>> orders;
    for(size_t c=1;c<cuts.size();c++){
        I midpoint=cuts[c-1]+cuts[c];
        vector<pair<I,int>> list;
        for(int i=0;i<=J;i++){
            I pos=(i*phase)%M;
            list.emplace_back(2*pos,i);
            list.emplace_back((midpoint-2*pos+2*M)%(2*M),-1-i);
        }
        sort(list.begin(),list.end());orders.emplace_back();
        for(auto point:list)orders.back().push_back(point.second);
    }
    I bound=up(tau,root(W(PU)*pospart(k*eta-PL)));
    I eps=ratio(E,F-E),valley=divq(sq(tau),2,true);
    auto impossible=[&](I t){
        for(const auto& order:orders){
            I f=0,h=-100*F,g=-100*F,b=0;
            for(int j:order){
                if(j>=0){h=max(h,f-j*eps);b=max(b,g-j*eps);}
                else{
                    I credit=t-(-1-j)*eps-(j==-1?0:valley);
                    f=max(f,h+credit);g=max(g,b+credit);
                }
            }
            if(max(f,b)<=bound)return false;
        }
        return true;
    };
    I left=0,right=400*m;
    if(!impossible(right))return cache[key]=0;
    for(int rep=0;rep<21;rep++){
        I mid=(left+right)/2;
        if(impossible(mid))right=mid;else left=mid;
    }
    return cache[key]=F-right+lo(right,right)/2-divq(up(sq(right),right),6,true);
}

// Fourier coefficient of the mesh of vertex rays, including missing and extra marks.
I harmonic_mass(int h,int n,int kmin,int kmax,I eta,I vertex,I V){
    I bound=0,v2=lo(vertex,vertex);
    for(int k=kmin;k<=kmax;k++){
        if(k<5)return F;
        I s=2*PL/k;
        I sin=lo(s,F-divq(sq(s),6,true));
        I var=pospart(up(PU,eta)-lo(PL,PL)/k);
        I S=min(k*F,ratio(2*root(W(k)*var*F),sin));
        I C=(up(F+v2,S)+k*(F-v2)+1)/2;
        I extra=min(k,n-h)+min(h,n-k);
        bound=max(bound,min(F,divq(W(V)*(C+extra*F),W(h)*F,true)));
    }
    return bound;
}

// Numerical-range charge on an arbitrary contiguous band below a known radial cut.
pair<I,I> band_line(int j,I D,I left,I right,I E){
    if(j==1){
        // The hull is {1}. The application using normal pi handles all other lengths.
        return {0,0};
    }
    I a=0,q=1,b=1,s=1;
    for(int h=1;h<=j;h++){
        I l=left*h/D,u=divq(right*h,D,true);
        if(l*q>a*h){a=l;q=h;}
        if(u*s<b*h){b=u;s=h;}
    }
    assert(b*q-a*s==1 && q+s>j);
    I angle=divq(W(PL),q*s);
    I side=lo(lo(angle,angle)/2,F-divq(sq(angle),12,true));
    I center=a*s+b*q;
    I dev=max(abs(2*left*q*s-center*D),abs(2*right*q*s-center*D));
    I delta=divq(W(PU)*dev,D*q*s,true);
    // 1-Re(rot lambda) <= E+(1-E) delta²/2 when cos(delta)>=0.
    if(delta>=1500*m)return {0,0};
    I off=E+up(F-E,divq(sq(delta),2,true));
    return {side,off};
}

// Common circumradius-one disk and relative radial slack on ALL mark rays.
pair<I,I> gauge_slack(int n,int d,int e,int p,int first,int last,int den,I E){
    if(den<32 || E>80*m)return {F,0};
    using Key=array<int,6>;static map<Key,pair<I,I>> cache;
    Key key={n,d,e,first,last,den};auto it=cache.find(key);if(it!=cache.end())return it->second;
    I D=I(d)*e*den,left=I(p)*e*den+first,right=I(p)*e*den+last;
    I x=stochastic_deficit(n,D,left,right);
    if(x>E)return cache[key]={-1,0};
    I slack=ratio(E-x,F-x);
    const int bins=256, steps=2*n;
    vector<I> powers(steps+1,F);
    for(int j=1;j<=steps;j++)powers[j]=lo(powers[j-1],F-E);
    I disk=F;
    for(int i=0;i<bins;i++){
        I best=0;
        for(int j=0;j<=steps;j++){
            I base=2*D*bins;
            I rem=abs((2*i+1)*D-I(j)*bins*(left+right))%base;
            I dist=min(rem,base-rem)+D+I(j)*bins*(right-left);
            I b=divq(W(2)*PU*dist,base,true);
            if(b<1400*m)best=max(best,lo(powers[j],F-divq(sq(b),2,true)));
        }
        disk=min(disk,best);
    }
    return cache[key]={slack,disk};
}
struct Result{int start=0,last=0,phys=0;I z=0,H=0,Z=0,V=0,E=0;bool ok=false;};
Result block(int n,int d,int e,int ii,int jj,int den,bool coarse,int shift=0,int width=1000,int ref=0,I low=0,I high=F,I other=F,bool balance_ok=false,const vector<I>* known=nullptr,vector<I>* fresh=nullptr) try {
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
    if(E<=0||d*E>=F)return Result();
    // delta = 2 pi t/e. With r>=1-E, r^-d-1 <= dE/(1-dE).
    I D=divq(W(2)*PU*t1,W(e)*F,true);
    I tau=ratio(ratio(ratio(d*f,F-divq((d+1)*E,2,true)),2*PL/e)+(D+1)/2,F-divq(sq(D),6,true));
    I tau0=tau;
    // Reverse return at k=e-d. Distance in turns is t/e+(1-t)/d.
    I loD=lo(2*PL,t1/e+(F-t1)/d);
    I hiD=up(2*PU,divq(t0,e,true)+divq(F-t0,d,true));
    int k=e-d;
    if(k*E>=F || (n<32 && tau>8*F))return Result();
    if(d>=8 && hiD<F)tau=min(tau,ratio(ratio(k*E,F-divq((k+1)*E,2,true))+divq(sq(hiD),2,true),lo(loD,F-divq(sq(hiD),6,true))));
    auto angleup=[&](I t){
        if(t>=500*m)return t;
        return t-lo(lo(lo(t,t),t),F/3-divq(sq(t),5,true));
    };
    int start=divq(PL,angleup(tau),true);
    if(e==d+1)start=max(start,d+1);
    start=vertex_floor(n,d,e,p,ii,jj,den,E,start);
    start+=shift;
    // Bound the loss by support variation or by the variance of angular gaps.
    I H=F-(d-1)*E-max(divq(min(n,start+width)*sq(tau),2*d,true),divq(sq(D),2,true));
    I extra=pospart(min(n,start+width)*angleup(tau0)-PL);
    I drop=up(tau0,root(W(PU)*extra));
    I bound=max(up(tau0,D),divq(drop,d,true)+divq(sq(tau0),2,true));
    H=max(H,F-(d-1)*E-bound);
    // Orbit through the second endpoint. Its largest spacing is at most twice arc.
    I arc=up(divq(PU,e,true),F+divq((e-d)*(F-t0),d,true));
    if(arc<F && (e-1)*E<F)H=max(H,lo(F-(e-1)*E,F-divq(sq(arc),2,true)));
    I disk=max(0LL,H);
    if(start<=n)H=max(H,orbit_vertex_radius(n,d,e,p,ii,jj,den,min(n,start+width),E,tau,angleup(tau)));
    Result res;res.start=start;res.H=H;res.E=E;
    if(start>n){res.ok=true;return res;}
    if(start<(n<32?4:12) || H<700*m)return res;
    I leakage=width==0?normal_budget(n,d,e,p,ii,jj,den,start,E,H,angleup(tau)):F;
    if(leakage<0){res.ok=true;res.last=n;return res;}
    auto [gaugeE,gaugeH]=gauge_slack(n,d,e,p,ii,jj,den,E);
    if(gaugeE<0){res.ok=true;res.last=n;return res;}

    vector<I> local_slack(n+1,F),local_disk(n+1,gaugeH);
    if(den>=32){
        using Cache=array<int,6>;static map<Cache,I> memo;
        I unit=I(d)*e*den,left=I(p)*e*den+ii,right=I(p)*e*den+jj;
        for(int h=start;h<=n;h++){
            Cache key={d,e,ii,jj,den,h};
            auto it=memo.find(key);
            I q=it==memo.end() ? (memo[key]=stochastic_deficit(h,unit,left,right)) : it->second;
            local_slack[h]=q>E ? 0 : ratio(E-q,F-q);
            I head=F-(d-1)*E;
            I from_support=head-max(divq(h*sq(tau),2*d,true),divq(sq(D),2,true));
            I dev=pospart(h*angleup(tau0)-PL);
            I swing=up(tau0,root(W(PU)*dev));
            I from_radial=head-max(up(tau0,D),divq(swing,d,true)+divq(sq(tau0),2,true));
            local_disk[h]=max({gaugeH,from_support,from_radial});
        }
    }
    auto gauge_debit=[&](int h,I lower,I old){
        if(h>=start && lower>F-H && lower>F-local_disk[h])old=debit_cap(old,h*local_slack[h],lower,lower-F+local_disk[h]);
        if(lower>F-gaugeH)old=debit_cap(old,h*gaugeE,lower,lower-F+gaugeH);
        return old;
    };
    I chord=lo(lo(2*PL,F-ratio(1,e)),lo(F-E,F-divq(sq(PU),6*d*d,true)));
    I zz=divq(W(4)*lo(lo(F-E,F-E),F-ratio(2,e))*F,2*d*E);
    if(d==2)zz=divq(W(lo(lo(F-2*E,2*PL/e),F-divq(sq(D),6,true)))*F,2*f);
    // |1-z^j|^2=(1-r^j)^2+4r^j sin^2(pi*j*alpha).
    // For j=1,2 we may lower-bound r^(j/2) by 1-E.
    auto halfchord=[&](int j){
        I unit=I(d)*e*den, left=j*(I(p)*e*den+ii),right=j*(I(p)*e*den+jj);
        if(divq(left,unit,true)*unit<=right)return I(0);
        auto circ=[&](I x){x%=unit;return min(x,unit-x);};
        I dist=min(circ(left),circ(right));
        I x=divq(W(PL)*dist,unit), x2=sq(x);
        I bottom=F-divq(x2,6,true)+lo(lo(x,x),lo(x,x))/120-divq(up(sq(x2),x2),5040,true);
        return lo(F-E,lo(x,bottom));
    };
    chord=max(chord,2*d*halfchord(1));
    zz=max(zz,divq(W(halfchord(2))*F,E));
    zz=min(zz,1000*F);
    I second=divq(W(lo(F-E,halfchord(4)))*F,2*E);
    if(d==2)second=max(second,divq(W(lo(lo(lo(F-E,F-E),2*PL/e),F-divq(sq(D),6,true)))*F,2*f));
    I shifted=max(zz-1200*m,second);

    I D0=lo(2*PL,t0)/e,sn=lo(D0,F-divq(sq(D),6,true));
    // A nonzero goal tests a putative large gap with the existing floors.
    // These inner runs never start another conditional test.
    vector<I> initial(start,H),lim(n+1,F);
    const int kmax=min(n,start+width);
    vector<I> vertex(start,H);
    auto cosine_upper=[](I x){return F-lo(x,x)/2+divq(sq(sq(x)),24,true);};
    I ca=cosine_upper(PL/kmax);
    I av=max(H,divq(W(disk)*F,ca)); // lower mean vertex radius for any allowed count
    av=min(av,F);
    if(!coarse){
       if(disk>=700*m){
           I bot=0,top=F; // H>=.7, hence acos H < 1
           while(top-bot>1){I mid=(top+bot)/2;if(cosine_upper(mid)<disk)top=mid;else bot=mid;}
           for(int j=0;j<start-1;j++){
               I b=pospart(PL-j*top)/(kmax-j);
               vertex[j]=max(H,divq(W(disk)*F,cosine_upper(b)));
           }
       }
       vertex[0]=F;
    }
    auto run=[&](auto &run, int goal,I threshold,vector<I>& prior)->I{
        vector<I> local_caps(n+1,F);
        vector<I> hist=vertex; I debitref=ref*E;
        if(ref==start && low>F-disk && leakage<F)debitref=debit_cap(debitref,leakage,low,low-F+disk);
        debitref=gauge_debit(ref,low,debitref);
        const int N=(n<=60||d==2)?256:d<=10?128:64;
        vector<I> best(N);
        vector<I> Mlist;
        if(!coarse && den>=16 && n<=90)for(I r:{1,2,3,4,6,8,11,15,20,28})Mlist.push_back(divq(W(r)*n*E,16,true));
        vector<vector<I>> series(Mlist.size(),vector<I>(N,F));
        I a0=lo(H,H),LL=start*H,QQ=start*ratio(F,H),LL2=start*a0,QQ2=start*ratio(F,a0);
        for(int h=start;h<=(goal?goal:n);h++){
            if(goal)hist.back()=max(hist.back(),prior[h-1]);
            I pinned_cap=F;
            if(!goal && h==ref && low>0){
                auto mid=hist;
                I pin=low;
                for(int rep=0;rep<12;rep++){
                    I oldpin=pin;
                    I flow=gauge_debit(ref,pin,min(E*ref,debitref));
                    if(n-ref<=2 && pin>flow){
                        I pmax=ratio(flow,pin);
                        I spread=n-ref==1 ? chord/d-2*pmax : halfchord(2)-pmax;
                        if(spread>0){
                            I tail_upper=debit_cap(F,flow,F,spread);
                            pin=max(pin,pospart(mid.back()-tail_upper-1));
                        }
                    }

                    if(n-ref>=2 && pin>flow){
                        I unit=I(d)*e*den;
                        auto [side,off]=band_line(n-ref,unit,p*I(e)*den+ii,p*I(e)*den+jj,E);
                        I bill=lo(side,F-ratio(flow,pin));
                        if(bill>off){
                            I tail_upper=debit_cap(F,flow,F,bill-off);
                            pin=max(pin,pospart(mid.back()-tail_upper-1));
                        }
                    }
                    auto old=mid;
                    I cgoal=run(run,h,pin,mid);
                    if(cgoal>=0 && cgoal<=pin){res.last=n;return 0;}
                    if(cgoal>=0)pinned_cap=min(pinned_cap,cgoal);
                    if(old==mid && pin==oldpin)break;
                }
                for(int i=0;i<h;i++)hist[i]=max(hist[i],mid[i]);
                if(pin>high){res.last=n;return 0;}
            }
            I z=hist.back();res.last=h;res.z=z;
            if(z<5*m)return -1;
            I interval=F,pfloor=0,unit=I(d)*e*den;
            // Endpoint-scaled upper profile from all currently known gap caps.
            I relL=0,relQ=0,relTail=0,relQtail=0,spread=0,relTop=F,relative_floor=0;
            for(int i=h-1;i>=0;i--){
                I ceiling=low && i>=ref ? F-low:F;
                I zstar=min(ceiling,z+spread);
                if(zstar<=0){res.last=n;return 0;}
                relL+=zstar;relQ+=divq(W(F)*F,zstar);
                if(i>=ref){relTail+=zstar;relQtail+=divq(W(F)*F,zstar);}
                if(i==0){relTop=zstar;break;}
                I gap=min(local_caps[i],lim[i]);
                if(known)gap=min(gap,(*known)[i]);
                if(i==ref)gap=min(gap,high);
                if(i==d)gap=min(gap,other);
                spread=min(F,spread+gap);
            }

            if(low>debitref && h>ref){
                I j=h-ref;
                auto distB=[&](I t){I x=(j*(p*I(e)*den+t))%unit;return min(x,unit-x);};
                I u=divq(W(min(distB(ii),distB(jj)))*F,unit);
                I b=divq(W(lo(2*PL,u)),j);
                I q=j*lo(z,lo(lo(b,b)/2,F-divq(sq(b),12,true)));
                I keep=F-ratio(debitref,low);
                I bill=debitref+up(E,j*(F-low));
                if(lo(q,keep)>bill){
                    interval=min(interval,ratio(bill,keep));
                    relative_floor=max(relative_floor,z-ratio(debitref+up(E,relTail),keep));
                    pfloor=max(pfloor,keep-ratio(bill,q));
                }
            }
            if(low>debitref && h>ref){
                I j=h-ref;
                auto distB=[&](I t){I x=(j*(p*I(e)*den+t))%unit;return min(x,unit-x);};
                I u=divq(W(min(distB(ii),distB(jj)))*F,unit),keep=F-ratio(debitref,low);
                I bill=debitref+up(E,j*(F-low)),Qhi=0;
                for(int l=ref;l<h;l++)Qhi+=ratio(F,hist[l]);
                I W=F+(j-1)*divq(__int128(z)*F,F-low);
                I debit=ratio(up(bill,Qhi),2*lo(PL,PL));
                for(I t:{0,1,2,3,4,5,7,9,12,16,22,32,48,64,96,128,160,192,224,256,320,400,500}){
                    I x=min(t*m,F/2-u),target=u+x;
                    I b=min(target,divq(__int128(W)*690*m,2*PU));
                    I beta=ratio(up(2*PU,b),W);
                    if(beta>700*m||!b)continue;
                    I sig=F+divq(ratio(sq(beta),F-sq(beta)),12,true);
                    I Y=pospart(lo(2*b,target)-up(sig,sq(b)));
                    if(lo(keep,Y)>debit+sq(x)){
                        pfloor=max(pfloor,keep-ratio(debit+sq(x),Y));
                        interval=min(interval,ratio(bill+divq(up(up(c,sq(x)),F-low),j,true),keep));
                        relative_floor=max(relative_floor,z-ratio(debitref+up(E,relTail)+ratio(up(c,sq(x)),relQtail),keep));
                    }
                }
            }

            if(low>debitref && h>ref+1){
                auto [side,off]=band_line(h-ref,unit,p*I(e)*den+ii,p*I(e)*den+jj,E);
                I keep=F-ratio(debitref,low);
                if(side>0 && lo(side,keep)>off){
                    I squares=0;
                    for(int i=ref+1;i<h;i++)squares+=lo(hist[i],hist[i]);
                    I b=max(hist[ref],min(F-low,downroot(W(squares)*F)));
                    I mass=b+divq(W(squares)*F,b);
                    // The minimizer is sqrt(squares) or a clipped endpoint. At the rounded
                    // square root use 2*floor(sqrt(squares)) as a safe lower bound.
                    if(W(hist[ref])*hist[ref]<W(squares)*F && W(F-low)*(F-low)>W(squares)*F)
                        mass=2*downroot(W(squares)*F);
                    if(mass>0){
                        I prob=pospart(keep-ratio(off+ratio(debitref,mass),side));
                        if(h==n && prob>0){res.last=n;return 0;}
                        pfloor=max(pfloor,prob);
                    }
                }
            }
            if(h==n && interval<F)return 0;
            I L=h*F,Q=L,T=h*h*F,L2=L,Q2=L,Z=F;
            // Reciprocal moments via the linear bound or a suffix of floors.
            I phys_top=F;
            vector<I> floor1,floor2,upper1,upper2;
            if(coarse){
                if(h>start){LL+=z;QQ+=ratio(F,z);LL2+=lo(z,z);QQ2+=ratio(F,lo(z,z));}
                L=LL;L2=LL2;
                T+=h*(LL+QQ-2*h*F);Z+=divq(LL2+QQ2-2*h*F,h,true);
            }else{
                floor1=hist;floor2.resize(h);upper1.resize(h);upper2.resize(h);
                for(int i=0;i<h;i++){
                    upper1[i]=low && i>=ref ? F-low:F;
                    if(hist[i]>upper1[i]){res.last=n;return 0;}
                    upper2[i]=up(upper1[i],upper1[i]);floor2[i]=lo(hist[i],hist[i]);
                }
                auto moments=[&](vector<I>& floors,const vector<I>& caps,I target,I &ls,I &qs,I &prod){
                    I extra=pospart(target-accumulate(floors.begin(),floors.begin()+start,0LL));
                    for(int i=0;i<start && extra;i++){
                        I add=min(extra,caps[i]-floors[i]);floors[i]+=add;extra-=add;
                    }
                    // If the extra constraint is infeasible, keep the full cap profile (still an upper relaxation).
                    ls=accumulate(caps.begin(),caps.end(),0LL);qs=0;
                    for(I u:caps)qs+=ratio(F,u);
                    prod=up(ls,qs);
                    for(int i=h-1;i>=0;i--){
                       ls-=caps[i]-floors[i];qs+=ratio(F,floors[i])-ratio(F,caps[i]);
                       prod=max(prod,up(ls,qs));
                    }
                };
                moments(floor1,upper1,start*av,L,Q,T);
                I product=0;moments(floor2,upper2,start*lo(av,av),L2,Q2,product);
                Z=divq(product,h*h,true);
                phys_top=divq(accumulate(upper2.begin(),upper2.end(),0LL),h,true);
            }
            I V=ratio(h*F,L2);
            res.V=V;res.Z=Z;
            I A=ratio(up(E,T),2*lo(PL,PL));
            auto dist=[&](I j){I x=(h*(p*I(e)*den+j))%unit;return min(x,unit-x);};
            I nu=divq(W(min(dist(ii),dist(jj)))*F,unit);
            // Circular supporting line at slope at most pi/(h z).
            if(h*z<4500*m){
                 I b=min(nu,divq(W(690*m)*(F+(h-1)*z),2*PU));
                 bool tiny=lo(2*nu,b)>A+up(1084*m,sq(b));
                 I trial=interval;
                 if(known && h<n)trial=min(trial,(*known)[h]);
                 if(h==ref && h<n)trial=min(trial,high);
                 if(h==d && h<n)trial=min(trial,other);
                 if(tiny){trial=min(trial,h*E);relative_floor=max(relative_floor,z-up(E,relL));}
                 I Wmin=F+(h-1)*z;
                 for(I y=0;y<=500*m;y+=5*m){
                      I x=min(y,F/2-nu),v=nu+x;
                      I bb=min(v,divq(W(690*m)*Wmin,2*PU));
                      I beta=ratio(up(2*PU,bb),Wmin);
                      if(beta>700*m||!bb)continue;
                      I eps=divq(ratio(sq(beta),F-sq(beta)),12,true);
                      if(lo(2*bb,v)>A+sq(x)+up(F+eps,sq(bb))){
                          trial=min(trial,h*E+divq(up(c,sq(x)),h,true));
                          relative_floor=max(relative_floor,z-up(E,relL)-ratio(up(c,sq(x)),relQ));
                          break;
                      }
                 }
                 if(trial<F){
                     if(h==n)return 0;
                     local_caps[h]=trial;hist.push_back(max(z-trial,relative_floor));
                     if(goal && h==goal){hist.pop_back();prior=hist;return trial;}
                     if(hist.back()<=0)return -1;
                     for(auto &v:best)v=F;
                     for(auto &vv:series)for(auto &v:vv)v=F;
                     if(coarse)return -1;
                     continue;
                 }
                 return -1;
            }
            I a2=sq(ratio(PU,h*z));
            assert(a2<500*m);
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
                    relative_floor=max(relative_floor,z-up(E,relL)-ratio(up(c,sq(x)),relQ));
                }
            }
            // Chord comparison in normalized coordinates. gap is in squared radii.
            I gap=0;bool balance=false;
            I cost=h==n?3600*m:1800*m+up(180*m,V)*h;
            I m2=harmonic_mass(h,n,start,kmax,angleup(tau),H,V);
            auto numerator=[&](I K,I old){
                I a=divq(2*V*h,K,true);
                I uniform=(h==n || a<=2*F)?3600*m:ratio(up(900*m,sq(a)),a-F);
                return max(I(1),min({old,uniform,up(3600*m,up(zz,m2))}));
            };
            cost=numerator(10,cost);
            I v8=numerator(8,1800*m+up(225*m,V)*h);
            if(zz>2*F && V<=1400*m && Z<=1165*m && lo(zz,shifted)>=(h<20?22:11)*cost){
              I v=cost, w=lo(zz,shifted)/(h<20?2:1);
              I bonus=10*F+up(6900*m,sq(ratio(2*h*d*E,chord)))+up((3000+560*h)*m,ratio(v,w-v));
              auto single=[&](I R,I Z,I V){
                 if(balance && h>=28 && h<=39){
                    static const int balanced[][6]={{1,1150,1075,16,920,140},{1,1150,1070,16,940,124},{1,1185,1070,17,940,115},{1,1200,1075,18,930,118},{1,1200,1060,14,775,208},{1,1150,1060,13,770,226},{1,1130,1065,13,750,244},{1,1090,1055,12,745,248},{1,1180,1065,14,750,227},{1,1120,1070,15,930,139},{1,1175,1075,17,940,121},{1,1175,1080,17,920,136},{1,1125,1075,16,940,130},{1,1200,1075,17,910,135},{1,1100,1055,12,730,254},{1,1130,1070,13,740,258},{1,1060,1050,12,800,212},{1,1100,1062,13,800,216},{1,1150,1065,14,800,205},{1,1185,1065,15,800,192},{1,1210,1070,16,800,191},{1,1100,1055,13,870,171},{1,1150,1060,14,880,160},{1,1190,1060,15,870,152},{0,1100,1040,13,880,137},{0,1150,1045,14,900,125},{0,1190,1050,15,870,139},{0,1200,1055,16,890,135},{0,1190,1055,16,900,131},{0,1150,1055,15,900,133},{0,1200,1045,15,880,127},{0,1150,1035,14,900,109},{1,1150,1062,14,870,168},{1,1150,1065,15,920,136},{1,1190,1065,16,930,122},{1,1150,1063,15,930,129},{1,1200,1065,17,940,109},{0,1130,1060,15,880,149},{0,1170,1060,16,880,147},{0,1200,1065,18,900,142},{0,1150,1065,16,880,154},{0,1100,1055,14,910,137},{0,1100,1060,15,910,136},{0,1200,1065,17,880,153},{1,1150,1070,15,880,162},{1,1200,1070,17,900,134},{1,1130,1065,14,890,163}};
                    static const int middle[][6]={{1,1120,1074,15,935,143},{1,1150,1080,16,930,143},{1,1180,1074,16,910,143},{1,1180,1080,17,905,143},{1,1100,1068,14,945,143},{1,1100,1075,15,941,142}};
                    if(h==32 && h==n && w>=26*v)for(const auto& row:middle)if(V<=row[1]*m && Z<=row[2]*m && R>=row[3]*F && nu>=row[5]*m)return true;
                    for(const auto& row:balanced){
                        if(V>row[1]*m || Z>row[2]*m || R<row[3]*F || nu<row[5]*m)continue;
                        if(row[0]){if(h==n && w>=26*v)return true;}
                        else if(w>=16*v8)return true;
                    }
                 }
                 static const int extra[][5]={{32,1,1060,1045,13},{32,1,1100,1058,14},{32,1,1180,1060,16},{32,0,1170,1050,16},{30,0,1175,1045,16},{32,1,1135,1060,15},{32,1,1140,1058,15},{32,1,1155,1048,15},{32,1,1175,1045,15},{34,1,1100,1060,14},{34,1,1100,1065,15},{34,1,1140,1060,15},{34,1,1180,1060,16},{36,1,1150,1070,16},{34,1,1150,1055,15},{34,1,1170,1070,17},{34,1,1200,1070,18},{16,0,1150,1032,15},{26,0,1150,1045,16},{26,0,1170,1055,17},{26,0,1170,1062,18},{26,0,1200,1045,17},{26,0,1200,1055,18},{26,0,1200,1065,19},{26,0,1250,1045,18},{26,0,1250,1055,20},{26,0,1250,1065,21},{26,0,1250,1075,23},{26,0,1270,1075,24},{26,0,1300,1060,23},{32,0,1150,1045,15},{32,0,1170,1062,17},{32,0,1250,1055,19},{32,0,1300,1060,22},{32,1,1150,1045,14},{32,1,1170,1062,16},{32,1,1200,1045,15},{32,1,1200,1055,16},{32,1,1200,1065,17},{32,1,1250,1045,17},{32,1,1250,1055,18},{32,1,1250,1065,19},{32,1,1250,1075,21},{32,1,1270,1075,22},{32,1,1300,1060,20},{36,0,1200,1055,17},{36,0,1250,1045,17},{36,0,1270,1075,23},{36,1,1250,1045,16},{36,1,1250,1055,17}};
                 if(h==16 && V<=1160*m && Z<=1032*m && R>=14350*m &&
                    w>=16*v8)return true;
                 if(h<=39)for(const auto& row:extra){
                    if(h<row[0] || V>row[2]*m || Z>row[3]*m || R<row[4]*F)continue;
                    if(row[1]){ if(h==n && w>=26*v)return true; }
                    else if(row[4]>=17 || w>=16*v8)return true;
                 }
                 static const int tab[][11]={
                 {18,20,21,22,23,24,26,28,31,35,40},
                 {19,21,22,23,24,26,29,32,37,43,52},
                 {20,22,23,25,26,29,33,38,46,57,75},
                 {22,24,26,28,32,37,45,58,79,500,500},
                 {23,26,29,33,40,50,67,500,500,500,500}};
                 int r=V<=1150*m?0:V<=1200*m?1:V<=1250*m?2:V<=1330*m?3:4;
                 int j=(max(1LL,Z-F)-1)/(15*m);
                 if(R>=tab[r][j]*F)return true;
                 if(h>=38 && V<=1270*m && Z<=1090*m){
                   const int tall[][6]={{17,17,18,18,19,20},{17,17,18,19,20,22},{18,18,20,21,22,24},{18,20,21,23,24,28},{18,21,22,24,26,30}};
                   int j=Z<=1030*m?0:Z<=1045*m?1:Z<=1055*m?2:Z<=1065*m?3:Z<=1075*m?4:5;
                   int i=(max(1050*m+1,V)-1050*m-1)/(50*m);
                   if(R>=tall[i][j]*F)return true;
                 }
                 if((h==goal || h==ref || h==n) &&
                    (h==n?w>=26*v:w>=16*v8))
                    return propose(h,R,V,Z,h==n,nu,balance);
                 return false;
              };
              auto fits=[&](){
                 I R=h*lo(z,z);
                 if(single(R,Z,V))return true;
                 if(coarse)return false;
                 // Fix the total square mass. A suffix of floors maximizes the reciprocal sum.
                 I A=accumulate(upper2.begin(),upper2.end(),0LL),B=0;
                 for(I u:upper2) B+=ratio(F,u);
                 I Y=divq(W(A)*B,W(h)*h*F,true);
                 for(int i=h-1;i>=0;i--){
                     I t=floor2[i],D=A-upper2[i]+t;
                     B+=ratio(F,t)-ratio(F,upper2[i]);
                     I G=divq(W(D)*B,W(h)*h*F,true);
                     if(!single(divq(W(R)*h*F,A),max(Y,G),ratio(h*F,D)))return false;
                     A=D;Y=G;
                 }
                 return true;
              };
              if(fits())gap=divq(bonus+(h<20?23:22)*(Z-F),h,true);
              else if(balance_ok && h>=28 && nu>=100*m && (h==n || h==goal || h==ref)){
                 balance=true;
                 if(fits()) gap=divq(max(14500*m,bonus+(h<20?23:22)*(Z-F)),h,true);
              }
            }
            bool excluded=signedok||gap||interval<F;cap=min(cap,interval);
            if(h==start && leakage<F && nu>0){I x=min(F/2-nu,ratio(A,nu)), y=lo(sig,lo(nu+x,nu+x));if(y>A+sq(x)){I prob=F-ratio(A+sq(x),y);if(prob>0){I top=F-disk+ratio(leakage,prob);if(top<F){cap=min(cap,top);excluded=true;}}}}
            if(nu>0 && gaugeE<F){
                I x=min(F/2-nu,ratio(A,nu)), y=lo(sig,lo(nu+x,nu+x));
                if(y>A+sq(x)){
                    I prob=F-ratio(A+sq(x),y);
                    if(prob>0){I trial=F-gaugeH+ratio(h*gaugeE,prob);
                        trial=min(trial,max(F-H,F-local_disk[h]+ratio(h*local_slack[h],prob)));
                        if(trial<F){cap=min(cap,trial);excluded=true;}}
                }
            }
            if(gap)gap=up(gap,phys_top);
            if(gap && lo(z,z)>gap)cap=min(cap,z-downroot(W(z)*z-W(gap)*F));
            if(!balance && gap && Z<=1040*m){
              I v=v8,w=lo(zz,shifted)/(h<20?2:1);
              if(w>=11*v){
                I ff=ratio(v,w-v);
                I a=up(8600*m,sq(ratio(2*h*d*E,chord)))+up(560*h*m,ff);
                if(a<4*F){
                  for(I y:{100*m,200*m,300*m,480*m}){
                    I price=up(sq(PU),F+up(360*m,ff))+up(ratio((h<20?10600:10300)*m,y),Z-F);
                    I coeff=60*m+y;
                    I loss=divq(ratio(price,F-divq(a,8,true)),h,true);
                    I adj=up(coeff,loss);
                    if(lo(z,z)>adj){
                      I c0=ratio(loss,z+downroot(W(z)*z-W(adj)*F));
                      if(h*lo(z,z)>8*F){
                        I c1=z-downroot(W(z)*z-((W(8)*F*F+h-1)/h));
                        cap=min(cap,max(c0,c1));
                      }
                    }
                  }
                }
              }
            }
            if(goal && h==goal){
                prior=hist;
                return excluded?cap:-1;
            }
            // The dual test changes only lower bounds on earlier break probabilities.
            // Keep the improved radius and gap together in the large-gap alternative.
            I cond=0;
            if(!goal && (!excluded || (h==e&&h<n&&cap>50*m)) && !coarse && den>=16){
              for(I rate:{14,13,12,11,10,9,8,7,6,5,4,3,2,1}){
                auto mid=hist;
                I cut=h==n?F:divq(rate*F,2*h,true);
                for(int t=0;t<24;t++){auto backup=mid;
                   I cgoal=run(run,h,cut,mid);
                   if(cgoal>=0){
                     cap=min(cap,max(cgoal,cut));excluded=true;
                     cond=max(cond,min(z-cut,mid.back()-cgoal));
                     if(h==n || cgoal<=cut)break;
                   }
                   if(mid==backup)break;
                }
                if(h==n||d<=10)break;
              }
            }
            if(pinned_cap<F){cap=min(cap,pinned_cap);excluded=true;}
            if(h==d && h<n && other<F){cap=min(cap,other);excluded=true;}
            if(h==ref && h<n && high<F){cap=min(cap,high);excluded=true;}
            if(known && h<n && (*known)[h]<F){cap=min(cap,(*known)[h]);excluded=true;}
            if(!goal && !ref && fresh && h<n && excluded)(*fresh)[h]=min((*fresh)[h],cap);
            if(!goal&&!excluded)return -1;
            if(!goal&&h==n)return 0;
            if(!goal && low && h==ref && excluded && cap<=low){res.last=n;return 0;}
            if(!goal)lim[h]=cap; else cap=min(cap,lim[h]);
            local_caps[h]=cap;
            I cutfloor=max({cond,z-cap,relative_floor});
            if(coarse){hist.push_back(cutfloor);continue;}
            // Half gaps have sum pi, squared sum at most pi*tau.
            I var=pospart(up(PU,angleup(tau))-lo(PL,PL)/h);
            // Relative variation
            I vr=ratio(divq(T-h*h*F,h*h,true),L/h);
            I center=pospart(PL-root(W(h)*vr*var));
            vector<pair<I,I>> stops;
            for(I s=3*F/h;s<=12*F/h && s<1400*m;s+=F/h/2){
                I dev=max(abs(PL-h*s),abs(PU-h*s));
                I ov=pospart(PU-h*s+root(W(dev)*dev+W(h)*var*F)+1)/2;
                I wt=pospart(center-ov);
                I gain=pospart(lo(sn,wt)-h*divq(sq(D),2,true));
                I B=lo(F-d*E,gain)/d;
                I a=ratio(F,F-divq(sq(s),2,true))-F;
                stops.emplace_back(B,a);
            }

            I forced=pfloor, flux=E*h;
            if(goal){
                I r=prior[goal-1], sum=0;
                for(int a=h;a<goal;a++)sum+=ratio(F,prior[a]);
                // Lower break probability at h under a terminal gap
                I Qall=0,Lall=0,Aall=0;
                for(int j=0;j<goal;j++){Qall+=ratio(F,prior[j]);Lall+=prior[j];}
                I qhi=divq(h*F,goal,true),qlo=F-ratio(sum,h*F+sum);
                for(I j=goal;j>=0;j--){
                   Aall=max(Aall,up(E,up(Qall,Lall)));
                   if(j){I t=prior[goal-j];Qall-=ratio(F,t)-F;Lall+=F-t;}
                }
                auto dst0=[&](I j){I x=(goal*(p*I(e)*den+j))%unit;return min(x,unit-x);};
                I FMIN=divq(W(min(dst0(ii),dst0(jj)))*F,unit);
                for(I mult:{1050*m,1100*m,1200*m,1400*m,1700*m,2*F,3*F,5*F}){
                    I minQ=divq(W(h)*F*F,mult)+(goal-h)*F;
                    if(W(minQ)*threshold*2<W(F)*sq(PU))continue;
                    I beta=ratio(PU,lo(minQ,r));
                    if(beta>700*m)continue;
                    I sigma=F-divq(ratio(sq(beta),F-sq(beta)),12,true);
                    I need=lo(2*lo(PL,PL),pospart(sigma/4-sq(F/2-FMIN)));
                    I Lc=0,Qc=0,upper=0;
                    for(int j=0;j<goal;j++){
                        I b=j<h?mult:F;
                        Lc+=up(b,prior[j]);
                        Qc+=ratio(F,lo(b,prior[j]));
                    }
                    for(int j=0;j<=goal;j++){
                        upper=max(upper,up(E,Lc)-divq(W(need)*F,Qc));
                        if(j<goal){
                            I b=j<h?mult:F;
                            Lc+=b-up(b,prior[j]);
                            Qc-=ratio(F,lo(b,prior[j]))-ratio(F,b);
                        }
                    }
                    flux=min(flux,ratio(upper,mult-F));
                }
                auto at=[&](I n,I b){I x=(n*(p*I(e)*den+b))%unit;return divq(W(x)*F,unit);};
                I vl=at(goal,ii),vh=at(goal,jj)+1,ul=at(h,ii),uh=at(h,jj)+1;
                if(vl>=F/2 && vh<=F){I v=F-vh;vh=F-vl;vl=v;v=F-uh;uh=F-ul;ul=v;}
                if(ul>F/2)ul-=F,uh-=F;
                Aall=ratio(Aall,2*lo(PL,PL));
                if(vl>0 && vl<=vh && vh<=F/2 && ul<=uh){
                    auto dst=[](I l,I r){ // -1 .. 2
                       I b=F;
                       for(I j=-2;j<=2;j++)b=min(b,max(0LL,max(l-j*F,j*F-r)));
                       return b;
                    };
                    I d0=dst(ul-up(qhi,vh),uh-lo(qlo,vl));
                    I d1=dst(ul+lo(qlo,F-vh),uh+up(qhi,F-vl));
                    I qmid=min(qhi,max(qlo,F/2)), qvar=up(qmid,F-qmid);
                    I line=divq(W(goal*r)*699*m,2*PU);
                    I gate=divq(W(goal)*threshold*F,c);
                    // Pay for the two possible integer windings separately
                    for(I t=25*m;t<=900*m;t+=(d>10?10:25)*m){
                        if(line<max(t,F-t))continue;
                        auto joint=[&](I a,I dist){
                            I out=0;
                            for(I j=0;j<=4;j++){
                               I u=min(divq(W(dist)*F,qvar),divq(W(line-a)*F,max(qhi,F-qlo)));
                               u=j*u/4;
                               I b=up(a+up(u,max(qhi,F-qlo)),ratio(2*PU,goal*r));
                               if(b>700*m)continue;
                               I pen=divq(ratio(sq(b),F-sq(b)),12,true);
                               I top=lo(a,a)+2*lo(u,dist);
                               I sub=up(sq(u),qvar)+up(pen,sq(a)+up(sq(u),qvar));
                               out=max(out,top-sub);
                            }
                            return out;
                        };
                        I base=joint(min(t,F-t),0);
                        I both=min({joint(t,d0),joint(F-t,d1),joint(min(line,F+min(t,F-t)),0),gate});
                        I debit=Aall+sq(max(t-vl,vh-t));
                        if(both>base&&both>debit)forced=max(forced,divq(W(both-debit)*F,both-base));
                    }
                }
            }
            if(h==ref && low && nu>0){
                I alpha=F-2*(F-sig);
                for(I t=40*m;t<=500*m;t+=5*m){
                    I x=pospart(t-nu),v=nu+x;
                    I leak=ratio(up(c,sq(v)),lo(h*F,low));
                    if(leak>=F)continue;
                    I paid=lo(2*lo(PL,PL),lo(alpha,lo(nu,nu+2*x)));
                    I base=pospart(up(E,T)-paid);
                    debitref=min(debitref,ratio(divq(base,h,true),F-leak));
                }
            }
            I mx=0;
            vector<I> seq(Mlist.size());

            for(int j=0;j<N&&j*n<=h*N;j++){
               I W0=I(j)*n*F/N,W1=min(h*F,divq(W(j+1)*n*F,N,true));
               I B=up(E,h*F-W0),energy=up(E,W1);
               I Rcap=low && h>=ref?min(B,debitref+up(E,(h-ref)*(F-low))):B;
               // Lower bound on spent angular energy from the terminal price.
               if(up(E,h*F-W1)&&lo(lo(E,h*F-W1),L/h)>flux){ // skip term by empty profile
                 mx=max(mx,best[j]);best[j]=0;
                 for(size_t k=0;k<Mlist.size();k++){seq[k]=max(seq[k],series[k][j]);series[k][j]=0;}
                 continue;
               }
               I G=cap;
               I uA=divq(W(A)*W1,h*F,true);
               I x=nu ? min(F/2-nu,ratio(uA,nu)):F/2;
               I y=lo(sig,lo(nu+x,nu+x));
               I prob=forced;
               if(y>uA+sq(x))prob=max(prob,F-ratio(uA+sq(x),y));
               if(prob>0)G=min(G,ratio(min(Rcap,flux),prob));
               if(prob>0 && gaugeE<F)G=min(G,F-gaugeH+ratio(h*gaugeE,prob));
               for(auto [b,a]:stops)if(b>energy)G=min(G,ratio(up(a,B),b-energy+up(a,B)));
               // Prefix maximum over the preceding nondecreasing state.
               mx=max(mx,best[j]);I entry=min(H-z,mx);best[j]=entry+G;
               // Optional simultaneous charge for adjacent broken cuts.
               for(size_t k=0;k<Mlist.size();k++){
                 I M=Mlist[k], half=(M+1)/2;
                 seq[k]=max(seq[k],series[k][j]);
                 I term=up(G,pospart(F+ratio(Rcap,M)-2*prob));
                 series[k][j]=min(seq[k],entry+half)+term+half;
                 best[j]=min(best[j],series[k][j]);
               }
               if(prob>0){
                   I debit=up(up(E,h*F-W0),divq(relL,h,true));
                   if(low && h>=ref)debit=min(debit,debitref+up(E,relTail));
                   debit=min(debit,flux);
                   I floor=max(z-ratio(debit,prob),z-up(F-gaugeH,relTop)-ratio(up(gaugeE,relL),prob));
                   floor=max(floor,min(H,z-up(F-local_disk[h],relTop)-ratio(up(local_slack[h],relL),prob)));
                   best[j]=min(best[j],max(0LL,H-floor));
               }
               if(h==start && leakage<F && prob>0)best[j]=min(best[j],H-disk+ratio(leakage,prob));

            }
            for(int j=h*N/n+1;j<N;j++){best[j]=0;for(auto& x:series)x[j]=0;}
            hist.push_back(min(z,max(cutfloor,H-*max_element(best.begin(),best.end()))));

        }
        assert(false);
    };
    res.ok=(run(run,0,0,initial)==0);
    return res;
} catch(const HugeBound&){
    ++skipped_large_quotients;
    Result unfinished;unfinished.start=n+1;return unfinished;
}
#ifdef NDEBUG
#error Enable assertions
#endif
long long leaves=0,fine=0;
bool cover(int n,int d,int e,int i=0,int T=1){
    bool fast=true;
    Result x=block(n,d,e,i,i+1,T,fast);
    if(fast&&!x.ok&&x.last>=x.start)x=block(n,d,e,i,i+1,T,false),fast=false;
    // Split by the actual vertex count only on difficult panels.
    if(!x.ok&&T>=256&&n<=90){
        for(int j=0;j<=4;j++){
            x=block(n,d,e,i,i+1,T,false,j,j==4?1000:0);
            if(!x.ok){
               if(T>=256 && d<=10){
                   auto alt=block(n,d,e,i,i+1,T,false,j,j==4?1000:0,0,0,F,F,true);
                   if(alt.ok){x.ok=true;x.last=n;continue;}
               }
               if(T>=512){
                   // Given g_d <= other, partition g_k > lower, including 0 if lower=0.
                   auto partition=[&](int k,I lower,I other){
                       if(k>=n||k<x.start)return false;
                       for(int step=0;step<64;){
                           I l=max(lower,divq(step*F,8*k,true));
                           int next=step;
                           for(int to:{64,step+32,step+16,step+8,step+4,step+2,step+1}){
                               if(to>64)continue;
                               I u=to==64?F:divq(to*F,8*k,true);
                               if(u<=l){next=to;break;}
                               auto a=block(n,d,e,i,i+1,T,false,j,j==4?1000:0,k,l,u,other,d<=10);
                               if(a.ok){next=to;break;}
                           }
                           if(next==step)return false;
                           step=next;
                       }
                       return true;
                   };
                   bool good=false;
                   if(n<2*d && d>=x.start && e<n)
                      for(I threshold:{140*m,100*m,70*m}){
                         if(partition(d,threshold,F) && partition(e,0,threshold)){good=true;break;}
                      }
                   if(!good)good=partition(n/d*d,0,F)||partition(e,0,F);

                   if(!good && T>=2048 && n<=29){
                       vector<I> caps(n+1,F);
                       int width=j==4?1000:0;
                       for(int pass=0;pass<4 && !good;pass++){
                           auto before=caps;
                           auto plain=block(n,d,e,i,i+1,T,false,j,width,0,0,F,F,true,&caps,&caps);
                           if(plain.ok){good=true;break;}
                           vector<int> ranks={d,e,x.start,x.start+1};
                           for(int h=x.start;h<n && h<=plain.last;h++)ranks.push_back(h);
                           vector<int> done(n);
                           for(int h:ranks){
                               if(h<x.start || h>=n || h>plain.last || done[h]++)continue;
                               I upper=caps[h];
                               if(upper<3*m)continue;
                               auto ruled=[&](I l,I u){
                                  if(l>=u)return true;
                                  return block(n,d,e,i,i+1,T,false,j,width,h,l,u,F,true,&caps).ok;
                               };
                               // Every accepted deduction rules out the entire open-left interval.
                               for(int z:{3,2,1}){
                                   I l=z*upper/4,u=caps[h];
                                   if(l>=u)continue;
                                   if(ruled(l,u)){caps[h]=l;continue;}
                                   I mid=(l+u)/2;
                                   if(ruled(mid,u)){
                                       caps[h]=mid;
                                       if(ruled(l,mid))caps[h]=l;
                                   }
                               }
                           }
                           if(caps==before)break;
                       }
                       if(!good)good=block(n,d,e,i,i+1,T,false,j,width,0,0,F,F,true,&caps).ok;
                       if(!good && T>=2048){
                           vector<int> candidates={e,n/d*d,x.start,x.start+1,n-1};
                           vector<int> tried(n);
                           for(int h:candidates){
                               if(good || h<x.start || h>=n || tried[h]++)continue;
                               auto subdivide=[&](auto &recur,I l,I u,int depth)->bool{
                                   if(block(n,d,e,i,i+1,T,false,j,width,h,l,u,F,true,&caps).ok)return true;
                                   if(depth==13 || u-l<=1)return false;
                                   I mid=(l+u)/2;
                                   return recur(recur,l,mid,depth+1)&&recur(recur,mid,u,depth+1);
                               };
                               good=subdivide(subdivide,0,caps[h],0);
                           }
                       }

                   }
                   if(good){x.ok=true;x.last=n;}
               }
               if(!x.ok)break;
            }
        }
    }
    if(x.ok){
        assert(x.start>n||x.last==n);
        leaves++;fine+=!fast;
        return true;
    }
    if(T>=(n==29 && d==15?32768:n>=27?16384:4096)){
        cout<<"OPEN "<<n<<" "<<d<<" "<<e<<" "<<i<<" "<<x.start<<" "<<x.last<<" "<<x.z<<" "<<x.Z<<" "<<x.V<<endl;
        return false;
    }
    return cover(n,d,e,2*i,T*2)&&cover(n,d,e,2*i+1,T*2);
}
int main(){
    int n,d,e,count=0,passed=0;
    while(cin>>n>>d>>e){count++;passed+=cover(n,d,e);}
    assert(cin.eof()&&count>0);
    if(skipped_large_quotients)cerr<<"Inconclusive blocks at wide-quotient limit: "<<skipped_large_quotients<<endl;
    cout<<"TOTAL "<<count<<" "<<passed<<" "<<leaves<<" "<<fine<<endl;
}
