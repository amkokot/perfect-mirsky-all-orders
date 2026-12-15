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
struct Bank{int n,h,r,z,v,mode,full,k,kz;};
vector<Bank> banks;
constexpr I m=F/1000;
struct Result{int start=0,last=0,phys=0;I z=0,H=0,Z=0,V=0,E=0;bool ok=false;};
Result block(int n,int d,int e,int ii,int jj,int den,int bins,int step,int trace,int goal=0,I bd=0,I be=0,I cutoff=0){
    assert(80<=n && n<=99 && 2<=d && d<e && e<=n && d+e>n && gcd(d,e)==1);
    assert(0<=ii && ii<jj && jj<=den && den<=1048576);
    assert(1<=bins && bins<=16 && step>=0 && step<=5000);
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
    if(d>=8){
        I loD=lo(2*PL,t1/e+(F-t1)/d);
        I hiD=up(2*PU,divq(t0,e,true)+divq(F-t0,d,true));
        int k=e-d;
        assert(hiD<F && k*E<F);
        tau=min(tau,ratio(ratio(k*E,F-k*E)+divq(sq(hiD),2,true),lo(loD,F-divq(sq(hiD),6,true))));
        H=max(H,F-k*e*E-divq(sq(hiD),8,true));
    }
    int start=divq(PL,tau,true);
    Result res;res.start=start;res.H=H;res.E=E;
    if(start>n){res.ok=true;return res;}
    if(start<12 || H<800*m)return res;
    bool inputs=2*n*n*E<=6000*m && 2*n*n*d*E<=80*F;
    // d|1-z|>=2r*pi(1-1/e)(1-pi²/(6d²)), d|1-z²|>=4r²(1-2/e)
    I chord=lo(lo(2*PL,F-ratio(1,e)),lo(F-E,F-divq(sq(PU),6*d*d,true)));
    inputs=inputs && 2*n*n*d*E<=14*chord && 4*lo(lo(F-E,F-E),F-ratio(2,e))>3800*m;
    if(d==2){
        I zz=lo(lo(F-2*E,2*PL/e),F-divq(sq(D),6,true));
        inputs=2*n*n*E<=8000*m &&
               zz>=up(310*m*n,2*f) && 2*n*n*E<=5*(F+lo(F-E,F-divq(sq(D),8,true)));
    }
    int N=n*bins+1,K=!step?1:(d>=9?(d>=16?22:1):22);
    vector<I> hist(start,H),caps,drops,best(N,0);
    vector<vector<I>> series;
    vector<I> oldcost,oldbreak,oldmax,oldbefore;
    for(int h=start;h<=n;h++){
        I z=hist.back();res.last=h;res.z=z;
        if(z<150*m || h*z<6*F)return res;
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
        I zturn=divq(W(min(I(p)*e*den+ii,unit-I(p)*e*den-jj))*PL,unit);
        I actual=2*lo(F-E,lo(zturn,F-divq(sq(zturn),6,true)));
        I bank=0;
        if(inputs)for(auto b:banks)if(n>=b.n && (b.mode==(d==2?1:2) || (d>=3 && b.mode==3 && 2*n*n*E<=3*actual) || (d>=3 && b.mode==4 && 2*n*n*E<=3*F && 2*n*h*d*E<=7*chord)) && (!b.full || h==n) &&
           h>=b.h && z>=b.r*m && Z<=b.z*m && V<=b.v*m){
            I bound=b.k*F+b.kz*(Z-F);
            if(!bank || bound<bank)bank=bound;
        }
        if(inputs && !signedok && !bank){
            I worstK=0;
            for(I low=L2/h;low<F;low+=5*m){
                I high=min(low+5*m,F), budget=h*(F-low), inv=h*F;
                for(auto it=hist.rbegin();it!=hist.rend() && budget>0;++it){
                    I b2=lo(*it,*it),t=min(F-b2,budget);
                    inv+=ratio(t,b2);
                    budget-=t;
                }
                I upperZ=min(Z,divq(W(high)*inv,h*F,true));
                I bestK=0;
                for(auto b:banks)if((b.mode==(d==2?1:2) || (d>=3 && b.mode==3 && 2*n*n*E<=3*actual) || (d>=3 && b.mode==4 && 2*n*n*E<=3*F && 2*n*h*d*E<=7*chord)) &&
                   (!b.full || h==n) && h>=b.h && lo(z,z)>=up(high,sq(b.r*m)) &&
                   upperZ<=b.z*m && lo(low,b.v*m)>=F){
                    I bound=up(high,b.k*F+b.kz*(upperZ-F));
                    if(!bestK || bound<bestK)bestK=bound;
                }
                if(!bestK){worstK=0;break;}
                worstK=max(worstK,bestK);
            }
            bank=worstK;
        }
        // A second pass when the terminal tilt is close to sharp.
        if(!goal && !signedok && !bank && d>=16 && h==3*d-e && h>e && h>=60){
            I high=divq(W(e*F+h*t1),d*e,true);
            I xx=645*m;
            I cut=245*m;
            I a=sq(ratio(up(2*PU,xx),h*z));
            if(high<F/2 && a<F && up(sq(PU),2*sq(xx))<h*cut && up(sq(PU),2*sq(xx))<h*z){
                I sg=F-divq(ratio(a,F-a),12,true);
                I x=xx-nu;
                I diff=lo(sg,lo(xx,xx))-A-sq(x);
                auto force=[&](int i){
                    I right=(i==d?divq(t1,e,true):0);
                    I left=(i==d?0:divq(F-t0,d,true));
                    I frac=ratio((h-i)*F,(h-i)*F+i*z);
                    if(right+divq(i*x,h,true)>F/2 || high+left+up(frac,x)>F/2 || diff<=0)return 0LL;
                    return divq(W(diff)*F,up(sg,2*xx-F));
                };
                I b1=force(d),b2=force(e);
                if((b1 || b2) && block(n,d,e,ii,jj,den,bins,step,trace,h,b1,b2,cut).ok){
                    cap=cut;signedok=true;
                }
            }
        }
        if(!signedok && !bank)return res;
        if(!signedok)++res.phys;
        if(h==n){res.ok=true;return res;}
        if(bank){
            I gap=divq(bank,h,true);
            if(lo(z,z)>gap)cap=min(cap,z-downroot(W(z)*z-W(gap)*F));
        }
        if(goal==h){res.ok=cap<=cutoff;return res;}
        I forced=h==d ? bd:(h==e ? be:0LL);
        if(forced>0)cap=min(cap,ratio(h*E,forced));
        // Last short tail. All tail labels at least z-cap if tail length one;
        // otherwise one cycle containing h+1 uses kinetic energy.
        if(d<16 && n-h<d && cap<z){
            I dist=F/d-divq((d-1)*t1,d*e,true);
            I mincost=lo(lo(16*dist/(n-h),dist/(n-h)),lo(F-E,lo(z-cap,z-cap)));
            if(mincost>2*n*E){
                I bound=ratio(2*n*E,mincost);
                if(bound<F)cap=min(cap,ratio(h*E,F-bound));
            }
        }
        I drop=bank?divq(bank,h,true):F;
        auto after=[&](I b,I loss){
            return b>0 && lo(b,b)>loss ? downroot(W(b)*b-W(loss)*F):0LL;
        };
        auto sinebound=[&](int j){
            auto pos=[&](I w){I r=j*(p*I(e)*den+w)%unit;return min(r,unit-r);};
            I u=divq(W(min(pos(ii),pos(jj)))*PL,unit);
            return lo(u,F-divq(sq(u),6,true));
        };
        I fast=z-cap;
        if(h>=start+1){
            // Two adjacent preserved cuts fix the intervening mark.
            I t=max(chord/d,lo(F-E,2*sinebound(1)));
            I q=lo(lo(z,z),lo(t,t));
            assert(q>0);
            I cheap=divq(W(2*h)*E*(q+2*n*E),q,true);
            fast=max(fast,min(z,after(hist[h-2]-cheap,max(drop,drops.back()))));
            fast=max(fast,min(z,hist[h-2]-max(cap,caps.back())-cheap));
        }
        if(d>=3 && h>=start+2){
            I y=lo(F-E,sinebound(2));
            I q=2*lo(lo(z,z),lo(y,y));
            assert(q>0);
            I cheap=divq(W(2*h)*E*(q+2*n*E),q,true);
            I prior=hist[h-3]-caps[caps.size()-1]-max(cap,caps[caps.size()-2])-cheap;
            fast=max(fast,min(z,prior));
            fast=max(fast,min(z,after(hist[h-3]-cheap-caps.back(),max(drop,drops[drops.size()-2]))));
        }
        drops.push_back(drop);
        caps.push_back(cap);
        if(!step){
            hist.push_back(fast);
            if(trace)cout<<h<<" "<<z<<" "<<Z<<" "<<V<<" "<<bank<<" "<<signedok<<" "<<cap<<" "<<fast<<"\n";
            continue;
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
        auto lamof=[&](int k){
            const I scale[]={0,5,10,15,20,25,36,55,80,95,105,110,115,120,125,130,135,140,145,150,160,175};
            const I low[]={0,4,8,12,16,20,24,28,32,36,40,44,48,52,56,60,65,70,75,80,90,105};
            return d>=9?scale[k]*m:low[k]*m;
        };
        auto angular=[&](int j){
            auto pos=[&](I w){I r=j*(p*I(e)*den+w)%unit;return min(r,unit-r);};
            I u=divq(W(min(pos(ii),pos(jj)))*2*PL,j*unit);
            return lo(lo(u,u),F-divq(sq(u),12,true))*j/2;
        };
        int span=d>=16?min(7,e-d+1):3;
        if(d>=9){
            shortcost=F;
            for(int j=1;j<span;j++)shortcost=min(shortcost,lo(765*m,angular(j)));
        }
        assert(shortcost>0);
        vector<I> price(N*K,0),cost(N),brk(N),lim(N);
        for(int j=0;j<=h*bins;j++){
            I W0=I(j)*F/bins,W1=min(h*F,divq(W(j+1)*F,bins,true));
            I B=up(E,h*F-W0),energy=up(E,W1);
            I G=cap;
            if(d<16 && n-h<d && cap<z){
                I dist=F/d-divq((d-1)*t1,d*e,true);
                I mincost=lo(lo(16*dist/(n-h),dist/(n-h)),lo(F-E,lo(z-cap,z-cap)));
                if(mincost>2*n*E){
                    I bound=ratio(2*n*E,mincost);
                    if(bound<F)G=min(G,ratio(B,F-bound));
                }
            }
            if(d<16 && n-h<d && G<z){
                I dist=F;
                for(int l=1;l<=n-h;l++){
                    auto dst=[&](I w){I r=l*(p*I(e)*den+w)%unit;return min(r,unit-r);};
                    dist=min(dist,divq(W(min(dst(ii),dst(jj)))*PL,l*unit));
                }
                I s=lo(dist,F-divq(sq(dist),6,true));
                I sep=4*lo(F-E,lo(s,s));
                for(int it=0;it<4;it++){
                    I m2=lo(z-G,z-G);
                    if(m2>0 && sep>2*E){
                        I B2=lo(m2,sep-2*E);
                        if(B2>2*B && W(B)*up(m2,sep)<W(G)*(B2-2*B)) G=min(G,divq(W(B)*up(m2,sep),B2-2*B,true));
                    }
                }
            }
            if(forced>0)G=min(G,ratio(B,forced));
            I uA=divq(W(A)*W1,h*F,true);
            I x=nu ? min(F/2-nu,ratio(uA,nu)):F/2;
            I y=lo(sig,lo(nu+x,nu+x));
            if(y>uA+sq(x) && W(B)*y<W(G)*(y-uA-sq(x)))G=min(G,divq(W(B)*y,y-uA-sq(x),true));
            for(auto [b,a]:stops)if(b>energy && W(a)*B<W(G)*(b-energy))G=min(G,divq(W(a)*B,b-energy,true));
            brk[j]=max(forced,y>uA+sq(x)?F-ratio(uA+sq(x),y):0LL);
            cost[j]=B;
            lim[j]=G;
            I q=G>B?F-ratio(B,G):0;
            for(int k=0;k<K;k++){
                I lam=lamof(k);
                price[k*N+j]=min(G,max(B,G-lo(lam,q)));
            }
        }
        vector<vector<I>> next;
        vector<I> cur(N,2*F);
        for(int width=1;width<=min(d>=9?(z>=765*m?span:1):d,h-start+1);width++){
            vector<I> row(N*K);
            auto const& prev=width==1?best:series[width-2];
            for(int k=0;k<K;k++){
                I lam=lamof(k), charge=up(lam,P),mx=-8000000000000000000LL;
                for(int j=0;j<N;j++){
                    int loc=k*N+j;
                    I before=prev[width==1?j:loc];
                    if(d>=9 && width==2)before-=divq(W(lam)*lo(E,I(j)*F/bins),shortcost);
                    mx=max(mx,before);
                    row[loc]=mx+price[loc];
                    if(d>=9){
                        if(width==1 && k)continue;
                        charge=lam+divq(W(lam)*up(E,divq(W(j+1)*F,bins,true)),shortcost,true);
                    }
                    cur[j]=min(cur[j],row[loc]+charge);
                }
            }
            next.push_back(move(row));
        }
        if(h>start && den>=64 && d>=16){
            for(int j=0;j<=h*bins;j++){
                I high=lim[j];
                for(int l=0;l<=min(j,(h-1)*bins);l++){
                    I u=oldbreak[l],v=brk[j],extra=u+v-F;
                    I total=oldcost[l]+cost[j];
                    I capsum=oldmax[l]+lim[j];
                    if(high>=oldbefore[l]+capsum)continue;
                    if(extra>0){
                        auto branch=[&](I a,I b,I edge){
                            if(b<a)return divq(W(2)*total*F,a+b,true);
                            return edge+divq(W(pospart(total-lo(a,edge)))*F,b,true);
                        };
                        capsum=min(capsum,max(branch(u,v+extra,oldmax[l]),branch(v,u+extra,lim[j])));
                    }
                    high=max(high,oldbefore[l]+capsum);
                }
                cur[j]=min(cur[j],high);
            }
        }
        oldcost=move(cost);oldbreak=move(brk);oldmax=move(lim);oldbefore=best;
        for(int j=1;j<N;j++)oldbefore[j]=max(oldbefore[j],oldbefore[j-1]);
        series=move(next);best=move(cur);

        I worst=*max_element(best.begin(),best.begin()+h*bins+1);
        hist.push_back(max(fast,min(z,H-worst)));
        for(I& b:best)b=min(b,H-hist.back());
        if(trace)cout<<h<<" "<<z<<" "<<Z<<" "<<V<<" "<<bank<<" "<<signedok<<" "<<cap<<" "<<H-worst<<"\n";
    }
    assert(false);
}
int main(){
    int count;cin>>count;assert(count>0);
    for(int u=0;u<count;u++){
        Bank b;
        cin>>b.n>>b.h>>b.r>>b.z>>b.v>>b.mode>>b.full>>b.k>>b.kz;
        assert(cin && b.n==80);
        banks.push_back(b);
    }
    int n,d,e,i,j,T,bins,step,trace;
    while(cin>>n>>d>>e>>i>>j>>T>>bins>>step>>trace){
        auto r=block(n,d,e,i,j,T,bins,step,trace);
        cout<<n<<" "<<d<<" "<<e<<" "<<i<<" "<<j<<" "<<T<<" "<<r.ok<<" "<<r.start<<" "<<r.last<<" "<<r.z<<" "<<r.H<<" "<<r.Z<<" "<<r.V<<" "<<r.E<<" "<<r.phys<<endl;
    }
}
