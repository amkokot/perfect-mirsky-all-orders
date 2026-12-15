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
constexpr I m=F/1000;
struct Result{int start=0,last=0,phys=0;I z=0,H=0,Z=0,V=0,E=0;bool ok=false;};
Result block(int n,int d,int e,int ii,int jj,int den,bool coarse,int shift=0,int width=1000){
    assert(40<=n && n<=449 && 2<=d && d<=n && d<e && e<=n && d+e>n && gcd(d,e)==1);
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
    if(t0>0) f=min(f,ratio(E,t0));
    assert(E>0 && d*E<F);
    // delta = 2 pi t/e. With r>=1-E, r^-d-1 <= dE/(1-dE).
    I D=divq(W(2)*PU*t1,W(e)*F,true);
    I tau=ratio(ratio(ratio(d*f,F-d*E),2*PL/e)+(D+1)/2,F-divq(sq(D),6,true));
    I tau0=tau;
    // Reverse return at k=e-d. Distance in turns is t/e+(1-t)/d.
    I loD=lo(2*PL,t1/e+(F-t1)/d);
    I hiD=up(2*PU,divq(t0,e,true)+divq(F-t0,d,true));
    int k=e-d;
    assert(k*E<F);
    if(d>=8)tau=min(tau,ratio(ratio(k*E,F-k*E)+divq(sq(hiD),2,true),lo(loD,F-divq(sq(hiD),6,true))));
    int start=divq(PL,tau-(tau<500*m?lo(lo(tau,tau),tau)/4:0),true);
    if(e==d+1)start=max(start,d+1);
    start+=shift;
    // Bound the loss by support variation or by the variance of angular gaps.
    I H=F-(d-1)*E-max(divq(min(n,start+width)*sq(tau),2*d,true),divq(sq(D),2,true));
    I extra=pospart(min(n,start+width)*tau0-PL);
    I drop=up(tau0,root(W(PU)*extra));
    I bound=max(up(tau0,D),divq(drop,d,true)+divq(sq(tau0),2,true));
    H=max(H,F-(d-1)*E-bound);
    Result res;res.start=start;res.H=H;res.E=E;
    if(start>n){res.ok=true;return res;}
    if(start<12 || H<700*m)return res;
    I chord=lo(lo(2*PL,F-ratio(1,e)),lo(F-E,F-divq(sq(PU),6*d*d,true)));
    I zz=divq(W(4)*lo(lo(F-E,F-E),F-ratio(2,e))*F,2*d*E);
    if(d==2)zz=divq(W(lo(lo(F-2*E,2*PL/e),F-divq(sq(D),6,true)))*F,2*f);
    zz=min(zz,1000*F);
    I D0=lo(2*PL,t0)/e,sn=lo(D0,F-divq(sq(D),6,true));
    // A nonzero goal tests a putative large gap with the existing floors.
    // These inner runs never start another conditional test.
    vector<I> initial(start,H),lim(n+1,F);
    auto run=[&](auto &run, int goal,I threshold,vector<I>& prior)->I{
        vector<I> hist(start,H);
        const int N=(n<=60||d==2)?256:d<=10?128:64;
        vector<I> best(N);
        vector<I> Mlist;
        if(!coarse && den>=16 && n<=90)for(I r:{1,2,3,4,6,8,11,15,20,28})Mlist.push_back(divq(W(r)*n*E,16,true));
        vector<vector<I>> series(Mlist.size(),vector<I>(N,F));
        I a0=lo(H,H),LL=start*H,QQ=start*ratio(F,H),LL2=start*a0,QQ2=start*ratio(F,a0);
        for(int h=start;h<=(goal?goal:n);h++){
            if(goal)hist.back()=max(hist.back(),prior[h-1]);
            I z=hist.back();res.last=h;res.z=z;
            if(h*z<5*F && (z<5*m||h<n))return -1;
            I L=h*F,Q=L,T=h*h*F,L2=L,Q2=L,Z=F;
            // Reciprocal moments via the linear bound or a suffix of floors.
            if(coarse){
                if(h>start){LL+=z;QQ+=ratio(F,z);LL2+=lo(z,z);QQ2+=ratio(F,lo(z,z));}
                L=LL;L2=LL2;
                T+=h*(LL+QQ-2*h*F);Z+=divq(LL2+QQ2-2*h*F,h,true);
            }else for(auto it=hist.rbegin();it!=hist.rend();++it){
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
            // Circular supporting line at slope at most pi/(h z).
            if(h==n && h*z<5*F){
                 I b=min(nu,divq(W(690*m)*(F+(h-1)*z),2*PU));
                 if(lo(2*nu,b)>A+up(1084*m,sq(b)))return 0;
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
                }
            }
            // Chord comparison in normalized coordinates. gap is in squared radii.
            I gap=0;
            I cost=3600*m+up(180*m,V)*h;
            if(zz>2*F && V<=1400*m && Z<=1165*m && lo(zz,zz-1200*m)>=11*cost){
              I v=cost, w=lo(zz,zz-1200*m);
              I bonus=10*F+up(6900*m,sq(ratio(2*h*d*E,chord)))+up((2000+560*h)*m,ratio(v,w-v));
              auto single=[&](I R,I Z,I V){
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
                 return false;
              };
              auto fits=[&](){
                 I R=h*lo(z,z);
                 if(single(R,Z,V))return true;
                 if(coarse)return false;
                 // Fix the total square mass. A suffix of floors maximizes the reciprocal sum.
                 I A=h*F,B=h*F,Y=F;
                 for(auto it=hist.rbegin();it!=hist.rend();++it){
                     I t=lo(*it,*it),D=A-F+t;
                     B+=ratio(F,t)-F;
                     I G=divq(W(D)*B,W(h)*h*F,true);
                     if(!single(divq(W(R)*h*F,A),max(Y,G),ratio(h*F,D)))return false;
                     A=D;Y=G;
                 }
                 return true;
              };
              if(fits())gap=divq(bonus+22*(Z-F),h,true);
            }
            bool excluded=signedok||gap;
            if(gap && lo(z,z)>gap)cap=min(cap,z-downroot(W(z)*z-W(gap)*F));
            if(gap && Z<=1040*m){
              I v=3600*m+up(225*m,V)*h,w=lo(zz,zz-1200*m);
              if(w>=11*v){
                I ff=ratio(v,w-v);
                I a=up(8600*m,sq(ratio(2*h*d*E,chord)))+up(560*h*m,ff);
                if(a<4*F){
                  for(I y:{100*m,200*m,300*m,480*m}){
                    I price=up(sq(PU),F+up(300*m,ff))+up(ratio(10300*m,y),Z-F);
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
                for(int t=0;t<3;t++){
                   I cgoal=run(run,h,cut,mid);
                   if(cgoal>=0){
                     cap=min(cap,max(cgoal,cut));excluded=true;
                     cond=max(cond,min(z-cut,mid.back()-cgoal));
                     if(h==n || cgoal<=cut)break;
                   }
                }
                if(h==n||d<=10)break;
              }
            }
            if(!goal&&!excluded)return -1;
            if(!goal&&h==n)return 0;
            if(!goal)lim[h]=cap; else cap=min(cap,lim[h]);
            I cutfloor=max(cond,z-cap);
            if(coarse){hist.push_back(cutfloor);continue;}
            // Half gaps have sum pi, squared sum at most pi*tau.
            I var=pospart(up(PU,tau)-lo(PL,PL)/h);
            // Relative variation
            I vr=ratio(divq(T-h*h*F,h*h,true),L/h);
            I center=pospart(PL-root(W(h)*vr*var));
            vector<pair<I,I>> stops;
            for(I s=3*F/h;s<=12*F/h;s+=F/h/2){
                I dev=max(abs(PL-h*s),abs(PU-h*s));
                I ov=pospart(PU-h*s+root(W(dev)*dev+W(h)*var*F)+1)/2;
                I wt=pospart(center-ov);
                I gain=pospart(lo(sn,wt)-h*divq(sq(D),2,true));
                I B=lo(F-d*E,gain)/d;
                I a=ratio(F,F-divq(sq(s),2,true))-F;
                stops.emplace_back(B,a);
            }

            I forced=0, flux=E*h;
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
            I mx=0;
            vector<I> seq(Mlist.size());

            for(int j=0;j<N&&j*n<=h*N;j++){
               I W0=I(j)*n*F/N,W1=min(h*F,divq(W(j+1)*n*F,N,true));
               I B=up(E,h*F-W0),energy=up(E,W1);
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
               if(prob>0)G=min(G,ratio(min(B,flux),prob));
               for(auto [b,a]:stops)if(b>energy)G=min(G,ratio(up(a,B),b-energy+up(a,B)));
               // Prefix maximum over the preceding nondecreasing state.
               mx=max(mx,best[j]);I entry=min(H-z,mx);best[j]=entry+G;
               // Optional simultaneous charge for adjacent broken cuts.
               for(size_t k=0;k<Mlist.size();k++){
                 I M=Mlist[k], half=(M+1)/2;
                 seq[k]=max(seq[k],series[k][j]);
                 I term=up(G,pospart(F+ratio(B,M)-2*prob));
                 series[k][j]=min(seq[k],entry+half)+term+half;
                 best[j]=min(best[j],series[k][j]);
               }

            }
            for(int j=h*N/n+1;j<N;j++){best[j]=0;for(auto& x:series)x[j]=0;}
            hist.push_back(min(z,max(cutfloor,H-*max_element(best.begin(),best.end()))));

        }
        assert(false);
    };
    res.ok=(run(run,0,0,initial)==0);
    return res;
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
            if(!x.ok)break;
        }
    }
    if(x.ok){
        assert(x.start>n||x.last==n);
        leaves++;fine+=!fast;
        return true;
    }
    if(T>=(n<=90?4096:512)){
        cout<<"OPEN "<<n<<" "<<d<<" "<<e<<" "<<i<<" "<<x.start<<" "<<x.last<<" "<<x.z<<" "<<x.Z<<" "<<x.V<<endl;
        return false;
    }
    return cover(n,d,e,2*i,T*2)&&cover(n,d,e,2*i+1,T*2);
}
int main(){
    int n,d,e,count=0,passed=0;
    while(cin>>n>>d>>e){count++;passed+=cover(n,d,e);}
    assert(cin.eof()&&count>0);
    cout<<"TOTAL "<<count<<" "<<passed<<" "<<leaves<<" "<<fine<<endl;
}
