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

// Prefix with one missing source and one missing arrival.


// H(T)-r H(B) for a decreasing box. Exact sufficient, never necessary.
bool turnBox(const vector<I>& low,const vector<I>& high,I T,I B,I E){
    int h=low.size();
    if(h<3 || low.back()<5*F/1000 || B<0 || T<=B || T>PL)return false;
    for(int k=0;k<h;k++){
        if(k){assert(high[k]<=high[k-1] && low[k]<=low[k-1]);}
        if(low[k]>high[k])return true;
    }
    for(int j=h;j>=0;--j){
        I L=0,Q=0,Q0=0,min2=F,z=0;
        for(int k=0;k<h;k++){
            I a=k<j?high[k]:low[k];
            L+=a;Q0+=divq(W(F)*F,a);
            if(k==h-1){z=a;break;}
            Q+=ratio(F,a);min2=a;
        }
        I budget=up(E,L)+divq(W(sq(B))*(F-E),2*Q0,true);
        I cap=7*min2/10;
        auto debit=[](I y){return F+divq(y,12,true)+divq(sq(y),20,true);};
        auto branch=[&](auto&& self,I left,I right,int depth)->bool{
            I u=(left+right)/2;
            I s=min(cap,ratio(T-u,Q));
            // rest loss >= s(T-x)-s^2 Q debit/2
            I cost=divq(up(up(sq(s),Q),debit(sq(ratio(s,min2)))),2,true);
            auto lower=[&](I x){
                I fall=lo(x,x)/2;
                I x2=sq(x);
                fall-=divq(up(sq(x2),F-lo(lo(x,x),F-divq(x2,56,true))/30),24,true);
                return lo(z,pospart(fall))+lo(s,T-x);
            };
            // linear interpolation with second derivative <= z
            I req=budget+cost+divq(up(z,sq(right-left)),8,true);
            if(min(lower(left),lower(right))>req)return true;
            if(!depth)return false;
            return self(self,left,u,depth-1) && self(self,u,right,depth-1);
        };
        if(!branch(branch,0,T,10))return false;
    }
    return true;
}
I endpoint(const vector<I>& hist,const vector<I>& caps,int start,I nu,I E,bool full){
    int h=hist.size();
    if(h<16 || !nu || hist.back()<5*F/1000 || hist.back()>600*F/1000)return F;
    vector<I> low=hist,high(h,F);
    for(int k=h-2;k>=0;k--)low[k]=max(low[k],low[k+1]);
    I base=lo(2*PL,nu);
    I price=F;
    for(int i=10;i>=0;i--){
        if(full && i!=10)break;
        I B=(PL-base)*i/10,T=base+B;
        I G=h*E+divq(sq(B),2*h,true);
        if(turnBox(low,high,T,B,E)){price=G;continue;}
        if(!full || h-start!=int(caps.size()))break;
        bool pass=true;
        for(I x=low.back();x<F;){
            I y=min(F,x+max(5*F/1000,x/5));
            low=hist;low.back()=x;high.back()=y;
            for(int k=h-2;k>=0;k--){
                low[k]=max(low[k],low[k+1]);
                high[k]=k+1<start?F:min(F,high[k+1]+caps[k+1-start]);
            }
            if(!turnBox(low,high,T,B,E)){pass=false;break;}
            x=y;
        }
        if(pass)price=G;
        break;
    }
    return price;
}

I onward(const vector<I>& hist,const vector<I>& caps,int start,I nu,I E,I previous,I gap){
    int h=hist.size();
    if(h<15 || !nu || hist.back()<=5*F/1000 || hist.back()>610*F/1000 || h-start!=int(caps.size()))return previous;
    I base=lo(2*PL,nu);
    I target=previous+90*F/1000;
    for(I x=hist.back();x<F && x-gap<target;){
        I y=min(F,x+max(5*F/1000,x/13));
        vector<I> low=hist,high(h,F);
        low.back()=x;high.back()=y;
        I total=y,Q=divq(W(F)*F,y);
        for(int k=h-2;k>=0;k--){
            low[k]=max(low[k],low[k+1]);
            high[k]=k+1<start?F:min(F,high[k+1]+caps[k+1-start]);
            total+=high[k];Q+=divq(W(F)*F,high[k]);
        }
        I limit=gap;
        for(int i=20;i>=0;i--){
            I B=(PL-base)*i/20,T=base+B;
            I G=up(E,total)+divq(W(sq(B))*(F-E),2*Q,true);
            if(G>=limit)continue;
            if(turnBox(low,high,T,B,E)){limit=G;if(x-limit>=target)break;}
            else break;
        }
        target=min(target,x-limit);
        if(target<=previous)return previous;
        x=y;
    }
    return min(target,F-gap);
}

#include <array>
int detail=0;
struct Dual{
    static constexpr int N=128;
    using Vec=array<I,N>;
    vector<Vec> lines;
    int n;
    Vec L{},H{};
    void bound(int k,I a,I b){assert(0<k && k<=n);L[k]=a;H[k]=b;}
    Vec &line(I cost=0){
        auto &v=lines.emplace_back(Vec{});v[0]=cost;return v;
    }
    bool prove(){
        for(int i=1;i<=n;i++){
            if(L[i]>H[i])return true;
            assert(L[i]>=0 && H[i]<=F);
            line(-H[i])[i]=F;
        }
        int m=lines.size();
        static double t[130][130],cost[5000],reduced[5000],y[130];
        static int nz[5000],id[5000][130];static double val[5000][130];
        assert(m+n+1<5000);
        for(int i=1;i<=n+1;i++){
            fill_n(t[i]+1,n+1,0.0);t[i][i]=1;
        }
        int row[130];
        for(int j=0;j<m;j++){
            auto &v=lines[j];
            W c=W(v[0])*F;
            int a=0;
            for(int i=1;i<=n;i++)if(v[i]){
                c+=W(v[i])*L[i];
                id[j][a]=i;val[j][a++]=-double(v[i])/F;
            }
            nz[j]=a;
            cost[j]=reduced[j]=double(c)/F/F;
            for(int i=1;i<=n;i++)if(v[i]<0)c+=W(v[i])*(H[i]-L[i]);
            if(c>0)return true;

        }
        for(int i=1;i<=n+1;i++){
            row[i]=m+i;
            t[i][0]=i==n+1?1.0:1e-8*(1+.013*i);
            reduced[m+i]=0.0;
        }
        for(int iter=0;iter<500;iter++){
            if(reduced[m+n+1]<-1.e-7){
                array<W,N> sum{};
                for(int i=1;i<=n+1;i++)if(row[i]<m){
                    double x=t[i][0];
                    if(!(x>0 && x<2))continue;
                    I y=I(x*1.e10);
                    for(int k=0;k<=n;k++)sum[k]+=W(y)*lines[row[i]][k];
                }
                W cert=sum[0]*F;
                for(int k=1;k<=n;k++)cert+=sum[k]*(sum[k]<0?H[k]:L[k]);
                if(cert>0)return true;
            }
            int q=0;
            for(int j=1;j<m;j++)if(reduced[j]>reduced[q])q=j;
            for(int j=m+1;j<=m+n+1;j++)if(reduced[j]>reduced[q])q=j;
            if(reduced[q]<=1.e-10){
                if(detail){
                    for(int i=1;i<=n;i++)cerr<<L[i]/1e12-reduced[m+i]<<" ";detail=0;
                    cerr<<endl;
                }
                return false;
            }
            int k=-1;
            for(int i=1;i<=n+1;i++){
                double a;
                if(q<m){
                    a=t[i][n+1];
                    for(int j=0;j<nz[q];j++)a+=t[i][id[q][j]]*val[q][j];
                }else a=t[i][q-m];
                y[i]=a;
                if(a>1.e-10 && (k<0 || t[i][0]*y[k]<t[k][0]*a))k=i;
            }
            if(k<0)return false;
            double v=1/y[k];
            for(int j=0;j<=n+1;j++)t[k][j]*=v;
            double step=reduced[q];
            for(int i=1;i<=n+1;i++)if(i!=k && abs(y[i])>1.e-13){
                double a=y[i];for(int j=0;j<=n+1;j++)t[i][j]-=a*t[k][j];
            }
            for(int j=1;j<=n+1;j++)reduced[m+j]-=step*t[k][j];
            for(int i=0;i<m;i++){
                double a=cost[i]+reduced[m+n+1];
                for(int j=0;j<nz[i];j++)a+=val[i][j]*reduced[m+id[i][j]];
                reduced[i]=a;
            }
            row[k]=q;
            for(int i=1;i<=n+1;i++)reduced[row[i]]=0.0;
        }
        return false;
    }
};

struct Flow{
    static constexpr int N=22;
    I a[N]{},u[N]{},g[N]{},G[N]{},r[N]{},R[N]{},b[N]{},p[N]{};
};
I guard392(int ii,int jj,int den,I E,I gap,const I* a,I R){
        const I m=F/1000;
        if(gap<170*m)return R;
        static const int tab[][30]={{274,366,81,1000,990,980,970,960,950,940,850,850,750,660,57,54,48,28,1,1,1,1,1,1,1,1,1,1,1,1},{274,366,81,1000,990,980,970,960,950,940,920,920,820,720,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1},{274,366,81,1000,990,980,970,960,950,940,920,920,850,800,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1},{366,401,87,1000,990,980,970,960,950,940,850,850,750,660,73,70,67,65,63,61,60,58,54,52,49,46,42,35,1,1},{366,401,87,1000,990,980,970,960,950,940,920,920,820,720,66,62,59,55,45,31,1,1,1,1,1,1,1,1,1,1},{366,401,87,1000,990,980,970,960,950,940,920,920,850,800,60,50,1,1,1,1,1,1,1,1,1,1,1,1,1,1},{401,426,93,1000,990,980,970,960,950,940,850,850,750,660,86,84,82,79,76,75,73,73,71,70,69,68,66,64,62,59},{401,426,93,1000,990,980,970,960,950,940,920,920,820,720,82,78,74,72,69,67,66,65,62,60,58,53,49,45,39,19},{401,426,93,1000,990,980,970,960,950,940,920,920,850,800,79,76,72,68,63,57,51,45,6,2,2,1,1,1,1,1},{426,440,96,1000,990,980,970,960,950,940,850,850,750,660,91,89,87,86,83,81,80,79,77,77,76,75,73,72,70,69},{426,440,96,1000,990,980,970,960,950,940,920,920,820,720,88,85,82,79,77,75,73,72,70,69,68,66,64,60,56,53},{426,440,96,1000,990,980,970,960,950,940,920,920,850,800,85,83,80,78,74,72,69,67,60,58,55,49,20,17,15,14},{440,460,98,1000,990,980,970,960,950,940,850,850,750,660,95,93,92,90,88,86,85,84,82,82,81,79,78,76,75,73},{440,460,98,1000,990,980,970,960,950,940,920,920,820,720,92,90,88,84,82,80,78,77,75,74,73,71,67,62,59,56},{440,460,98,1000,990,980,970,960,950,940,920,920,850,800,90,87,85,81,78,74,71,69,64,60,57,51,20,17,15,14},{460,488,97,1000,990,980,970,960,950,940,850,850,750,660,93,91,89,87,85,83,82,81,79,78,78,76,75,73,72,70},{460,488,97,1000,990,980,970,960,950,940,920,920,820,720,90,87,84,81,78,76,75,74,72,71,70,68,64,60,56,53},{460,488,97,1000,990,980,970,960,950,940,920,920,850,800,87,84,82,79,75,72,69,65,61,57,53,48,20,17,15,14}};
        const int cuts[]={170,180,190,200,210,218,225,230,240,245,250,260,270,280,290,300};
        for(auto &row:tab){
            if(ii*1024<row[0]*den || jj*1024>row[1]*den || E>row[2]*(F/10000))continue;
            bool ok=true;for(int j=0;j<11;j++)if(a[j]<row[3+j]*m)ok=false;
            if(ok)for(int j=0;j<16;j++)if(gap>=cuts[j]*m && row[14+j]<=110)R=min(R,row[14+j]*m);
        }
        return R;
}
struct Sieve{

    int n,start,p,e,d,ii,jj,den;
    I E,dis[22]{};
    int left=0,mode=0;
    I disk=0,vertex=0,deficit[22]{},decay[22]{},slope[22]{},gapA[22]{};
    void exits(I H){
        int h=start;
        if(h>=n)return;
        disk=vertex=H;
        if(h==d){
            I r=F;bool good=true;
            I cut[22]={};
            for(int j=1;j<h;j++){
                r=lo(r,F-E);
                I u=root(W(2)*(F-r)*F);
                cut[j]=ratio(u,F-divq(F-r,3,true));
                if(cut[j]>=F/2)good=false;
                for(int l=1;l<=j;l++)if(lo(2*PL,dis[l])<=cut[j]+cut[j-l])good=false;
            }
            if(good)vertex=max(vertex,r);
        }
        I unit=I(d)*e*den,r=F,L=2*PL/h;
        for(int k=1;k<=n;k++){
            r=lo(r,F-E);
            I q=k*(p*I(e)*den+ii)%unit,u=q+k*(jj-ii);
            if(u>=unit || !q || (2*q<unit && 2*u>unit))continue;
            I x=divq(W(2)*PL*min(q,unit-u),unit),y=divq(W(2)*PU*max(min(q,unit-q),min(u,unit-u)),unit,true);
            if(x<F/100 || y>F || r<F/2)continue;
            I X=lo(x,x),Y=sq(y);
            I sn=lo(x,F-divq(sq(x),6,true)+lo(lo(X,X),F-divq(sq(x),42,true))/120);
            I cs=F-divq(Y,2,true)+lo(lo(lo(y,y),lo(y,y)),F-divq(Y,30,true))/24;
            I tau=ratio(ratio(F,r)-cs,sn);
            if(tau>400*F/1000)continue;
            I t=lo(tau,tau),T=sq(tau);
            I eta=tau-lo(lo(tau,t),F/3-divq(T,5,true)+lo(lo(t,t),F/7-divq(T,9,true)));
            I S=pospart(2*h*eta-2*PL);
            if(S>=h*tau)continue;
            I A=up(tau,S)-lo(S,S)/(2*h);
            I sqr=lo(L,L)-divq(2*(h-1)*A,h,true);
            if(sqr<=0)continue;
            I Z=divq(h*(L-downroot(W(sqr)*F)),h-1,true);
            if(Z>=2*(tau-divq(up(tau,T),3,true)))continue;
            gapA[k]=pospart(x-eta);
            if(A<F/20){
                I drop=0;
                for(int l=1;l<h;l++){
                    I v=divq(l*S,h,true)+root(W(2)*A*F*l*(h-l)/h+1);
                    v=min(v,l*tau);
                    drop=max(drop,up(tau,v)-lo(v,v)/(2*l));
                }
                vertex=max(vertex,F-drop);
            }
            slope[k]=root(W(F+T)*F);
            deficit[k]=max(1LL,up(up(y,F+T),Z));
            if(k>1){
                I b0=PL/h;
                I theta=divq(W(lo(b0,F-divq(sq(b0),6,true)))*F,F-lo(lo(b0,b0),F-divq(sq(b0),12,true))/2);
                
                I top=cs+lo(sn,theta);
                if(top>F){
                    I L=0,U=F;
                    while(U-L>1){
                        I v=(U+L)/2,R=F;
                        for(int j=0;j<k;j++)R=lo(R,v);
                        if(lo(R,top)>=F)U=v;else L=v;
                    }
                    decay[k]=U;
                }else decay[k]=F;
            I maxsin=up(y,F-lo(lo(y,y),F-divq(Y,20,true))/6);
            I qmax=F;for(int l=0;l<k;l++)qmax=up(qmax,decay[k]);
            I width=pospart(L-root(W(2)*A*F));
            I boost=F+lo(width,width)/12;
            deficit[k]=max(1LL,ratio(up(up(up(maxsin,qmax),F+T),Z),boost));
            }else decay[k]=F;
            I maxsin=up(y,F-lo(lo(y,y),F-divq(Y,20,true))/6);
            I qmax=F;for(int l=0;l<k;l++)qmax=up(qmax,decay[k]);
            I width=pospart(L-root(W(2)*A*F));
            I boost=F+lo(width,width)/12;
            deficit[k]=max(1LL,ratio(up(up(up(maxsin,qmax),F+T),Z),boost));
        }
    }
    void restrictExit(I a,I z,I &P,I &R){
        if(z>=vertex)return;
        for(int k=2;k<=n;k++)if(deficit[k]){
            I disk=max(this->disk,divq(W(a)*F,slope[k]));
            I loss=up(disk,deficit[k]);
            I power[22];power[0]=F;
            for(int i=1;i<k;i++)power[i]=up(power[i-1],decay[k]);
            if(disk<=loss+up(z,power[k-1]))continue;
            I l=0,h=F;
            while(h-l>1){
                I v=(l+h)/2,t=v,total=0;
                for(int j=k-1;j>=0;j--){
                    total+=lo(t,pospart(disk-up(z,power[j])));
                    t=lo(t,F-v);
                }
                if(total>=loss)h=v;else l=v;
            }
            P=min(P,h);
            I q=0,r=F;
            for(int j=0;j<k;j++){q+=r;r=lo(r,F-h);}
            R=min(R,ratio(loss,q)+up(h,F-disk));
        }

        for(int k=1;k<=n;k++)if(deficit[k]){
            I disk=max(this->disk,divq(W(a)*F,slope[k]));
            I loss=up(disk,deficit[k]);
            if(loss>=disk-z)continue;
            I U=ratio(loss,disk-z);
            I l=0,h=F;
            while(h-l>1){
                I v=(l+h)/2,t=F;
                for(int j=0;j<k;j++)t=up(t,F-v);
                if(t<=F-U)h=v;else l=v;
            }
            P=min(P,h);
            R=min(R,up(F-z,h));
        }
    }
    
    
// Eliminate implausible high penultimate radii via sharp upper boxes.
    void sharpen(Flow &f){
        for(int h=n;h>=max(start,n-2);h--){
            if(h<n && f.G[h]<150*F/1000)continue;
            for(int i=n-1;i>=1;i--)f.u[i]=min(f.u[i],f.u[i+1]+f.G[i]);
            vector<I> low(f.a+1,f.a+h+1),high(f.u+1,f.u+h+1);
            I base=lo(2*PL,dis[h]);
            if(!base)continue;
            I cut=f.u[h];
            for(int j=0;j<5;j++){
                I margin=h==n ? (40+10*j)*F/1000:(160+45*j)*F/1000;
                I z=(h==n?0:f.u[h+1])+margin;
                if(z>=cut)break;
                for(int i=h;i>=1;i--)low[i-1]=max(f.a[i],i<h?low[i]:z);
                if(low.back()<5*F/1000)continue;
                int t=10;
                if(h<n)while(t>=0 && h*E+divq(sq((PL-base)*t/10),2*h,true)>margin)--t;
                if(t<0)continue;
                I B=(PL-base)*t/10;
                if(turnBox(low,high,base+B,B,E)){cut=z;break;}
            }
            f.u[h]=min(f.u[h],cut);
        }
    }

    bool guard613(const Flow& f,I &cap,I *lines=nullptr){
        auto &[a,u,g,G,r,R,b,w]=f;
        cap=F;
        const int L[]={1000,987,975,963,951,939,837,837,837,837,837,650};
        for(int i=1;i<=12;i++)if(a[i]<L[i-1]*(F/1000))return false;
        const int table[][11]={
{0,5,257,1013,1013,1013,1024,1715,1930,2165,2852},
{5,10,254,1823,2044,2286,2970,2629,3014,3444,4810},
{10,15,250,2721,3123,3570,4911,3614,4140,4726,6694},
{15,20,245,3670,4223,4840,6754,4624,5280,5987,8466},
{20,30,235,4729,5354,6136,8465,6652,7510,8374,11732},
{30,40,208,6647,7414,8434,11214,8454,9161,10355,13787},
{40,50,180,8131,9172,10263,12889,9791,10608,11901,14818},
{50,60,158,9333,10617,11666,13936,10990,11968,13172,15423},
{60,70,126,10786,11971,12866,14114,11717,13211,14168,15060},
{70,80,95,12314,13358,13690,14079,13243,14167,14618,14618},
{80,90,73,13679,13994,14185,14185,14503,14503,14503,14503},
        {90,100,0,14520,14520,14520,14520,14520,14520,14520,14520}
        };
        if(E>121*F/10000)return false;
        cap=-1;
        if(lines)fill_n(lines,8,-2*F);
        I delta=2*PL*(ii)/(66*den);
        for(auto &row:table){
            I low=row[0]*(F/100),high=row[1]*(F/100);
            if(low>w[12] || high<b[12])continue;
            I t=row[2]*(F/1000),db=0;
            if(t){
                assert(t>505*F/10000 && delta<t);
                I prior=121*F/10000+lo(9879*F/10000,lo(t-505*F/10000,t-505*F/10000)/2);
                I bill=E+up(F-E,divq(sq(t-delta),2,true));
                if(prior>=bill)db=10*(prior-bill);
                else db=-12*(bill-prior);
            }else db=12*(121*F/10000-E);
            I q[2][4],mx[2]={-F,-F};
            for(int j=0;j<2;j++)for(int k=0;k<4;k++){
                I P=j?high:low;
                q[j][k]=row[3+j*4+k]*(F/100000)-db-lo(P,k*(g[12]+g[13])+max(0,k-1)*g[14]);
                mx[j]=max(mx[j],q[j][k]-lo(P,g[12]));
            }
            if(max(mx[0],mx[1])<0)continue;
            I top=high;
            if(mx[1]<0)top=low+divq(W(high-low)*mx[0],mx[0]-mx[1],true);
            if(top<b[12])continue;
            cap=max(cap,top);
            if(!lines)continue;
            I loc[8];fill_n(loc,8,2*F);
            for(int pc:{0,10,20,30,40,50,60,70}){
                I z=pc*(F/100);
                I v[2]={-2*F,-2*F};
                for(int j=0;j<2;j++){
                    I P=j?high:low;
                    for(int k=0;k<4;k++){
                        I val=row[3+j*4+k]*(F/100000)-db;
                        I debit=lo(P,(k+1)*g[12]+k*g[13]+max(0,k-1)*g[14]);
                        v[j]=max(v[j],val-lo(z,debit));
                    }
                    v[j]=ratio(pospart(v[j]),F-z);
                }
                for(int l=0;l<8;l++)loc[l]=min(loc[l],max(v[0]-low*l/25,v[1]-high*l/25));
            }
            for(int l=0;l<8;l++)lines[l]=max(lines[l],loc[l]);
        }
        return cap<b[12];
    }
    bool guard608(const Flow& f,I &cap,I *lines=nullptr){
        auto &[a,u,g,G,r,R,b,w]=f;
        cap=F;
        const int L[]={1000,987,975,963,951,939,837,837,837,837,837};
        for(int i=1;i<=11;i++)if(a[i]<L[i-1]*(F/1000))return false;
        const int table[][11]={
{0,5,282,801,801,801,871,1289,1562,1840,3026},
{5,10,279,1386,1662,1930,3117,1967,2539,3108,5226},
{10,15,276,2033,2614,3167,5273,2690,3594,4446,7337},
{15,20,272,2737,3663,4481,7343,3459,4709,5814,9348},
{20,30,260,3520,4826,5802,9212,5004,6969,8446,12878},
{30,40,248,5053,6905,8209,12448,6551,9155,10918,15786},
{40,50,215,6817,8567,9829,14035,8257,10563,12149,16547},
{50,60,158,8387,9369,10136,13515,9483,10690,11604,14874},
{60,70,126,9413,10201,10852,13460,10423,11271,12013,14325},
{70,80,95,10625,11228,11677,13220,11130,11850,12343,13712},
{80,90,73,11611,12062,12357,13171,13461,13461,12907,13461},
        {90,100,0,13310,13310,13310,13310,13310,13310,13310,13310}
        };
        if(E>121*F/10000)return false;
        cap=-1;
        if(lines)fill_n(lines,8,-2*F);
        I delta=2*PL*(den-jj)/(66*den);
        for(auto &row:table){
            I low=row[0]*(F/100),high=row[1]*(F/100);
            if(low>w[11] || high<b[11])continue;
            I t=row[2]*(F/1000),db=0;
            if(t){
                assert(t>445*F/10000 && delta<t);
                I prior=121*F/10000+lo(9879*F/10000,lo(t-445*F/10000,t-445*F/10000)/2);
                I bill=E+up(F-E,divq(sq(t-delta),2,true));
                if(prior>=bill)db=10*(prior-bill);
                else if(delta<445*F/10000)db=0;
                else db=0;
            }else db=11*(121*F/10000-E);
            I q[2][4],mx[2]={-F,-F};
            for(int j=0;j<2;j++)for(int k=0;k<4;k++){
                I P=j?high:low;
                q[j][k]=row[3+j*4+k]*(F/100000)-db-lo(P,k*(g[11]+g[12])+max(0,k-1)*g[13]);
                mx[j]=max(mx[j],q[j][k]-lo(P,g[11]));
            }
            if(max(mx[0],mx[1])<0)continue;
            I top=high;
            if(mx[1]<0)top=low+divq(W(high-low)*mx[0],mx[0]-mx[1],true);
            if(top<b[11])continue;
            cap=max(cap,top);
            if(!lines)continue;
            I loc[8];fill_n(loc,8,2*F);
            for(int pc:{0,10,20,30,40,50,60,70}){
                I z=pc*(F/100);
                I v[2]={-2*F,-2*F};
                for(int j=0;j<2;j++){
                    I P=j?high:low;
                    for(int k=0;k<4;k++){
                        I val=row[3+j*4+k]*(F/100000)-db;
                        I debit=lo(P,(k+1)*g[11]+k*g[12]+max(0,k-1)*g[13]);
                        v[j]=max(v[j],val-lo(z,debit));
                    }
                    v[j]=ratio(pospart(v[j]),F-z);
                }
                for(int l=0;l<8;l++)loc[l]=min(loc[l],max(v[0]-low*l/25,v[1]-high*l/25));
            }
            for(int l=0;l<8;l++)lines[l]=max(lines[l],loc[l]);
        }
        return cap<b[11];
    }
    bool joint(const Flow& f){
        auto &[a,u,g,G,r,R,b,w]=f;
        assert(start>=9 && n<=19);
        int count=n-start;
        static Dual lp;lp.lines.clear();
        lp.n=4*count+1;
        auto rad=[&](int i){return i-start+1;};
        auto prob=[&](int i){return rad(i)+count+1;};
        auto flux=[&](int i){return prob(i)+count;};
        auto jump=[&](int i){return flux(i)+count;};
        int arcs[22][22]{};
        int stops[13]={0},m0=0;
        for(int i=start;i<=n;i++)stops[++m0]=i;
        for(int i=0;i<m0;i++)for(int j=i+1;j<=m0;j++){
            arcs[i][j]=++lp.n;
            lp.bound(lp.n,0,F);
        }
        for(int i=start;i<=n;i++){
            lp.bound(rad(i),a[i],u[i]);
            if(i==n)break;
            lp.bound(prob(i),b[i],w[i]);lp.bound(flux(i),r[i],R[i]);
            lp.bound(jump(i),0,F);
            auto &v=lp.line(-G[i]);v[rad(i)]=F;v[rad(i+1)]=-F;
            auto &z=lp.line(g[i]);z[rad(i)]=-F;z[rad(i+1)]=F;
            if(i+1<n){
                auto &z=lp.line(F);
                z[jump(i)]=F;z[prob(i)]=-F;z[prob(i+1)]=-F;z[arcs[i-start+1][i-start+2]]=-F;
                for(int l=0;l<=1;l++){
                    auto &v=lp.line();v[jump(i)]=F;v[prob(i+l)]=-F;
                }
            }
            for(int k=0;k<8;k++){
                if(i==start && k&4)continue;
                if(i+1>=n && k&2)continue;
                // x_i >= 0 charges a skip at cut i, when both i and i+1 break
                auto &l=lp.line();
                l[flux(i)]=-F;
                if(i+1<n){
                    if(k&2){
                        l[jump(i)]=G[i+1];
                        I t=min(w[i],w[i+1]);
                        l[rad(i+1)]+=t;l[rad(i+2)]-=t;l[0]-=up(G[i+1],t);
                    }else l[jump(i)]=g[i+1];
                }
                if(i>start){
                    I t=(k&4)?G[i-1]:g[i-1];
                    l[arcs[i-start][i-start+1]]=t;l[0]-=t;l[prob(i-1)]+=t;l[prob(i)]+=t;l[jump(i-1)]-=t;
                    if(k&4){
                        I s=min(w[i-1],w[i]);
                        l[rad(i-1)]+=s;l[rad(i)]-=s;l[0]-=up(s,t);
                    }
                }
                if(k&1){
                    l[prob(i)]+=G[i];
                    l[rad(i)]+=w[i];l[rad(i+1)]-=w[i];
                    l[0]-=up(w[i],G[i]);
                }else{
                    l[prob(i)]+=g[i];
                    l[rad(i)]+=b[i];l[rad(i+1)]-=b[i];
                    l[0]-=up(b[i],g[i]);
                }
            }
        }
        if(start<=n-4 && n==17 && d==9 && e==13 && 1024*ii>=327*den && 1024*jj<=438*den && E<=8*(F/1000)){
            int h=n-4;
            I K=383*(F/1000);
            I z=a[h+1],Z=u[h+1],l=g[h],L=G[h];
            for(int i=0;i<5 && z>=F/20;i++){
                I q=pospart(K-ratio(R[h],z));
                I v=F-q/4;
                K=lo(954*(F/1000),min(580*(F/1000),F-up(598*(F/1000),sq(sq(v)))));
            }
            if(l+z>0){
                {
                    I D=g[h-1]+g[h+1];
                    if(z>=F/20 && D>0){
                        auto &s=lp.line(lo(K,l+D));s[prob(h)]=-D;s[flux(h)]=-F-ratio(l+D,z);
                    }
                }
                I price=divq(W(K)*z*l,W(F)*(z+l));
                auto &v=lp.line();v[flux(h)]=-F;
                I beta=divq(W(K)*l*l,W(z+l)*(Z+l));
                I alpha=divq(W(K)*z*z,W(z+l)*(z+L));
                v[rad(h+1)]=beta-alpha;v[rad(h)]=alpha;
                v[0]=price-up(beta,z)-up(alpha,l);
            }
        }
        if(d==3 && e==14 && ii*1024>=409*den && jj*1024<=610*den && start<=15){
            const I v[]={0,1647278,309016,0,235002,0,0,52843,-20482,0,0,-21672,0,-15501,-20063,0};
            const I tab[][13]={{181,181,134,134,0,0,0,0,0,0,0,0,1848},{176,176,176,176,12,12,0,0,0,0,0,0,1639},{171,171,171,171,77,77,0,0,0,0,0,0,1425},{167,167,167,167,142,142,0,0,0,0,0,0,1237},{163,163,163,163,163,163,58,58,0,0,0,0,1033}};
            I lo2[17]={},hi2[17]={},D[17]={};
            for(int j=1;j<=15;j++){
                lo2[j]=lo2[j-1]+lo(a[j],a[j]);hi2[j]=hi2[j-1]+sq(u[j]);
                D[j]=100*F;
                for(int i=0;i<j;i++){
                    int k=j-i;
                    I q=v[k]>=0?lo(v[k]*(F/1000000),lo2[j]-lo2[i]):-up(-v[k]*(F/1000000),hi2[j]-hi2[i]);
                    if(k==13)for(auto &row:tab){
                        I x=0;
                        for(int t=0;t<13;t++)x-=up(row[t]*(F/10000),sq(u[i+1+t]));
                        q=max(q,x);
                    }
                    D[j]=min(D[j],D[i]+q);
                }
            }
            I alt[22]={};
            auto &z=lp.line();I val=100*F;
            for(int i=0;i<m0;i++){
                int x=stops[i];
                I q=-up(21853*(F/1000000),hi2[15]-hi2[x]);
                if(x<15){
                    q+=lo(a[15],g[15]);
                    for(int t=max(x+1,start);t<15;t++)q+=lo(g[t],g[t]+g[t+1]);
                }
                alt[x]=q+D[x];val=min(val,alt[x]);
                z[arcs[i][m0]]=alt[x];
            }
            if(val>=0)return true;
        }
        if(start<n){
            I unit0=I(d)*e*den;
            auto off=[&](I t){return abs(unit0-2*(p*I(e)*den+t));};
            I A0=divq(W(PU)*max(off(ii),off(jj)),unit0,true);
            I q0=F-divq(sq(A0),2,true);
            I V=F+(q0>=0?lo(q0,F-E):q0);
            auto add=[&](I A,I B){
                auto &v=lp.line(2*lo(A,B));v[flux(n-1)]=-F;
                v[rad(n)]=V-2*B;v[prob(n-1)]=-2*A;
            };
            add(a[n],w[n-1]);add(u[n],b[n-1]);
            for(int i=start;i<n;i++){
                I z=0;for(int j=1;j<=n-i;j++)z+=u[j]-a[n+1-j];
                auto &v=lp.line();v[flux(i)]=F;v[prob(i)]=-z;
            }
        }
        if(start<=n-2){
            I unit=I(d)*e*den;
            I left=p*I(e)*den+ii,right=p*I(e)*den+jj;
            if(4*left>=unit && 4*right<=3*unit && (2*right<=unit || 2*left>=unit)){
                I A=divq(W(PL)*min(abs(unit-2*left),abs(unit-2*right)),unit);
                I s=lo(A,F-divq(sq(A),6,true));
                I K=lo(s,lo(F-E,F-E));
                if(d==3 && e==14 && E<=15*F/1000 && ii*1024>=409*den && jj*1024<=610*den){
                    K=970*F/1000;
                    I A=a[n-1],D=g[n-2];
                    if(D>F/20){
                        I U=F+ratio(u[n-1],D);
                        I J=g[n-1]+g[n-3];
                        I W0=ratio(2*u[n-1],D);
                        auto &bound=lp.line();
                        bound[flux(n-1)]=-F-W0;
                        bound[prob(n-1)]=lo(F+W0,g[n-1])+A+780*a[n]/1000;
                        bound[rad(n)]=-1780*F/1000;
                        if(A>F/20){
                            I gamma=ratio(u[n],D+J);
                            auto &row=lp.line();row[flux(n-2)]=-F-gamma;row[rad(n-1)]=K;row[prob(n-2)]=-u[n-1]+lo(gamma,D);
                        }
                        if(A>F/20){
                            auto &v=lp.line(lo(K,D+J));v[flux(n-2)]=-F-ratio(D+J,A);v[prob(n-2)]=-J;
                        }
                        auto &l=lp.line();l[flux(n-2)]=-U;l[flux(n-1)]=F;l[rad(n-1)]=F-E;l[prob(n-1)]=-u[n-1];
                        if(g[n-1]>=u[n]/2){
                            auto &v=lp.line();v[flux(n-2)]=-U;v[flux(n-1)]=F/2;v[rad(n-1)]=F-E;
                            v[rad(n)]=-900*F/1000;v[prob(n-1)]=400*a[n]/1000;
                        }
                    }
                }
                I z=a[n-1],Z=u[n-1],l=g[n-2],L=G[n-2];
                if(l+z>0){
                    I price=divq(W(K)*z*l,W(F)*(z+l));
                    auto &v=lp.line();v[flux(n-2)]=-F;
                    I beta=divq(W(K)*l*l,W(z+l)*(Z+l));
                    I alpha=divq(W(K)*z*z,W(z+l)*(z+L));
                    v[rad(n-1)]=beta-alpha;v[rad(n-2)]=alpha;
                    v[0]=price-up(beta,z)-up(alpha,l);
                }
            }
        }
        for(int j=start;j<=n;j++){
            I Q=0,Q0=0;
            for(int i=j-1;i>=0;i--){
                if(a[i+1]<5*F/1000)break;
                Q+=ratio(F,a[i+1]);Q0+=divq(W(F)*F,u[i+1]);
                if(i && i<start)continue;
                int l=j-i;
                auto base=[&](I C,I cost){
                    auto &v=lp.line(C-cost);
                    if(j<n){v[flux(j)]=F;v[prob(j)]=-C;}
                    if(i){v[flux(i)]=-F;v[prob(i)]=-C;}
                    for(int k=i+1;k<=j;k++){
                        if(k<start)v[0]-=E;
                        else v[rad(k)]-=E;
                    }
                };
                if(l==1 || !i)base(0,0);
                if(i && b[i]+b[j]>=F)continue;
                I angle=lo(2*PL,dis[l]),v=angle/l;
                I C0=lo(a[j],lo(lo(v,v),F-divq(sq(v),12,true))*l/2);
                for(int k:{0,1,3,6,10}){
                    I x=(PL-angle)*k/10,T=x+angle;
                    I s=min(7*a[j]/10,ratio(T,Q)),y=sq(ratio(s,a[j]));
                    I C=lo(s,T)-divq(up(up(sq(s),Q),F+divq(y,12,true)+divq(sq(y),20,true)),2,true);
                    I cost=divq(W(sq(x))*F,2*Q0,true);
                    if(!k)C=max(C,C0);
                    if(C>cost)base(C,cost);
                }
            }
        }
        
        for(int j=start+1;j<=n;j++){
            if(a[j]<F/200 || b[j]>=700*F/1000)continue;
            I Q=0,Q0=0;
            for(int l=1;l<=j;l++){Q+=ratio(F,a[l]);Q0+=divq(W(F)*F,u[l]);}
            I q=0,q0=0;
            for(int i=1;i<j;i++){
                q+=ratio(F,a[i]);q0+=divq(W(F)*F,u[i]);
                if(i<start || (b[i]>700*F/1000 && i+1!=j))continue;
                I delta=lo(2*PL,dis[j]);
                for(int c:{2,4,8}){
                    I norm=Q-q+divq(q,c,true),density=Q0-q0+q0/c;
                    for(int t:{0,3,7,10}){
                        I x=(PL-delta)*t/10,T=x+delta;
                        I s=min(7*a[j]/10,ratio(T,norm)),y=sq(ratio(s,a[j]));
                        I C=lo(s,T)-divq(up(up(sq(s),norm),F+divq(y,12,true)+divq(sq(y),20,true)),2,true);
                        I cost=divq(W(sq(x))*F,2*density,true);
                        if(C<=cost)continue;
                        auto &v=lp.line(C-cost);
                        v[flux(i)]=(c-1)*F;
                        if(j<n){v[flux(j)]=F;v[prob(j)]=-C;}
                        for(int k=1;k<=j;k++){
                            I charge=k<=i?E*c:E;
                            if(k<start)v[0]-=charge;
                            else v[rad(k)]-=charge;
                        }
                    }
                }
            }
        }


        for(int i=0;i<=m0;i++)for(int side=0;side<=1;side++){
            if(!side && !i)continue;
            if(side && i==m0)continue;
            for(I sign:{F,-F}){
                auto &v=lp.line(-sign);
                if(i && i<m0)v[prob(stops[i])]=sign;
                for(int j=0;j<=m0;j++){
                    int k=side?arcs[i][j]:arcs[j][i];
                    if(k)v[k]=sign;
                }
            }
        }
        I cost[22][22]{};
        for(int i=0;i<m0;i++)for(int j=i+1;j<=m0;j++){
            int l=stops[j]-stops[i];
            I angle=lo(2*PL,dis[l]),v=angle/l;
            I C=lo(a[stops[j]],lo(lo(v,v),F-divq(sq(v),12,true))*l/2);
            if(a[stops[j]]>F/200){
                I q=0;
                for(int t=stops[i]+1;t<=stops[j];t++)q+=ratio(F,a[t]);
                I s=min(7*a[stops[j]]/10,ratio(angle,q)),y=sq(ratio(s,a[stops[j]]));
                C=max(C,lo(s,angle)-divq(up(up(sq(s),q),F+divq(y,12,true)+divq(sq(y),20,true)),2,true));
            }
            if(!i && a[stops[j]]>=5*F/1000){
                for(int pass=0;pass<=2;pass++){
                    I q=0;
                    for(int t=1;t<=stops[j];t++)q+=ratio(F,t<start?a[t]+(u[t]-a[t])*pass/2:a[t]);
                    I s=min(7*a[stops[j]]/10,ratio(angle,q));
                    auto penalty=[&](I A){
                        I y=sq(ratio(s,A));
                        return divq(up(up(sq(s),ratio(F,A)),F+divq(y,12,true)+divq(sq(y),20,true)),2,true);
                    };
                    I score=lo(s,angle);
                    for(int t=1;t<=stops[j];t++){
                        I cut=penalty(a[t]);
                        if(t<start)cut=max(cut-lo(E,F-a[t]),penalty(u[t])-lo(E,F-u[t]));
                        score-=cut;
                    }
                    C=max(C,score);
                }
            }
            cost[i][j]=C;
        }
        auto nestprice=[&](int h,I extra){
            I z=a[h]; if(z<F/10)return 0LL;
            I t=lo(2*PL,dis[h]);
            if(t>2*F)return 0LL;
            I result=0;
            for(int pct:{24,36,43,46}){
                I eta=z*pct/100,Q=0;
                for(int l=1;l<=h;l++)Q+=ratio(F,a[l]*48/100-eta);
                result=max(result,lo(eta,extra+lo(t,t)/h)+divq(W(t)*t,Q));
            }
            return min({result,20*z/100,lo(48*z/100,lo(4*F,4*F))/h});
        };
        if(mode && start<=12 && d==6 && e==11){
            I y=mode==1?0:mode==2?30:mode==3?70:mode==4?120:mode==5?180:280;
            I r=mode==1?30:mode==2?70:mode==3?120:mode==4?180:mode==5?280:10000;
            I x=max({0LL,195-r,271-2*r,355-5*r,(252-r)/2,(311-r)/5});
            I z=max({0LL,163-r,206-2*r,245-5*r,(230-r)/2,(304-r)/5});
            for(int h:{11,12,13,16}){
                if(h<start)continue;
                int j=h-start+1;
                I q=nestprice(h,(h==11?x:h==12?y:h==13?z:max({0LL,164-r,205-2*r,241-5*r,(234-r)/2,(316-r)/5}))*(F/1000));
                cost[0][j]=max(cost[0][j],q);
                auto &v=lp.line(q-(start-1)*E);
                if(h<n){v[prob(h)]=-q;v[flux(h)]=F;}
                for(int i=start;i<=h;i++)v[rad(i)]=-E;
            }
        }
        for(int i=0;i<m0;i++)for(int j=i+1;j<=m0;j++){
            auto &v=lp.line();
            for(int u=i;u<j;u++)for(int t=u+1;t<=j;t++)v[arcs[u][t]]=cost[u][t];
            if(i)v[flux(stops[i])]=-F;
            if(j<m0)v[flux(stops[j])]=F;
            for(int t=stops[i]+1;t<=stops[j];t++){
                if(t<start)v[0]-=E;
                else v[rad(t)]-=E;
            }
        }

        if(d==6 && e==11 && start<=14 && E<=15*F/1000 && a[n-1]>F/20){
            I beta=ratio(a[n],a[n-1]);
            for(int i=0;i<m0-1;i++){
                auto &v=lp.line();
                if(i)v[flux(stops[i])]=-F;
                for(int s=i;s<m0-1;s++)for(int t=s+1;t<m0;t++)v[arcs[s][t]]=cost[s][t];
                for(int k=stops[i]+1;k<n;k++){
                    if(k<start)v[0]-=E;
                    else v[rad(k)]-=E;
                }
                v[flux(n-1)]=F-beta;
                v[arcs[m0-2][m0]]=2*a[n];
                v[arcs[m0-1][m0]]=lo(beta,140*a[n]/100);
                v[rad(n)]=-up(beta,46*F/100);
            }
        }
        for(int i=0;i<m0;i++)for(int j=i+1;j<=m0;j++){
            int l=stops[j]-stops[i];
            I angle=lo(2*PL,dis[l]);
            if(b[stops[i]]+b[stops[j]]>950*F/1000 || a[stops[j]]<F/200)continue;
            I Q=0,Q0=0;
            for(int t=stops[i]+1;t<=stops[j];t++){
                Q+=ratio(F,a[t]);Q0+=divq(W(F)*F,u[t]);
            }
            for(int k:{2,6,10}){
                I x=(PL-angle)*k/10,T=x+angle;
                I s=min(7*a[stops[j]]/10,ratio(T,Q)),y=sq(ratio(s,a[stops[j]]));
                I C=lo(s,T)-divq(up(up(sq(s),Q),F+divq(y,12,true)+divq(sq(y),20,true)),2,true);
                I bill=divq(W(sq(x))*F,2*Q0,true);
                if(C<=bill+cost[i][j])continue;
                auto &z=lp.line(-bill);
                if(i)z[flux(stops[i])]=-F;
                if(j<m0)z[flux(stops[j])]=F;
                for(int t=stops[i]+1;t<=stops[j];t++){
                    if(t<start)z[0]-=E;
                    else z[rad(t)]-=E;
                }
                z[arcs[i][j]]=C;
                for(int l0=i;l0<j;l0++)for(int t=l0+1;t<=j;t++){
                    if(l0==i && t==j)continue;
                    I q=0;
                    for(int t0=stops[l0]+1;t0<=stops[t];t0++)q+=ratio(F,a[t0]);
                    I rad=pospart(lo(2*PL,dis[stops[t]-stops[l0]])-divq(W(q)*x,Q0,true));
                    I r0=rad/(stops[t]-stops[l0]);
                    z[arcs[l0][t]]=lo(a[stops[t]],lo(lo(r0,r0),F-divq(sq(r0),12,true))*(stops[t]-stops[l0])/2);
                }
            }
        }
        // A step in the tilt at an interior cut.
        auto stepped=[&](int h,int end,I x,I y){
            if(h<start || a[end]<F/20)return;
            I unit=I(d)*e*den;
            auto shift=[&](int j){return min(j,h)*x+pospart(j-h)*y;};
            I hx=E+up(F-E,divq(sq(abs(x)),2,true));
            I hy=E+up(F-E,divq(sq(abs(y)),2,true));
            auto &v=lp.line();if(end<n)v[flux(end)]=F;
            for(int j=1;j<=end;j++){
                I p0=j<=h?hx:hy;
                if(j<start)v[0]-=up(p0,u[j]);else v[rad(j)]-=p0;
            }
            for(int i=0;i<m0 && stops[i]<end;i++){
                I Q=0;int left=stops[i];
                for(int l=left+1;l<=end;l++){
                    Q+=ratio(F,a[l]);
                    if(l<start)continue;
                    int k=l-left;
                    I raw=divq(W(k)*2*PL*(p*I(e)*den+ii),unit)+shift(l)-shift(left);
                    I err=divq(W(k)*2*PU*(jj-ii),unit,true)+100;
                    I phase=abs(raw%(2*PL)),T=pospart(min(phase,2*PL-phase)-err);
                    I z=a[l],s=min(7*z/10,ratio(T,Q)),w=sq(ratio(s,z)),b=T/k;
                    I price=lo(s,T)-divq(up(up(sq(s),Q),F+divq(w,12,true)+divq(sq(w),20,true)),2,true);
                    v[arcs[i][l-start+1]]=max(price,lo(z,lo(lo(b,b),F-divq(sq(b),12,true))*k/2));
                }
            }
        };
        if(d==6 && e==11 && start<=11)for(int y:{-200,-100,0,100,200,300,450})
            for(int x:{-60,-25,0,25,60})stepped(11,12,x*F/1000,y*F/1000);
        // A separate budget for each actual arc. Target full winding tie.
        if(d==6 && e==11 && a[n]>=F/8){
            I unit=I(d)*e*den;
            I base=divq(W(2)*PL*(p*I(e)*den+ii),unit),end=divq(W(2)*PU*(p*I(e)*den+jj),unit,true);
            for(I y:{-30LL,0LL,20LL,30LL,40LL,50LL,60LL,75LL,100LL}){
                I psi[17]={},bill[17]={};
                I A=0,B=0;
                for(int l=1;l<=n;l++){
                    I q=ratio(F,(a[l]+u[l])/2);
                    if(l<=11)A+=q;else B+=q;
                }
                I pos=0;
                for(int l=1;l<=n;l++){
                    I angle=5*PL/16+(l<=11?5*y:-11*y)*(F/1000)/11;
                    I need=(base-angle)*(l<=11?11:5);
                    assert(need>=0);
                    if(l==12)pos=0;
                    I alloc=(l==11 || l==16)?need-pos:divq(W(need)*ratio(F,(a[l]+u[l])/2),l<=11?A:B);
                    pos+=alloc;
                    angle=base-alloc;assert(angle>0);
                    I x=max(abs(end-angle),abs(base-angle));
                    psi[l]=psi[l-1]+angle;
                    bill[l]=E+up(F-E,divq(up(sq(x),F-lo(lo(x,x),F-divq(sq(x),30,true))/12),2,true));
                }
                auto &v=lp.line();I val=100*F;
                for(int i=0;i<m0;i++)for(int j=i+1;j<=m0;j++){
                    int l=stops[i],h=stops[j];
                    I phase=(psi[h]-psi[l])%(2*PL);
                    I T=pospart(min(phase,2*PL-phase)-40);
                    I Q=0;
                    for(int t=l+1;t<=h;t++)Q+=ratio(F,(a[t]+u[t])/2);
                    I s=min(7*a[h]/10,ratio(T,Q)),score=lo(s,T),trivial=0;
                    for(int t=l+1;t<=h;t++){
                        auto penalty=[&](I A){
                            I w=sq(ratio(s,A));
                            return up(A,bill[t])+divq(up(up(sq(s),ratio(F,A)),F+divq(w,12,true)+divq(sq(w),20,true)),2,true);
                        };
                        score-=max(penalty(a[t]),penalty(u[t]));
                        trivial-=up(u[t],bill[t]);
                    }
                    I b=T/(h-l);
                    v[arcs[i][j]]=max(score,trivial+lo(a[h],lo(lo(b,b),F-divq(sq(b),12,true))*(h-l)/2));
                }
                I path[14]={};
                for(int j=1;j<=m0;j++){
                    path[j]=100*F;
                    for(int i=0;i<j;i++)path[j]=min(path[j],path[i]+v[arcs[i][j]]);
                }
                if(path[m0]>0)return true;
            }
        }
        // A decreasing step in radial price, with individually allocated turns.
        if(d==6 && e==11 && start<=12 && a[n]>=F/8){
            I unit=I(d)*e*den;
            I base=divq(W(2)*PL*(p*I(e)*den+ii),unit),end=divq(W(2)*PU*(p*I(e)*den+jj),unit,true);
            for(int cut=max(start,11);cut<=14;cut++)for(I mult:{250LL,600LL,1000LL,1600LL,2400LL}){
                I psi[17]={},bill[17]={},L[17]={},U[17]={},Q[17]={};
                for(int l=1;l<=n;l++){
                    L[l]=a[l]+(l<=cut?mult*a[l]/1000:0);U[l]=u[l]+(l<=cut?divq(W(mult)*u[l],1000,true):0);
                    Q[l]=Q[l-1]+ratio(2*F,L[l]+U[l]);
                }
                I need=16*base-5*PL,prior=0;
                for(int l=1;l<=n;l++){
                    I value=divq(W(need)*Q[l],Q[n]);
                    I angle=base-(value-prior);prior=value;
                    assert(angle>0);
                    I x=end-angle;
                    psi[l]=psi[l-1]+angle;
                    bill[l]=E+up(F-E,divq(up(sq(x),F-lo(lo(x,x),F-divq(sq(x),30,true))/12),2,true));
                }
                auto &v=lp.line();v[flux(cut)]=mult*(F/1000);
                for(int i=0;i<m0;i++)for(int j=i+1;j<=m0;j++){
                    int l=stops[i],h=stops[j];
                    I phase=(psi[h]-psi[l])%(2*PL);
                    I T=pospart(min(phase,2*PL-phase)-40);
                    I s=min(7*L[h]/10,ratio(T,Q[h]-Q[l])),score=lo(s,T),trivial=0;
                    for(int t=l+1;t<=h;t++){
                        auto penalty=[&](I A){
                            I w=sq(ratio(s,A));
                            return up(A,bill[t])+divq(up(up(sq(s),ratio(F,A)),F+divq(w,12,true)+divq(sq(w),20,true)),2,true);
                        };
                        score-=max(penalty(L[t]),penalty(U[t]));
                        trivial-=up(U[t],bill[t]);
                    }
                    I b=T/(h-l);
                    v[arcs[i][j]]=max(score,trivial+lo(L[h],lo(lo(b,b),F-divq(sq(b),12,true))*(h-l)/2));
                }
                I path[14]={};
                for(int j=1;j<=m0;j++){
                    path[j]=100*F;
                    for(int i=0;i<j;i++)path[j]=min(path[j],path[i]+v[arcs[i][j]]);
                }
                if(path[m0]+lo(mult*(F/1000),r[cut])>0)return true;
            }
        }
        // Multi-arc uniform displacements.
        for(int i=0;i<m0;i++)for(int j=i+1;j<=m0;j++){
            if(!i && j<m0/2 && stops[j]<11)continue;
            if(i && b[stops[i]]>85*F/100)continue;
            int l=stops[j]-stops[i];if(l<2)continue;
            I unit=I(d)*e*den;
            for(int m:{-8,-4,-2,-1,1,2,4,8}){
                I shift=m*F/20;
                if(l>=9)shift/=2;
                I bill=E+up(F-E,divq(sq(abs(shift)),2,true));
                auto &line=lp.line();
                if(i)line[flux(stops[i])]=-F;
                if(j<m0)line[flux(stops[j])]=F;
                for(int t=stops[i]+1;t<=stops[j];t++){
                    if(t<start)line[0]-=bill;
                    else line[rad(t)]-=bill;
                }
                for(int x=i;x<j;x++){
                    I Q=0;
                    for(int y=x+1;y<=j;y++){
                        I z=a[stops[y]];
                        if(z<F/200)break;
                        for(int t=stops[y-1]+1;t<=stops[y];t++)Q+=ratio(F,a[t]);
                        if(b[stops[x]]==F || b[stops[y]]==F)continue;
                        int k=stops[y]-stops[x];
                        I phase=divq(W(k*(p*I(e)*den+ii)%unit)*2*PL,unit)+k*shift;
                        I err=divq(W(k)*2*PU*(jj-ii),unit,true)+40;
                        I angle=abs(phase%(2*PL)),T=pospart(min(angle,2*PL-angle)-err);
                        I s=min(7*z/10,ratio(T,Q)),w=sq(ratio(s,z)),v=T/k;
                        I C=lo(s,T)-divq(up(up(sq(s),Q),F+divq(w,12,true)+divq(sq(w),20,true)),2,true);
                        line[arcs[x][y]]=max(C,lo(z,lo(lo(v,v),F-divq(sq(v),12,true))*k/2));
                    }
                }
            }
        }
        // Last radius affine correction in every edge ending at n.
        auto endprice=[&](int i,I z,I angle){
            int l=n-stops[i];
            I v=angle/l;
            I ans=lo(min(z,l==1?z:a[n-1]),lo(lo(v,v),F-divq(sq(v),12,true))*l/2);
            if(!z || l==1 || a[n-1]<F/200)return ans;
            I q=0;
            for(int t=stops[i]+1;t<n;t++)q+=ratio(F,a[t]);
            auto lower=[&](I x){I w=sq(x);
                return lo(z,pospart(lo(x,x)/2-divq(up(sq(w),F-lo(lo(x,x),F-divq(w,56,true))/30),24,true)));
            };
            I prev=0,base=0,best=4*F;
            for(int j=1;j<=16;j++){
                I hi=j*angle/16,now=lower(hi);
                I s=min(7*a[n-1]/10,ratio(angle-(hi+prev)/2,q)),y=sq(ratio(s,a[n-1]));
                I cut=divq(up(up(sq(s),q),F+divq(y,12,true)+divq(sq(y),20,true)),2,true);
                I val=min(base+lo(s,angle-prev),now+lo(s,angle-hi))-cut-divq(up(z,sq(hi-prev)),8,true);
                best=min(best,val);prev=hi;base=now;
            }
            return max(ans,best);
        };
        for(int shift=-5;shift<=5;shift++){
            I A=shift*F/4;
            I val0[13],val1[13];
            for(int i=0;i<m0;i++){
                int l=n-stops[i];
                I unit=I(d)*e*den;
                auto dist=[&](I k){I r=l*(p*I(e)*den+k)%unit;return divq(W(r)*2*PL,unit);};
                I phase=dist(ii)+A;
                I error=divq(W(l)*2*PU*(jj-ii),unit,true)+5;
                phase=abs(phase%(2*PL));I turn=pospart(min(phase,2*PL-phase)-error);
                val0[i]=endprice(i,a[n],turn);
                val1[i]=endprice(i,u[n],turn);
            }
            for(int fee:{0,1,2,4,6,9,12,18,22,28}){
                I B=fee*F/16;
                I extra=divq(sq(abs(A)),2,true);
                for(int l=0;l<m0;l++){
                    if(l && l<m0-2 && stops[l]!=e && stops[l]!=d)continue;
                    auto &v=lp.line();
                    if(l)v[flux(stops[l])]=-F;
                    for(int t=stops[l]+1;t<=n;t++){
                        if(t<start)v[0]-=E;
                        else v[rad(t)]-=E;
                    }
                    v[rad(n)]+=B-extra;
                    for(int j=0;j<l;j++)v[arcs[j][m0]]-=up(B,u[n]);
                    for(int j=l;j<m0;j++){
                        for(int t=j+1;t<m0;t++)v[arcs[j][t]]=cost[j][t];
                        v[arcs[j][m0]]=min(val0[j]-up(B,a[n]),val1[j]-up(B,u[n]));
                    }
                }
            }
        }
        // Constant tilt and common profile at each endpoint of the probability interval
        for(int j=start;j<n;j++){
            if(a[j]<50*F/1000 || b[j]>=w[j])continue;
            I base=lo(2*PL,dis[j]);
            I top=0;
            for(int k=1;k<=j;k++){top+=u[k];}
            for(int percent:{0,25,50,75,90,100}){
                I x=(PL-base)*percent/100,T=x+base;
                I angle=divq(x,j,true);
                I C=E+up(F-E,divq(sq(angle),2,true));
                if((j==n/d*d || j==e) && percent==100 && base>0)C=divq(sq(divq(PU,j,true)),2,true);
                auto estimate=[&](I prob){
                    I L=top,Q=0;
                    for(int t=1;t<=j;t++)Q+=ratio(F,u[t]);
                    I high=-F;
                    for(int t=j;t>=0;t--){
                        I s=min(7*a[j]/10,ratio(T,Q)),y=sq(ratio(s,a[j]));
                        I cost=lo(s,T)-divq(up(up(sq(s),Q),F+divq(y,12,true)+divq(sq(y),20,true)),2,true);
                        high=max(high,up(C,L)-lo(F-prob,pospart(cost)));
                        if(t>0){L-=u[t]-a[t];Q+=ratio(F,a[t])-divq(W(F)*F,u[t]);}
                    }
                    return high;
                };
                I c=estimate(b[j]),z=estimate(w[j]);
                if(z<c)z=c;
                I s=ratio(z-c,w[j]-b[j]);
                auto &v=lp.line(lo(s,b[j])-c);
                v[flux(j)]=F;v[prob(j)]=-s;
            }
        }
        // Shift a whole suffix in the signed direction and charge each edge.
        if(a[n]>=F/100)for(int tick:{-12,-8,-6,-4,-3,-2,-1,1,2,3,4,6,8,12}){
            I y=tick*F/20;
            I unit=I(d)*e*den;
            I price[13][13]{};
            for(int j=1;j<=m0;j++){
                I Q=0;
                for(int i=j-1;i>=0;i--){
                    for(int t=stops[i]+1;t<=stops[i+1];t++)Q+=ratio(F,a[t]);
                    int l=stops[j]-stops[i];
                    I phase=divq(W(l*(p*I(e)*den+ii)%unit)*2*PL,unit)+l*y;
                    I err=divq(W(l)*2*PU*(jj-ii),unit,true)+40;
                    I angle=abs(phase%(2*PL));
                    I T=pospart(min(angle,2*PL-angle)-err);
                    I z=a[stops[j]],v=T/l;
                    I s=min(7*z/10,ratio(T,Q)),x=sq(ratio(s,z));
                    I C=lo(s,T)-divq(up(up(sq(s),Q),F+divq(x,12,true)+divq(sq(x),20,true)),2,true);
                    price[i][j]=max(C,lo(z,lo(lo(v,v),F-divq(sq(v),12,true))*l/2));
                }
            }
            for(int i=0;i<m0;i++){
                auto &v=lp.line();
                if(i)v[flux(stops[i])]=-F;
                for(int j=i;j<m0;j++)for(int k=j+1;k<=m0;k++)v[arcs[j][k]]=price[j][k];
                I h=E+up(F-E,divq(sq(abs(y)),2,true));
                for(int t=stops[i]+1;t<=n;t++){
                    if(t<start)v[0]-=h;else v[rad(t)]-=h;
                }
            }
        }
        // Last two rows, weighting the penultimate row by t.
        if(start<=n-2)for(int t:{2,4,8,16}){
            I unit=I(d)*e*den;
            auto loss=[&](int l,I shift){
                I phase=divq(W(l*(p*I(e)*den+ii)%unit)*2*PL,unit)+shift;
                I error=divq(W(l)*2*PU*(jj-ii),unit,true)+10;
                I x=abs(phase%(2*PL)),v=pospart(min(x,2*PL-x)-error);
                I y=lo(v,v),z=sq(v);
                I w=F-divq(up(z,F-lo(y,F-divq(up(z,F-lo(y,F-divq(z,132,true))/90),56,true))/30),12,true);
                return lo(y,pospart(w))/2;
            };
            for(int j:{-4,-2,0,2,4,6,8}){
                I A=j*F/8,D=loss(1,A),C=loss(2,A);
                auto pairprice=[&](I z){
                    I x=z*t,b=a[n-1];
                    return x+b-root(W(x+b)*(x+b)-W(2)*lo(x,b)*C);
                };
                I l=pairprice(a[n]),h=pairprice(u[n]);
                for(int fee:{0,1,2,3,4,6,8,12,16}){
                    I B=fee*F/2;
                    auto &v=lp.line(-up(B,u[n]));
                    v[flux(n-2)]=-t*F;v[flux(n-1)]=(t-1)*F;
                    v[rad(n-1)]=-t*E;
                    v[rad(n)]=B-E-divq(sq(abs(A)),2,true);
                    v[arcs[m0-1][m0]]=up(B,u[n])+min(lo(a[n],D)-up(B,a[n]),lo(u[n],D)-up(B,u[n]));
                    v[arcs[m0-2][m0]]=up(B,u[n])+min(l-up(B,a[n]),h-up(B,u[n]));
                }
            }
        }
        if(disk && u[start+1]<vertex)for(int k=2;k<=n;k++)if(deficit[k] && gapA[k]){
            I H=max(disk,divq(W(a[start])*F,slope[k])),z=u[start+1];
            I D=F;
            for(int l=1;l<k;l++)D=up(D,decay[k]);
            I x=gapA[k],cosu=F-lo(lo(x,x),F-divq(sq(x),12,true))/2;
            if(k==2 && start+1<n && H>u[start+2]){
                I price=3*(H-u[start+2])/4;auto &line=lp.line(-up(H,deficit[k])-price);
                line[prob(start)]=line[prob(start+1)]=price;
            }
            for(int j:{1,2,4,8,12,16,24,32,48,64}){
                I beta=j*F/16;
                I B=root(W(beta)*beta+W(D)*D+W(2)*beta*up(D,cosu))-beta;
                if(k==2 && start+1<n){
                    I Y=beta/2;
                    I M=root(W(Y)*Y+W(F)*F+W(2)*Y*cosu)-Y;
                    I price=3*pospart(H-up(M,u[start+2]))/4;
                    if(price>0){
                        auto &line=lp.line(-up(H,deficit[k])-up(beta,(start+1)*E)-price);
                        line[flux(start+1)]=beta;
                        line[prob(start)]=line[prob(start+1)]=price;
                    }
                }
                I charge=H-up(z,B);
                if(charge<=0)continue;
                auto &v=lp.line(-up(H,deficit[k])-up(beta,start*E));
                v[flux(start)]=beta;v[prob(start)]=charge;
            }
        }
        if(n==17 && d==9 && e==11){
            // Short tails. For even m the nearest nonreal root below pi occurs at m-1.
            I unit=I(d)*e*den;
            I alpha=divq(W(2)*PL*(p*I(e)*den+ii),unit),eta=divq(W(2)*PU*(p*I(e)*den+jj),unit,true);
            I sum=0;
            for(int h=n-1;h>=start;--h){
                int m=n-h;
                I z=a[h+1],Z=u[h+1];
                I M=2*downroot(W(sum)*F);
                if(Z>0 && lo(Z,Z)>=sum && z>0 && lo(z,z)>=sum)M=max(M,z+divq(W(sum)*F,z));
                if(Z>0 && sq(Z)<=sum)M=max(M,Z+divq(W(sum)*F,Z));
                sum+=lo(z,z);
                int l=m<=2?2:2*(m-(m%2==0));
                I b=PL/l;
                I delta=max(abs(alpha-PU+b),abs(eta-PL+divq(PU,l,true)));
                I C=lo(lo(b,b),F-divq(sq(b),12,true))/2;
                if(l==2)C=F;
                I D=C-E-divq(sq(delta),2,true);
                if(!M || D<=0)continue;
                auto &v=lp.line(lo(M,D));v[flux(h)]=-F;v[prob(h)]=-up(M,C);
                if(z && w[h]<F && D>up(w[h],C)){
                    I price=D-up(w[h],C);
                    auto &s=lp.line();s[flux(h)]=-F;s[rad(h+1)]=price;
                    for(int i=h+2;i<=n;i++){
                        I t=divq(W(a[i]+u[i])*F,z+Z);
                        s[rad(h+1)]-=up(sq(t),price);
                        s[rad(i)]+=2*lo(t,price);
                    }
                }
            }
        }
        if(n==17 && d==9 && e==11){
            I unit=I(d)*e*den;
            I alpha=divq(W(2)*PL*(p*I(e)*den+ii),unit),eta=divq(W(2)*PU*(p*I(e)*den+jj),unit,true);
            I L[22]={},U[22]={};
            for(int j=1;j<=n;j++){L[j]=L[j-1]+lo(a[j],a[j]);U[j]=U[j-1]+sq(u[j]);}
            for(int m:{4,5,6,7,8,9,10}){
                I psi=PL-PL/m;
                I angle=max(abs(alpha-psi),abs(eta-psi))+10;
                I E0=E+divq(sq(angle),2,true);
                I charge[10]={};
                for(int l=1;l<=n-start;l++){
                    I turn=(l*psi)%(2*PL);I x=pospart(min(turn,2*PL-turn)-40)/l;
                    charge[l]=lo(lo(x,x),F-divq(sq(x),12,true))/2;
                }
                for(int i=1;i<m0;i++){
                    int h=stops[i];
                    auto &v=lp.line();v[flux(h)]=-u[h+1];
                    for(int j=i;j<m0;j++)for(int k=j+1;k<=m0;k++){
                        I g=charge[k-j]-E0;
                        v[arcs[j][k]]=g>=0?lo(g,L[stops[k]]-L[stops[j]]):-up(-g,U[stops[k]]-U[stops[j]]);
                    }
                    for(int j=0;j<i;j++)for(int k=i+1;k<=m0;k++)v[arcs[j][k]]=-up(E0,U[stops[k]]-U[h]);
                }
            }
        }
        if(d==6 && e==11 && start<=12 && g[12]>=90*F/1000){
            I lines[8],cap;
            if(guard613(f,cap,lines))return true;
            if(detail)cerr<<"cap "<<cap/1e12<<" "<<a[12]/1e12<<" "<<E/1e12<<" "<<b[12]/1e12<<" "<<w[12]/1e12<<endl;
            if(cap<F)for(int l=0;l<8;l++){
                auto &v=lp.line(-lines[l]);v[prob(12)]=-l*F/25;v[flux(12)]=F;
            }
        }
        if(d==6 && e==11 && start<=11 && g[11]>=90*F/1000){
            I lines[8],cap;
            if(guard608(f,cap,lines))return true;
            if(detail)cerr<<"cap "<<cap/1e12<<" "<<a[11]/1e12<<" "<<E/1e12<<" "<<b[11]/1e12<<" "<<w[11]/1e12<<endl;
            if(cap<F)for(int l=0;l<8;l++){
                auto &v=lp.line(-lines[l]);v[prob(11)]=-l*F/25;v[flux(11)]=F;
            }
        }
        // Couple each partial draw with a full preserving draw on the last five.
        if(d==6 && e==11 && start<=11 && a[n]>=F/5 && g[11]>=F/12){
            I z=a[n],unit=I(d)*e*den;
            auto penalty=[&](I s,I A){
                I w=sq(ratio(s,A));
                return divq(up(up(sq(s),ratio(F,A)),F+divq(w,12,true)+divq(sq(w),20,true)),2,true);
            };
            for(int tilt:{490,530,550}){
                I t=tilt*(F/1000);
                I x=divq(W(2)*PU*(p*I(e)*den+jj),unit,true)-2*PL/5+t;
                I bill=E+up(F-E,divq(up(sq(x),F-lo(lo(x,x),F-divq(sq(x),30,true))/12),2,true));
                I dir=2*PL/5-t;
                I kappa=ratio(z*22/100,g[11]+g[12]);
                auto evaluate=[&](I P){
                    I V=F-P;
                    I bestalt=lo(V,5*lo(z,lo(lo(dir,dir),F-divq(sq(dir),12,true))/2));
                    for(int i=12;i<=16;i++)bestalt-=up(bill,u[i]);
                    I wide=7*z/10;
                    I ph=lo(V,lo(5*wide,dir));
                    for(int i=12;i<=16;i++){
                        auto adj=[&](I A){return up(bill,A)+up(V,penalty(wide,A));};
                        ph-=max(adj(a[i]),adj(u[i]));
                    }
                    bestalt=max(bestalt,ph);
                    I best=-10*F;
                    for(int f:{28,38,46}){
                        I S=7*z/10,s=f*z/100;
                        if(W(P)*s>W(V)*S)continue;
                        I U=S-divq(W(P)*s,V);
                        I base=lo(V,lo(5*S,t));
                        I out=10*F;
                        I table[2][2][6]{};
                        for(int j=0;j<=1;j++)for(int k=0;k<=1;k++){
                            for(int l=1;l<=5;l++){
                                auto pay=[&](I A){
                                    return up(A,bill)+up(V,penalty(j?U:S,A))+(k?up(P,penalty(s,A)):0LL);
                                };
                                table[j][k][l]=max(pay(a[11+l]),pay(u[11+l]));
                            }
                        }
                        for(int m=1;m<=5;m++)for(int low=0;low<=5-m;low++){
                            I val=base+lo(P,lo((5-m-low)*s,dir))+lo(P,lo(kappa,(m-1)*(g[11]+g[12])));
                            for(int l=1;l<=5;l++)val-=table[l<=low][l>m][l];
                            out=min(out,val);
                        }
                        best=max(best,out);
                    }
                    return min(best,bestalt)+lo(P,lo(kappa,g[11]));
                };
                I low=b[11],high=w[11];
                if(high>57*F/100)continue;
                I lhs=evaluate(low),rhs=evaluate(high);
                auto &v=lp.line();v[flux(11)]=-F-kappa;
                I rate=high>low?(rhs>=lhs?divq(W(rhs-lhs)*F,high-low):-ratio(lhs-rhs,high-low)):0;
                v[prob(11)]=rate;v[0]=lhs-(rate>=0?up(rate,low):-lo(-rate,low));
            }
        }
        return lp.prove();
    }

    bool solve(Flow f,int depth){
        auto &[a,u,g,G,r,R,b,w]=f;
        if(--left<0){if(left< -1)return false;if(depth>15)return false;detail=1;joint(f);cerr<<"room "<<mode<<" "; for(int i=start;i<=n;i++)cerr<<f.a[i]/1e12<<"-"<<f.u[i]/1e12<<" ";cerr<<endl;return false;}
        for(int iter=0;iter<5;iter++){
            I A0[22][5]={},H0[22][5]={};
            for(int i=n-1;i>=1;--i){
                u[i]=min(u[i],u[i+1]+G[i]);
                a[i]=max(a[i],a[i+1]+g[i]);
            }
            for(int i=1;i<=n;++i){
                if(a[i]>u[i] || w[i]<b[i] || R[i]<r[i])return true;
                if(i==n)break;
                u[i+1]=min(u[i+1],u[i]-g[i]);
                a[i+1]=max(a[i+1],a[i]-G[i]);
                g[i]=max(g[i],a[i]-u[i+1]);
                G[i]=min(G[i],u[i]-a[i+1]);
                if(G[i]<g[i])return true;
            }
            if(d==6 && e==11 && start<=12 && g[12]>=90*F/1000){
                I cap;
                if(guard613(f,cap))return true;
                w[12]=min(w[12],cap);
            }
            if(d==6 && e==11 && start<=11 && g[11]>=90*F/1000){
                I cap;
                if(guard608(f,cap))return true;
                w[11]=min(w[11],cap);
            }
            if(d==9 && e==11 && start<=11)R[11]=guard392(ii,jj,den,E,g[11],a+1,R[11]);
            if(d==3 && e==14 && start<=14 && a[14]>=720*F/1000 && ii*1024>=409*den && jj*1024<=610*den){
                int L[]={1000,984,968,952,936,920,904,888,872,760,760,760,720,720};
                bool ok=true;for(int i=0;i<14;i++)if(a[i+1]<L[i]*F/1000)ok=false;
                if(ok)G[14]=min(G[14],394*F/1000);
            }
            if(d==3 && e==14 && start<=15 && a[15]>=580*F/1000 && ii*1024>=409*den && jj*1024<=610*den){
                int L[]={1000,984,968,952,936,920,904,888,872,760,760,760};
                bool ok=true;for(int i=0;i<12;i++)if(a[i+1]<L[i]*F/1000)ok=false;
                if(ok)G[15]=min(G[15],ratio(328*F/1000,a[15]));
            }
        auto nestprice=[&](int h,I extra){
            I z=a[h]; if(z<F/10)return 0LL;
            I t=lo(2*PL,dis[h]);
            if(t>2*F)return 0LL;
            I result=0;
            for(int pct:{24,36,43,46}){
                I eta=z*pct/100,Q=0;
                for(int l=1;l<=h;l++)Q+=ratio(F,a[l]*48/100-eta);
                result=max(result,lo(eta,extra+lo(t,t)/h)+divq(W(t)*t,Q));
            }
            return min({result,20*z/100,lo(48*z/100,lo(4*F,4*F))/h});
        };
        if(mode && start<=12 && d==6 && e==11){
            I y=mode==1?0:mode==2?30:mode==3?70:mode==4?120:mode==5?180:280;
            I r=mode==1?30:mode==2?70:mode==3?120:mode==4?180:mode==5?280:10000;
            I x=max({0LL,195-r,271-2*r,355-5*r,(252-r)/2,(311-r)/5});
            I z=max({0LL,163-r,206-2*r,245-5*r,(230-r)/2,(304-r)/5});
            for(int h:{11,12,13,16}){
                if(h<start)continue;
                I q=nestprice(h,(h==11?x:h==12?y:h==13?z:max({0LL,164-r,205-2*r,241-5*r,(234-r)/2,(316-r)/5}))*(F/1000));
                I H=0;for(int l=1;l<=h;l++)H+=up(E,u[l]);
                if(h==n){if(q>H)return true;continue;} R[h]=min(R[h],H-lo(q,F-w[h]));
                if(R[h]<f.r[h])return true;
                if(q<H && g[h]>q)w[h]=min(w[h],ratio(H-q,g[h]-q));
                if(q>=H && g[h]>q && (q>H || b[h]))return true;
                if(q>H && g[h]<q)b[h]=max(b[h],divq(W(q-H)*F,q-g[h]));
                if(b[h]>w[h])return true;
            }
        }
            if(d==7 && e==10 && start<=14 && a[14]>=760*F/1000 && ii*1024>=456*den && jj*1024<=722*den){
                int L[]={1000,986,972,958,944,930,916,840,840,840};
                bool ok=true;for(int i=0;i<10;i++)if(a[i+1]<L[i]*F/1000)ok=false;
                if(ok)G[14]=min(G[14],398*F/1000);
            }
            if(disk)restrictExit(a[start],u[start+1],w[start],R[start]);
            for(int i=1;i<=n;i++){
                R[i]=min(R[i],R[i-1]+up(E,u[i]));
                if(i<n){
                    r[i]=max(r[i],lo(g[i],b[i]));
                    if(R[i]<r[i])return true;
                    if(g[i])w[i]=min(w[i],ratio(min(R[i],g[i]),g[i]));
                    if(b[i])G[i]=min(G[i],ratio(min(R[i],b[i]),b[i]));
                }
            }
            for(int j=start;j<=n;j++){
                if(a[j]<5*F/1000)break;
                I Q=0,Q0=0,L=0;
                for(int i=j-1;i>=0;i--){
                    Q+=ratio(F,a[i+1]);Q0+=divq(W(F)*F,u[i+1]);L+=u[i+1];
                    if(i && i<start)continue;
                    int l=j-i;
                    I v=dis[l],rad=lo(2*PL,v);
                    I s0=rad/l;
                    I A=lo(a[j],lo(lo(s0,s0),F-divq(sq(s0),12,true))*l/2);
                    int index=0;
                    for(int k: {0,2,5,8,10}){
                        I x=(PL-rad)*k/10, T=rad+x;
                        I s=min(7*a[j]/10,ratio(T,Q)),y=sq(ratio(s,a[j]));
                        I C=lo(s,T)-divq(up(up(sq(s),Q),F+divq(y,12,true)+divq(sq(y),20,true)),2,true);
                        C=max(A,C);
                        if(C<=0)continue;
                        I H=up(E,L)+divq(W(sq(x))*F,2*Q0,true);
                        if(i==0){A0[j][index]=C;H0[j][index++]=H;}
                        I rhs=R[i]+H;
                        I z=lo(C,pospart(F-w[i]-w[j]));
                        r[i]=max(r[i],r[j]+z-H);
                        R[j]=min(R[j],rhs-z);
                        if(R[j]<r[j] || R[i]<r[i])return true;
                        I top=ratio(min(rhs-r[j],C),C);
                        b[j]=max(b[j],F-w[i]-top);
                        b[i]=max(b[i],F-w[j]-top);
                        if(b[i]>w[i] || b[j]>w[j])return true;
                        // R[j]+C(1-w[i]-w[j]) <= R[i]+H in the actual variables
                        I price=lo(C,F-w[i]);
                        if(j<n){
                            if(g[j]>C){
                                if(price>rhs)return true;
                                w[j]=min(w[j],ratio(min(rhs-price,g[j]-C),g[j]-C));
                            }else if(C>g[j] && price>rhs)
                                b[j]=max(b[j],divq(W(price-rhs)*F,C-g[j]));
                            if(b[j]>w[j])return true;
                            if(price>rhs && w[j]>0){
                                G[j]=min(G[j],C-divq(W(price-rhs)*F,w[j]));
                                if(g[j]>G[j])return true;
                            }
                        }
                    }
                }
            }
            for(int i=n-1;i>=start;--i){
                r[i]=max(r[i],r[i+1]-up(E,u[i+1]));
                r[i]=max(r[i],lo(g[i],b[i]));
                if(r[i]>R[i] || b[i]>w[i] || g[i]>G[i])return true;
                if(i+1==n)continue;
                int j=i+1;
                I both=pospart(b[i]+b[j]-F);
                if(!both)continue;
                I ei=R[i]-lo(g[i],b[i]),ej=R[j]-lo(g[j],b[j]);
                if(g[j]){
                    I y=pospart(both-ratio(min(ei,g[j]),g[j]));
                    r[j]=max(r[j],lo(g[j],b[j])+lo(g[i],y));
                    if(r[j]>R[j])return true;
                    if(y)G[i]=min(G[i],ratio(min(ej,y),y));
                }
                if(g[i]){
                    I x=pospart(both-ratio(min(ej,g[i]),g[i]));
                    r[i]=max(r[i],lo(g[i],b[i])+lo(g[j],x));
                    if(r[i]>R[i])return true;
                    if(x)G[j]=min(G[j],ratio(min(ei,x),x));
                }
                I total=R[i]+R[j];
                I cost=lo(g[i],b[i])+lo(g[j],b[j])+lo(both,min(g[i],g[j]));
                if(cost>total)return true;
                if(b[i])G[i]=min(G[i],g[i]+ratio(min(total-cost,b[i]),b[i]));
                if(b[j])G[j]=min(G[j],g[j]+ratio(min(total-cost,b[j]),b[j]));
            }
            for(int i=start;i<n;i++)if(G[i]<g[i] || w[i]<b[i])return true;
            if(iter%2==0){
                for(int l=start;l<n;l++){
                    for(int k:{2,4,6,8,10}){
                        I lam=F*k/10;
                        I prev=0,sum=0;
                        for(int i=l;i<n;i++){
                            I next=i+1<n && b[i]+b[i+1]>F?min(g[i],g[i+1]):0LL;
                            auto unitcost=[&](I extra){
                                I base=R[i]-lo(b[i],extra)+up(G[i],pospart(lam-b[i]))-lo(g[i],pospart(b[i]-lam));
                                for(int j=0;j<5;j++)if(A0[i][j]){
                                    I A=A0[i][j],H=H0[i][j];
                                    auto eval=[&](I t){
                                        return H+up(lam,t)-A+up(w[i],pospart(A-t-extra))-lo(b[i],pospart(t+extra-A));
                                    };
                                    base=min(base,max({eval(g[i]),eval(G[i]),eval(max(g[i],min(G[i],A-extra)))}));
                                }
                                return base;
                            };
                            I total=sum+unitcost(prev);
                            if(total<0 || W(total)*F<W(a[l]-u[i+1])*lam)return true;
                            I lim=divq(W(total)*F,lam,true);
                            a[i+1]=max(a[i+1],a[l]-lim);
                            u[l]=min(u[l],u[i+1]+lim);
                            sum+=next+unitcost(prev+next);prev=next;
                        }
                    }
                }
            }
        }
        if(d==10 && e==11 && depth>0 && u[n]-a[n]>80*F/1000){
             I mid=(a[n]+u[n])/2;
             Flow alt=f;alt.u[n]=mid;a[n]=mid;
             return solve(alt,depth-1) && solve(f,depth-1);
        }
        if(joint(f))return true;
        if(!depth){for(int i=start;i<=n;i++)cerr<<a[i]/1e12<<"-"<<u[i]/1e12<<" ";cerr<<endl;detail=1;joint(f);cerr<<"deep "<<mode<<endl;return false;}
        if(d==6 && e==11 && start<=11 && g[11]>=13*F/100 && depth>=6 && u[16]-a[16]<=60*F/1000){
            for(int k:{400,500,570,333}){
                I cut=k*(F/1000);
                if(b[11]<cut && w[11]>cut){
                    Flow alt=f;alt.p[11]=cut;b[11]=cut;
                    return solve(alt,depth-1) && solve(f,depth-1);
                }
            }
        }
        if(!mode && d==6 && e==11 && start<=12 && depth<=13){
            bool ok=true;
            for(int k:{3,5,1,2,4,6}){mode=k;if(!solve(f,depth-1)){ok=false;break;}}
            mode=0;
            return ok;
        }
        if(depth>12 && u[n-1]-a[n-1]>50*(F/1000)){
            I mid=(a[n-1]+u[n-1])/2;
            Flow alt=f;alt.u[n-1]=mid;a[n-1]=mid;
            return solve(alt,depth-1) && solve(f,depth-1);
        }
        if(depth>13 && u[n]-a[n]>50*(F/1000)){
            I mid=(a[n]+u[n])/2;
            Flow alt=f;alt.u[n]=mid;a[n]=mid;
            return solve(alt,depth-1) && solve(f,depth-1);
        }
        if(disk && u[start+1]-a[start+1]>25*F/1000 && a[start+1]<vertex && depth>12){
            I cut=(a[start+1]+u[start+1])/2;
            Flow alt=f;alt.u[start+1]=cut;a[start+1]=cut;
            return solve(alt,depth-1) && solve(f,depth-1);
        }
        int k=0;
        I width=0;
        for(int i=start;i<n;i++)if(G[i]-g[i]>width){
            k=i;width=G[i]-g[i];
        }
        if(width<5*F/1000 || depth<=15){
            int pos=start;
            for(int i=start+1;i<=n;i++)if(u[i]-a[i]>u[pos]-a[pos])pos=i;
            if(u[pos]-a[pos]>F/1000){
                Flow alt=f; a[pos]=alt.u[pos]=(a[pos]+u[pos])/2;
                return solve(alt,depth-1) && solve(f,depth-1);
            }
        }
        if(width<2*F/1000){for(int i=start;i<=n;i++)cerr<<a[i]/1e12<<"-"<<u[i]/1e12<<" ";cerr<<endl;detail=1;joint(f);cerr<<"thin "<<mode<<endl;return false;}
        Flow alt=f;
        alt.G[k]=g[k]+width/2;
        g[k]=alt.G[k];
        return solve(alt,depth-1) && solve(f,depth-1);
    }
    bool check(const vector<I>& hist, const vector<I>& caps,I dlow,I elow,bool valid,int nodes=350){
        if(int(hist.size())!=n || int(caps.size())!=n-start)return false;
        Flow f;
        I unit=I(d)*e*den;
        for(int i=1;i<=n;i++){
            auto dst=[&](I x){I t=i*(p*I(e)*den+x)%unit;return min(t,unit-t);};
            dis[i]=divq(W(min(dst(ii),dst(jj)))*F,unit);
            f.a[i]=max(0LL,hist[i-1]);f.u[i]=F;
            if(i==n)break;
            f.g[i]=i<start?0:i==n/d*d?dlow:i==e?elow:0;
            f.G[i]=i<start?F:caps.at(i-start);
            f.p[i]=F;f.R[i]=i*E;
        }
        if(disk){
            exits(disk);
            for(int j=1;j<=start;j++)f.a[j]=max(f.a[j],vertex);
        }
        if(dis[n]>0){
            vector<I> low=hist;
            I cut=0;
            for(I threshold:{45LL,55LL,65LL,80LL,100LL,140LL,200LL,300LL}){
                if(threshold*F/1000<=f.a[n])continue;
                low.back()=threshold*F/1000;
                if(endpoint(low,caps,start,dis[n],E,true)<F){cut=low.back();break;}
            }
            if(cut)f.u[n]=min(f.u[n],cut);
        }
        sharpen(f);left=nodes;
        return solve(f,44);
    }
};

I arcs(int h,int p,I u,I z,I G,I R,const vector<I>* radii=nullptr){
    constexpr I m=F/1000;
    if(h<9 || h>18 || z<(radii?600:760)*m || G<130*m || R>=G || gcd(h,p)!=1)return R;
    I b=PL/h,B=divq(PU,h,true);
    if(u>B)return R;
    vector<I> costs;
    for(int j=0;j<h;j++){
        vector<int> coeff(h,0);
        for(int i=0;i<h-1;i++){
            int side=i>=h-1-j, end=(i+p+side)%h;
            for(int k=i;k!=end;k=(k+p)%h)coeff[k]+=side?1:-1;
        }
        int ss=0,s=0;
        for(int x:coeff){ss+=x*x;s+=x;}
        I w=root(W(h*ss-s*s)*F*F/h+1);
        if(!j)w=max(w,root(W(h)*F*F/4));
        costs.push_back(w);
    }
    auto sn=[](I x){return lo(x,F-divq(sq(x),6,true));};
    auto snHi=[](I x){return up(x,F-lo(lo(x,x),F-divq(sq(x),20,true))/6);};
    I spread=divq(up(F-z,root(W(h)*F*F)),2,true);
    I Q=0,avg=z;
    if(radii){
        I L=0,s=0,ss=0,v=0;
        vector<I> a=*radii;
        for(int i=h-1;i>=0;i--){
            if(i<h-1)a[i]=max(a[i],a[i+1]);
            Q+=ratio(F,a[i]);L+=a[i];
            I u=F-a[i];
            s+=u;ss+=sq(u);v=max(v,ss-lo(s,s)/h);
        }
        avg=L/h;
        spread=min(spread,root(W(v)*F));
    }
    for(int pass=0;pass<15 && R>0;pass++){
        I r=R*4/5;
        bool good=false;
        for(int mm:{0,1,2,4,6,10,14,18,24,30,36,45,55,70,90,110,135,160}){
            I y=mm*m;
            if(2*y>b)continue;
            I t=B-y;
            I C=divq(h*up(sq(t),F-lo(lo(t,t),F-divq(sq(t),30,true))/12),2,true);
            I slack=ratio(h*up(y,u),F-divq(sq(B),2,true));
            I margin=divq(W(G)*slack+W(R)*pospart(C-G),G-R,true);
            I total=C+margin,cap=0;
            for(int k:{850,1000,1150,1300,1450,1600})
                if(lo(z,lo(lo(k*m,k*m),F-divq(sq(k*m),12,true)))/2>total){cap=k*m;break;}
            if(!cap || W(h)*total>W(12)*z)continue;
            auto quad=[&](I s){return lo(z,F/2-divq(sq(cap)+2*up(s,cap)+3*sq(s),24,true));};
            auto lin=[&](I s){return divq(up(up(F-z,root(W(h)*F*F)),snHi(s)),2,true);};
            I A=quad(t),D=min(lin(t),up(spread,snHi(t))),alt=B+y;
            if(2*h*lo(avg,lo(sn(b),sn(y)))<=margin+divq(W(min(lin(alt),up(spread,snHi(alt))))*min(lin(alt),up(spread,snHi(alt))),4*quad(alt),true))continue;
                        I x=ratio(D+root(W(D)*D+W(4)*A*margin),2*A);
            I L=ratio(x,2*sn(b));
            I rmax=up(x,root(W(h*h-1)*F*F/(12*h)+1));
            I rot=0;
            if(rmax<500*m){
                rot=ratio(up(divq(F-z,2,true)+divq(sq(rmax),6,true),L),
                          lo(lo(downroot(W(h)*F*F),z),F-divq(sq(rmax),2,true)));
                I a=rmax+rot, fall=divq(sq(a),2,true);
                if(a<500*m && a<lo(lo(z,b),F-fall) &&
                  divq(sq(B),2,true)+fall+up(up(B,root(W(h)*F*F)),L+up(root(W(h)*F*F),rot))<=G)return -1;
            }
            I loss=lo(z,F/2-divq(sq(alt),24,true))/(h-1);
            if(Q && ratio(alt,z)<=800*m)loss=max(loss,divq(W(F/2-divq(sq(ratio(alt,z)),24,true))*F,Q-F));
            auto test=[&](I P){
                I prob=ratio(P,2*G);
                I debit=divq(W(D)*D,4*A,true);
                if(P<=slack+debit+up(prob,C))return false;
                for(int j=0;j<h;j++){
                    I L=(h-1)*(b-y)+2*j*y;
                    I w=costs[j];
                    I a=lo(G-P,A)+lo(lo(P,loss),lo(w,w));
                    I d=up(G-P,D)+2*up(up(P,loss),up(L,w));
                    I gain=lo(P,G)+lo(lo(P,loss),lo(L,L));
                    if(gain<=up(G,slack)+up(P,C)+divq(W(d)*d,4*a,true))return false;
                    if(W(w)*D>W(2)*A*L)return false;
                }
                return true;
            };
            if(test(R) && test(r)){good=true;break;}
        }
        if(!good)break;
        R=r;
    }
    return R;
}
int gapgrid[22][22][1001]{};
struct Bank{int n,h,r,z,v,mode,full,k,kz;};
vector<Bank> banks;
constexpr I m=F/1000;
int lowerHull=0,upperHull=19;
struct Result{I gap=F;int start=0,last=0,phys=0;I z=0,H=0,Z=0,V=0,E=0;bool ok=false;};
Result block(int n,int d,int e,int ii,int jj,int den,int bins,int step,int trace,I trialG,int branch=-1,int goal=0,I bd=0,I be=0,I cutoff=0,const vector<I>* cond=nullptr,vector<I>* out=nullptr,const vector<I>* oldcaps=nullptr,const vector<I>* floors=nullptr,const vector<I>* prior=nullptr,vector<I>* margins=nullptr){
    assert(n==16 && 2<=d && d<e && e<=n && d+e>n && gcd(d,e)==1);
    assert(0<=ii && ii<jj && jj<=den && den<=1048576);
    assert(1<=bins && bins<=16 && step>=0 && step<=5000);
    int p=1;while((p*e+1)%d)++p;
    const I M=n/d*d;
    I t0=ii*F/den,t1=divq(W(jj)*F,den,true);
    // Loss <= f_d(t)*t and <= f_e(t)*(1-t).
    I c=2*sq(PU),f=0,g=0;
    // Exact two-sine chord loss, with separate bounds at each endpoint.
    auto chordfactor=[&](I k,I v0,I v1){
        assert(0<=v0 && v0<=v1 && v1<=F);
        I dev=max(abs(F-2*v0),abs(F-2*v1));
        I q=up(PU,dev);
        auto sinc=[&](I x){I s=lo(PL,x)/k;
            return F-lo(lo(s,s),F-divq(sq(s),20,true))/6;};
        return ratio(up(sinc(v0),sinc(F-v1)),F-divq(sq(q),2*k*k,true));
    };
    f=up(divq(W(c)*(d*e*F-M*t0),W(d)*d*e*e*M*F,true),
         chordfactor(M,M*t0/(d*e),divq(W(M)*t1,d*e,true)));
    g=up(divq(W(c)*((d-1)*F+t1),W(d)*d*e*e*F,true),
         chordfactor(e,(F-t1)/d,divq(F-t0,d,true)));
    I E=min(up(f,t1),up(g,F-t0));
    if(t0>0) f=min(f,ratio(E,t0));
    assert(E>0 && d*E<F);
    // delta = 2 pi t/e. With r>=1-E, r^-d-1 <= dE/(1-dE).
    I D=divq(W(2)*PU*t1,W(e)*F,true), D0=lo(2*PL,t0)/e;
    I sn=lo(D0,F-divq(sq(D),6,true));
    I tau=ratio(ratio(ratio(d*f,F-d*E),2*PL/e)+(D+1)/2,F-divq(sq(D),6,true));
    I forward=tau;
    I H=F-e*f-3*d*E-divq(sq(D),8,true);
    H=max(H,F-(2*d-2)*E-max(divq(n*sq(tau),2*d,true),divq(sq(D),2,true)));
    if(d>=8){
        I loD=lo(2*PL,t1/e+(F-t1)/d);
        I hiD=up(2*PU,divq(t0,e,true)+divq(F-t0,d,true));
        int k=e-d;
        assert(hiD<F && k*E<F);
        I h2=sq(hiD);
        I h4=lo(lo(hiD,hiD),lo(hiD,hiD));
        I cosine=divq(h2,2,true)-lo(h4,F-divq(h2,30,true))/24;
        I s2=lo(loD,loD);
        I sine=lo(loD,F-divq(sq(loD),6,true)+lo(lo(s2,s2),F-divq(sq(loD),42,true))/120);
        tau=min(tau,ratio(ratio(k*E,F-k*E)+cosine,sine));
        H=max(H,F-k*e*E-divq(sq(hiD),8,true));
    }
    if(den>=16){
        I unit=I(d)*e*den;
        auto covers=[&](I level){
            vector<pair<I,I>> arcs;
            I r=F;
            for(int j=0;j<=4*n && r>=level;j++){
                I left=(j*(p*I(e)*den+ii))%unit,right=left+j*(jj-ii);
                I u=downroot(W(2)*(F-ratio(level,r))*F);
                I rad=divq(W(u)*unit,2*PU);
                if(right-left<=2*rad){
                    for(int t=-1;t<=1;t++)arcs.emplace_back(right-rad+t*unit,left+rad+t*unit);
                }
                r=lo(r,F-E);
            }
            sort(arcs.begin(),arcs.end());
            I end=0;
            for(auto [a,b]:arcs)if(a<=end)end=max(end,b);
            return end>=unit;
        };
        I high=F;
        for(int iter=0;iter<13;iter++){
            I test=(H+high)/2;
            if(covers(test))H=test;else high=test;
        }
    }
    if(den>=128 && t0>0 && d<=9){
        I x=F;
        for(int k=0;k<d;k++)x=lo(x,F-E);
        I hi=ratio(ratio(F-x,x)+divq(sq(D),2,true),lo(D0,F-divq(sq(D),6,true)));
        forward=min(forward,hi);
        tau=min(tau,hi);
    }
    I ta=sq(tau);
    I eta=tau-lo(lo(tau,tau),lo(tau,pospart(F/3-divq(ta,5,true))));
    int start=divq(PL,eta,true);
    if(e==d+1)start=max(start,d+1);
    // Greedy angular reach in angle minus log radius divided by c.
    if(d>=6 && den>=32 && e*E<F && tau<500*m){
        I angle=divq(W(2)*PU*(F-t0),d*F,true);
        I rev=ratio(ratio(ratio(e*g,F-e*E),2*PL/d)+(angle+1)/2,F-divq(sq(angle),6,true));
        bool reverse=tau<forward;
        I c=reverse?forward:max(tau,rev);
        if(c<=600*m){
            I width=2*eta+ratio(sq(c-tau),2*c);
            I unit=I(d)*e*den;
            I reach=0;
            for(int k=0;k<=n && reach<2*PL;k++){
                start=max(start,k+1);
                I top=reach+width;
                for(int l=1;l<=n;l++){
                    I v=(l*(p*I(e)*den+ii))%unit;
                    if(reverse)v=(unit-(l*(p*I(e)*den+jj))%unit)%unit;
                    I x=divq(W(2)*PL*v,unit);
                    if(x<=reach || x>=top)continue;
                    I right=divq(W(2)*PU*(v+l*(jj-ii)),unit,true);
                    I L=x-reach,D=l*ratio(E,F-E);
                    if(D>=up(width,L))continue;
                    I slope=ratio(D,L);
                    I Y=pospart(c+slope-L/2);
                    I penalty=ratio(D+divq(sq(Y),2,true),c);
                    if(slope+divq(L,2,true)<=c)penalty=min(penalty,2*slope);
                    top=min(top,right+penalty);
                }
                reach=top;
            }
        }
    }
    // Stochastic hull dimension, Kirkland--Laffey--Smigoc Theorem 4.2 and 4.3.
    if(den>=16){
        I unit=I(d)*e*den,left=p*I(e)*den+ii,right=left+(jj-ii);
        for(int v=max(start,3);v<n;v++){
            I a=0,q=1,b=1,s=1;
            for(I l=1;l<=v;l++){
                I u=l*left/unit,w=divq(l*right,unit,true);
                if(u*q>a*l){a=u;q=l;}
                if(w*s<b*l){b=w;s=l;}
            }
            if(b*q-a*s!=1 || q+s<=v || min(q,s)<2)continue;
            I mult=v/min(q,s);
            if(max(q,s)<mult)continue;
            I x=divq(W(PL)*(q*left-a*unit),unit*(q>s?mult:1));
            I y=divq(W(PL)*(b*unit-s*right),unit*(s>q?mult:1));
            if(x+y>F)continue;
            auto sn0=[](I t){return lo(t,F-divq(sq(t),6,true));};
            if(mult*4*lo(lo(sn0(x),sn0(y)),sn0(x+y))>up(2*PU,E))start=v+1;
        }
    }
    if(start>upperHull){Result done;done.start=n+1;done.ok=true;return done;}
    start=max(start,lowerHull);
    H=max(H,F-(2*d-2)*E-max(divq(upperHull*sq(tau),2*d,true),divq(sq(D),2,true)));
    if(den>=128 && tau<=300*m){
        I slack=2*upperHull*eta-2*PL;
        assert(slack>=0);
        I variance=up(2*tau,slack);
        I drop=0;
        for(int k=1;k<upperHull;k++){
            I s=divq(W(k)*slack,upperHull,true)+root(W(variance)*F*k*(upperHull-k)/upperHull+1);
            I q=min(s,k*tau);
            drop=max(drop,up(tau,q)-divq(lo(q,q),2*k));
        }
        H=max(H,lo(F-drop,F-divq(sq(eta),2,true)));
    }
    if(d<=15 && d*E<F){
        I debit=divq(upperHull*sq(tau),2*d,true);
        I fall=max(debit,divq(sq(D),2,true));
        I recovered=F;
        for(int k=1;k<d;k++)recovered=lo(recovered,F-E);
        I factor=F-fall;
        if(debit<=200*m)factor=min(F-divq(sq(D),2,true),F-debit+lo(lo(debit,debit),F-divq(debit,3,true))/2);
        if(factor>0)H=max(H,lo(recovered,factor));
    }
    Result res;res.start=start;res.H=H;res.E=E;
    if(start>n){res.ok=true;return res;}
    if(start<9 || H<720*m)return res;
    bool inputs=2*n*n*E<=6000*m && 2*n*n*d*E<=80*F;
    // d|1-z|>=2r*pi(1-1/e)(1-pi²/(6d²)), d|1-z²|>=4r²(1-2/e)
    I chord=lo(lo(2*PL,F-ratio(1,e)),lo(F-E,F-divq(sq(PU),6*d*d,true)));
    inputs=inputs && 2*n*n*d*E<=14*chord && 4*lo(lo(F-E,F-E),F-ratio(2,e))>3500*m;
    bool strong=false,exact=false,zz373=false;
    if(d==2){
        I zz=lo(lo(F-2*E,2*PL/e),F-divq(sq(D),6,true));
        zz373=zz>=up(373*m*n,2*f);
        exact=zz>=up(420*m*n,2*f);
        strong=zz>=up(390*m*n,2*f);
        inputs=2*n*n*E<=8000*m &&
               zz>=up(300*m*n,2*f) && 2*n*n*E<=lo(4100*m,F+lo(F-E,F-divq(sq(D),8,true)));
    }
    int N=n*bins+1,K=!step?1:(22);
    vector<I> hist(start,H),caps,drops,best(N,0);
    vector<vector<I>> series;
    if(den>=16){
        I unit=I(d)*e*den;
        vector<I> radii,angles;
        I r=F,fac=F-divq(sq(eta),2,true);
        for(int j=0;j<=min(15,n-1);j++){
            I w=root(W(2)*(F-r)*F);
            angles.push_back(ratio(w,F-divq(F-r,3,true)));
            radii.push_back(r);
            r=lo(r,F-E);
            vector<I> list;
            for(int i=0;i<=j;i++){
                I sep=2*PL;
                for(int l=0;l<=j;l++)if(l!=i){
                    int a=abs(l-i);
                    auto dst=[&](I w){I r=a*(p*I(e)*den+w)%unit;return min(r,unit-r);};
                    I lower=divq(W(min(dst(ii),dst(jj)))*2*PL,unit);
                    sep=min(sep,lower-angles[i]-angles[l]);
                }
                if(sep<=0){list.clear();break;}
                I v=radii[i];
                for(int k=0;k<start;k++){
                    if(k && lo(eta,pospart(sep-2*k*eta))<=ratio(F-radii[i],radii[i]))break;
                    list.push_back(v);
                    v=lo(v,fac);
                }
            }
            if(list.empty())break;
            if(int(list.size())>n){res.ok=true;return res;}
            sort(list.rbegin(),list.rend());
            for(int k=0;k<min(start,int(list.size()));k++)hist[k]=max(hist[k],list[k]);
        }
    }
    I ceiling=F,missing=0;
    bool fallback=false;
    struct Anchor{int k;I bad,spent,init,high;};
    vector<Anchor> anchors;
    I carried=E*(start-1);
    vector<vector<I>> wd(28,vector<I>(N,-F));
    vector<vector<I>> open(3,vector<I>(N)),fresh=open;
    vector<I> debt(24,0),oldcost,oldbreak,oldmax,oldbefore;
    auto sieve=[&](const vector<I>& low){
        if(den<1024 || branch<100 || goal)return false;
        int a=(branch-100)/1296%36,c=(branch-100)%36;
        int b=(branch-100)/1296/36,f=(branch-100)/36%36;
        int width=max(M<n && M>=start?b-a:1,e<n && e>=start?f-c:1);
        const I lev[]={0,600,800,900,1000,1100,1200,1300,1400,1500,1600,1700,1800,1900,2000,2200,2400,2700,3000,3250,3600,3900,4000,4100,4200,4300,4400,4500,4600,4700,4800,4935,5200,5700,6400,50000};
        if(d==5 && e==12 && a>=33 && start<=15 && low.size()>=15 && ii*1024>=500*den && jj*1024<=590*den){
            int L[]={1000,989,978,967,957,945,935,839,839,839,839,839,720,720,720};
            bool ok=true;for(int i=0;i<15;i++)if(low[i]<L[i]*m)ok=false;
            if(ok)return true;
        }
        if(d==3 && e==14 && start<=14 && ii*1024>=409*den && jj*1024<=610*den && c>=33 && low.size()>=14){
            int L[]={1000,984,968,952,936,920,904,888,872,760,760,760,720,720};
            bool ok=true;for(int i=0;i<14;i++)if(low[i]<L[i]*m)ok=false;
            if(ok)return true;
        }
        Sieve engine{n,start,p,e,d,ii,jj,den,E};
        if(start==lowerHull && start==upperHull)engine.disk=H;
        vector<I> pad=low,edges=caps;
        assert(int(low.size())<=n && int(caps.size())<=n-start);
        pad.resize(n,0);edges.resize(n-start,F);
        bool pay=engine.check(pad,edges,lev[a]*m/M,lev[c]*m/e,false,width>3?6:width>1?44:3700);
        if(!pay && width==1 && trace){cerr<<"miss "<<a<<" "<<c<<" "<<start<<" "<<engine.left<<" ";for(I x:low)cerr<<x/m<<" ";cerr<<"C ";for(I x:caps)cerr<<(x+m-1)/m<<" ";cerr<<endl;}
        return pay;
    };
    for(int h=start;h<=n;h++){
        I z=hist.back();res.last=h;res.z=z;
        I gref=F,pref=0,refFloor=0;
        if((!anchors.empty() || h*z<4500*m) && z>5*m){
            I unit=I(d)*e*den;
            auto temp=anchors;if(h*z<4500*m)temp.push_back({0,0,0,0,F});
            for(auto a:temp){
                int j=h-a.k;
                auto dst=[&](I w){I r=j*(p*I(e)*den+w)%unit;return min(r,unit-r);};
                I u=divq(W(min(dst(ii),dst(jj)))*F,unit);
                I top=a.high;
                if(z>top){res.ok=true;res.last=n;return res;}
                I Q=j*ratio(F,top),L=j*top,Y=up(a.init+up(E,L),Q);
                I wt=F,path=0,local=z;
                for(int l=h-1;l>=a.k;l--){
                    if(hist[l]>top){res.ok=true;res.last=n;return res;}
                    Q+=ratio(F,hist[l])-divq(W(F)*F,top);
                    L-=top-hist[l];
                    Y=max(Y,up(a.init+up(E,L),Q));
                    if(l<h-1){
                        path+=l+1<start?F:caps[l+1-start];
                        wt+=divq(W(z)*F,min(top,z+path));local+=min(top,z+path);
                    }
                }
                auto cubic=[&](int low,I top0){
                    I u=ratio(F,top0),v=divq(W(F)*F,top0);
                    I q=(h-low)*v,c=(h-low)*up(sq(u),u),best=0;
                    for(int t=h;t>=low;t--){
                        if(t<h){
                            I x=ratio(F,hist[t]);
                            q+=divq(W(F)*F,hist[t])-v;
                            c+=up(sq(x),x)-lo(lo(v,v),v);
                        }
                        best=max(best,ratio(ratio(ratio(c,q),q),q));
                    }
                    return best;
                };
                I third=cubic(a.k,top),allthird=a.k?cubic(0,F):third;
                auto factor3=[&](I x,I angle,I mu){
                    return F+up(min(x,up(sq(angle),mu)),divq(F,12,true)+divq(x,20,true));
                };
                if(h<n && a.k>=6 && j>=3 && z<600*m && den>=128){
                    I norm=0;
                    for(int l=0;l<a.k;l++)norm+=ratio(F,hist[l]);
                    auto first=[&](I w){I r=a.k*(p*I(e)*den+w)%unit;return min(r,unit-r);};
                    I v=min(F/2,divq(W(first(ii)+a.k*(jj-ii))*F,unit,true));
                    I initial=E*a.k+divq(up(2*sq(PU),up(F-E,sq(v))),a.k,true);
                    for(int pt=50;pt>=10;pt-=2){
                        I target=10*pt*m;
                        if(target<u)continue;
                        I cost=up(2*sq(PU),up(F-E,sq(target-u)));
                        I left=initial+divq(up(cost,top),j,true);
                        auto price=[&](I prod,I mu){
                            I lam=min(F,divq(W(700*m)*prod,up(2*PU,target)));
                            I x=sq(ratio(up(up(2*PU,target),lam),prod));
                            I coeff=factor3(x,up(up(2*PU,target),lam),mu);
                            return lo(2*lo(PL,PL),lo(lo(target,target),lo(lam,2*F-up(lam,coeff))));
                        };
                        I tail=price(wt,third),whole=price(wt+a.k*z,allthird);
                        I high=left+up(E,j*top);
                        if(high>=gref)continue;
                        bool pass=true;
                        I one=lo(F-a.bad,tail),two=lo(a.bad,whole);
                        I c0=pospart(one-cost);
                        I rhs=initial+divq(up(pospart(cost-one),top),j,true);
                        I q=j*ratio(F,top),l=j*top;
                        for(int k=h;k>=a.k;k--){
                            if(k<h){q+=ratio(F,hist[k])-divq(W(F)*F,top);l-=top-hist[k];}
                            I wholepaid=divq(W(two)*F,q+norm);
                            if(initial+up(E,l)>=divq(W(pospart(tail-cost))*F,q) ||
                               rhs+up(E,l)>=divq(W(c0)*F,q)+wholepaid){pass=false;break;}
                            high=max(high,ratio(pospart(left+up(E,l)-wholepaid),F-a.bad));
                        }
                        if(pass)gref=min(gref,high);
                    }
                }
                if(h==n && a.k>=6 && j>=3){
                    I norm=0;
                    for(int l=0;l<a.k;l++)norm+=ratio(F,hist[l]);
                    auto first=[&](I w){I r=a.k*(p*I(e)*den+w)%unit;return min(r,unit-r);};
                    I turn=min(F/2,divq(W(first(ii)+a.k*(jj-ii))*F,unit,true));
                    I amount=F/2-u;
                    I maxleft=E*a.k+divq(up(2*sq(PU),up(F-E,sq(turn))),a.k,true);
                    I cost=up(2*sq(PU),up(F-E,sq(amount)));
                    auto price=[&](I prod,I mu){
                        I lam=min(F,divq(W(700*m)*prod,PU));
                        I x=sq(ratio(up(PU,lam),prod));
                        I coeff=factor3(x,up(PU,lam),mu);
                        return lo(2*lo(PL,PL),lo(lam,2*F-up(lam,coeff)))/4;
                    };
                    I tail=price(wt,third),whole=price(wt+a.k*z,allthird);
                    bool pass=true;
                    for(I prob:{0LL,a.bad}){
                        I one=lo(F-prob,tail),two=lo(prob,whole);
                        I c0=pospart(one-cost);
                        I initial=maxleft+divq(up(pospart(cost-one),top),j,true);
                        I q=j*ratio(F,top),l=j*top;
                        for(int k=h;k>=a.k;k--){
                            if(k<h){q+=ratio(F,hist[k])-divq(W(F)*F,top);l-=top-hist[k];}
                            if(initial+up(E,l)>=divq(W(c0)*F,q)+divq(W(two)*F,q+norm)){pass=false;break;}
                        }
                    }
                    if(pass){res.ok=true;res.last=n;return res;}
                }
                for(int pt=1;pt<=50;pt++){
                    I turn=10*pt*m;
                    I lam=min(F,divq(W(700*m)*wt,up(2*PU,turn)));
                    I B=ratio(up(2*PU,up(lam,turn)),wt);
                    I coeff=factor3(sq(B),up(2*PU,up(lam,turn)),third);
                    I A=lo(2*lo(PL,PL),lo(lo(turn,turn),lo(lam,2*F-up(lam,coeff))));
                    I cost=up(2*sq(PU),sq(pospart(turn-u)));
                    if(lo(F-a.bad,A)<=Y+cost)continue;
                    I bound=a.init+up(E,j*top)+divq(up(cost,top),j,true);
                    gref=min(gref,ratio(bound,F-a.bad));
                    refFloor=max(refFloor,z-ratio(a.init+up(E,local)+divq(W(cost)*z,wt,true),F-a.bad));
                    pref=max(pref,F-a.bad-ratio(Y+cost,A));
                }
            }
        }
        if(gref<F && h==n){res.ok=true;res.last=n;return res;}
        I range=h*z;
        if(!fallback && range<4500*m && range>=3400*m){
            I path=0,sum=0;
            for(int t=h-1;t>=0;t--){
                if(t<h-1)path+=t+1<start?F:caps[t+1-start];
                sum+=divq(W(z)*F,min(F,z+path));
            }
            range=max(range,sum);
        }
        if(range<4500*m)fallback=true;
        if(fallback && h<n && !anchors.empty() && gref<F && !goal){
            I next=max(z-gref,refFloor);
            if(next>0 && (h+1)*next<4500*m){
                caps.push_back(gref);
                hist.push_back(next);
                continue;
            }
        }
        if(fallback){
            vector<I> rem=hist;
            for(int k=h;k<=n;k++){
                I z0=rem.back();
                if(z0<=0){if(sieve(rem)){res.ok=true;res.last=n;}return res;}
                I unit=I(d)*e*den;
                auto dist=[&](I j){I x=(k*(p*I(e)*den+j))%unit;return min(x,unit-x);};
                I nu=divq(W(min(dist(ii),dist(jj)))*F,unit),cap=F;
                for(int l=1;l<=70;l++){
                    I S=lo(z0,10*m*l),B=0;
                    for(I r:rem){
                        I u=ratio(S,r),y=sq(u);
                        B+=divq(up(up(S,u),F+divq(y,12,true)+divq(sq(y),20,true)),2,true);
                    }
                    I top=min(F/2-nu,divq(W(k)*S*F,2*PU));
                    for(int pt=0;pt<=8;pt++){
                        I x=top*pt/8;
                        I penalty=divq(up(2*sq(PU),sq(x)),k,true);
                        if(lo(lo(2*PL,nu+x),S)>B+k*E+penalty){
                            cap=min(cap,k*E+penalty);break;
                        }
                    }
                }
                if(k==h)cap=min(cap,gref);
                if(cap==F && den>=256)cap=endpoint(rem,caps,start,nu,E,k==n);
                if(cap==F){if(k==n-1){rem.push_back(0);caps.push_back(F);}if(sieve(rem)){res.ok=true;res.last=n;}return res;}
                if(k==n){res.ok=true;res.last=n;return res;}
                I better=den>=256 ? onward(rem,caps,start,nu,E,z0-cap,cap):z0-cap;
                rem.push_back(better);
                caps.push_back(cap);
            }
            assert(false);
        }
        I L=h*F,Q=L,T=h*h*F,L2=L,Q2=L,Z=F;
        for(auto it=hist.rbegin();it!=hist.rend();++it){
            I b=*it,b2=lo(b,b);
            L-=F-b;Q+=ratio(F,b)-F;T=max(T,up(L,Q));
            L2-=F-b2;Q2+=ratio(F,b2)-F;Z=max(Z,divq(W(L2)*Q2,W(h)*h*F,true));
        }
        if(missing>0 || ceiling<F){
            I mt=0,mz=0,l=0,q=0,l2=0,q2=0;
            for(int t=0;t<h;t++){
                I high=F;
                for(auto &a:anchors)if(t>=a.k)high=min(high,a.high);
                if(hist[t]>high){res.ok=true;res.last=n;return res;}
                l+=high;q+=ratio(F,high);l2+=sq(high);q2+=ratio(F,lo(high,high));
            }
            mt=up(l,q);mz=divq(W(l2)*q2,W(h)*h*F,true);
            for(int t=h-1;t>=0;t--){
                I high=F;
                for(auto &a:anchors)if(t>=a.k)high=min(high,a.high);
                I low=hist[t];
                l-=high-low;q+=ratio(F,low)-divq(W(F)*F,high);
                l2-=lo(high,high)-sq(low);
                q2+=ratio(F,lo(low,low))-divq(W(F)*F,sq(high));
                mt=max(mt,up(l,q));mz=max(mz,divq(W(l2)*q2,W(h)*h*F,true));
            }
            T=min(T,mt);Z=min(Z,mz);
        }
        I V=ratio(h*F,L2);
        res.V=V;res.Z=Z;
        I A=ratio(up(E,T),2*lo(PL,PL));
        I unit=I(d)*e*den;
        auto dist=[&](I j){I x=(h*(p*I(e)*den+j))%unit;return min(x,unit-x);};
        I nu=divq(W(min(dist(ii),dist(jj)))*F,unit);
        // sinc^2(angle/2)>=1-angle²/12, |angle|<=asin(pi/(h z))
        I a2=sq(ratio(PU,range));
        assert(a2<=490*m);
        I sig=F-divq(ratio(a2,F-a2),12,true);
        I cap=F;
        I gainfloor=0;
        bool signedok=gref<F;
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
                I top=z,total=z,inv=divq(W(F)*F,z);
                for(int l=h-2;l>=0;l--){
                    top=min(F,top+(l+1<start?F:caps[l+1-start]));
                    total+=top;inv+=divq(W(F)*F,top);
                }
                gainfloor=z-up(E,total)-divq(W(up(c,sq(x)))*F,inv,true);
            }
        }
        cap=min(cap,gref);
        I zturn=divq(W(min(I(p)*e*den+ii,unit-I(p)*e*den-jj))*PL,unit);
        I actual=2*lo(F-E,lo(zturn,F-divq(sq(zturn),6,true)));
        I z2=(2*(p*I(e)*den+ii))%unit,y2=(2*(p*I(e)*den+jj))%unit;
        I phi=divq(W(min(min(z2,unit-z2),min(y2,unit-y2)))*PL,unit);
        I actual2=2*lo(F-2*E,lo(phi,F-divq(sq(phi),6,true)));
        inputs=inputs || (d>=3 && 2*n*n*E<=6*F && 2*n*n*E<=14*actual && up(43750000000LL,2*n*n*E)<=actual2);
        bool seven=d>=3 && 2*n*n*E<=6600*m && 2*n*n*E<=4*actual && up(200*m,2*n*n*E)<=actual2;
        bool eight=d>=3 && 2*n*n*E<=3150*m && 2*n*h*E<=2*actual && up(80*m,2*n*n*E)<=actual2;
        bool nine=d>=3 && 2*n*n*E<=(h<=15?4600*m:4*F) && 2*n*h*E<=lo(h==13?1500*m:6500*m,actual) && up(h==13?90*m:70*m,2*n*n*E)<=actual2;
        bool thirteen=d>=3 && inputs && (h>=11 && h<=14) && 2*n*n*E<=4500*m && 2*n*h*E<=2*actual && up(280*m,2*n*n*E)<=actual2;
        bool fourteen=d>=3 && inputs && (h>=11 && h<=15) && 2*n*n*E<=(h==13?5350:5200)*m && 2*n*h*E<=lo(6500*m,actual) && up(150*m,2*n*n*E)<=actual2;
        bool sixteen=d>=3 && inputs && 2*n*n*E<=5200*m && 2*n*h*E<=lo(4500*m,actual) && up(150*m,2*n*n*E)<=actual2;
        I bank=0,dual=F;
        if(inputs || seven)for(auto b:banks)if((inputs || b.mode==7 || b.mode==15) && n>=b.n && ((seven && b.mode==15 && b.h==h) || (sixteen && b.mode==16 && b.h==h) || (thirteen && b.mode==13) || (fourteen && b.mode==14) || (d==2 && b.mode==12 && b.h==h) || (nine && b.mode==9) || (seven && b.mode==7) || (eight && b.mode==8) || (exact && b.mode==10 && b.h==n && h==n) || (strong && b.mode==6) || (d==2?(b.mode==1 && b.h==h && zz373):b.mode==2) || (d>=3 && b.mode==5) || (d>=3 && b.mode==3 && 2*n*n*E<=3*actual) || (d>=3 && b.mode==4 && 2*n*n*E<=3*F && 2*n*h*d*E<=7*chord)) && (!b.full || h==n) &&
           h>=b.h && (b.h>15 || h==b.h) && (b.h>=20 || h<20) && z>=b.r*m && Z<=b.z*m && V<=b.v*m){
            I bound=((b.mode==9 || b.mode>=13)?b.k*m:b.k*F)+b.kz*(Z-F);
            if(b.mode==1 || b.mode==9 || b.mode>=12){
                I D=divq(bound,h,true),term=up(b.mode>=15?350*m:b.mode>=13?250*m:(b.mode==9?300*m:600*m),D);
                if(lo(z,z)>term)dual=min(dual,ratio(D,z+downroot(W(z)*z-W(term)*F)));
            }
            if(!bank || bound<bank)bank=bound;
        }
        if((inputs || seven) && !signedok && (!bank || ((h<=14 || d==2) && dual>400*m))){
            vector<Bank> pool;
                for(auto b:banks)if((inputs || b.mode==7 || b.mode==15) && ((seven && b.mode==15 && b.h==h) || (sixteen && b.mode==16 && b.h==h) || (thirteen && b.mode==13) || (fourteen && b.mode==14) || (d==2 && b.mode==12 && b.h==h) || (nine && b.mode==9) || (seven && b.mode==7) || (eight && b.mode==8) || (exact && b.mode==10 && b.h==n && h==n) || (strong && b.mode==6) || (d==2?(b.mode==1 && b.h==h && zz373):b.mode==2) || (d>=3 && b.mode==5) || (d>=3 && b.mode==3 && 2*n*n*E<=3*actual) || (d>=3 && b.mode==4 && 2*n*n*E<=3*F && 2*n*h*d*E<=7*chord)) &&
                   (!b.full || h==n) && h>=b.h && (b.h>15 || h==b.h) && (b.h>=20 || h<20))pool.push_back(b);
            vector<I> path(h,0),limit(h);
            for(int t=h-2;t>=0;t--){
               I edge=t+1<start?F:caps[t+1-start];
               path[t]=path[t+1]+2*edge-lo(edge,edge);
            }
            for(int t=0;t<h;t++)limit[t]=F-lo(hist[t],hist[t]);
            I top=path[0]+F;
            I worstK=0,worstD=0;
            I stepS=(den>=512 && ((d==2 && h==21) || (d==5 && h==20) || (d==12 && h==13))) ? m/6 : m;
            for(I low=L2/h;low<F && !pool.empty();low+=stepS){
                I high=min(low+stepS,F), budget=h*(F-low), inv=h*F;
                for(auto it=hist.rbegin();it!=hist.rend() && budget>0;++it){
                    I b2=lo(*it,*it),t=min(F-b2,budget);
                    inv+=ratio(t,b2);
                    budget-=t;
                }
                I rho2=lo(z,z);
                if(den>=128 && h>start){
                    I target=h*(F-low),bottom=0;
                    while(top-bottom>100000){
                        I mid=(top+bottom)/2,total=0;
                        for(int t=h-1;t>=0 && path[t]<mid;t--)total+=min(limit[t],mid-path[t]);
                        if(total>=target)top=mid;
                        else bottom=mid;
                    }
                    I bound=h*F;
                    for(int t=h-1;t>=0 && path[t]<top;t--){
                        I x=min(limit[t],top-path[t]);
                        bound+=ratio(x,F-x);
                    }
                    inv=min(inv,bound);
                    rho2=max(rho2,F-top);
                }
                I upperZ=min(Z,divq(W(high)*inv,h*F,true));
                I bestK=0,bestD=F;
                for(auto b:pool)if(rho2>=up(high,sq(b.r*m)) &&
                   upperZ<=b.z*m && lo(low,b.v*m)>=F){
                    I bound=up(high,((b.mode==9 || b.mode>=13)?b.k*m:b.k*F)+b.kz*(upperZ-F));
                    if(!bestK || bound<bestK)bestK=bound;
                    I D=divq(bound,h,true),term=up(b.mode>=15?350*m:b.mode>=13?250*m:b.mode==9?300*m:(b.mode==12 || b.mode==1)?600*m:F,D);
                    I zlocal=max(z,downroot(W(rho2)*F));
                    if(lo(zlocal,zlocal)>term)bestD=min(bestD,ratio(D,zlocal+downroot(W(zlocal)*zlocal-W(term)*F)));
                }
                if(!bestK){worstK=0;break;}
                worstK=max(worstK,bestK);worstD=max(worstD,bestD);
            }
            if(worstK){
                bank=bank?min(bank,worstK):worstK;
                dual=min(dual,worstD);
            }
        }
        // A second pass when the terminal tilt is close to sharp.
        if(goal==h && out){*out=hist;if(margins)*margins=caps;}
        const I choice[]={5300,5900,5000,3500,2500,4200,1600};
        const I levels[]={0,600,800,900,1000,1100,1200,1300,1400,1500,1600,1700,1800,1900,2000,2200,2400,2700,3000,3250,3600,3900,4000,4100,4200,4300,4400,4500,4600,4700,4800,4935,5200,5700,6400,50000};
        int key=branch>=100?(branch-100)/(h==M?1296:1):0;
        int band=branch>=100?key%36:-1,upper=(key/36)%36;
        I split=band>=0?levels[band]*m:choice[max(branch,0)/4]*m;
        bool active=split>=5*F && !goal && !prior && branch>=0 && (band>=0 || (branch & (h==M?1:2))) && (h==e || h==M) && den>=16;
        if(h<n && branch>=0 && (h==M || h==e)){
            if(band>=0)cap=min(cap,divq(levels[upper]*m,h,true));
            else if(!(branch & (h==M?1:2)))cap=min(cap,divq(split,h,true));
        }
        I extraFloor=0;
        if(active || (!goal && (h==n || cap>divq(5*F,h,true)) && (!signedok || (h+1==n && z<400*m && cap+90*m>z && den>=256)) && (!bank || (h<n && bank>12*F && den>=128)) && den>=16 && h>=15)){
            vector<I> saved=hist,running=caps;
            bool sweep=!active && h<n && (h+4>=n || h==e || h==M || h==d) && den>=256;
            I cut0=0,joined=F;
            for(int pass=sweep && h+1==n && z<400*m ? -5:0;pass<(sweep?((d==2 && h+1==n)?18:10):1);pass++){
            I target=pass<0?(10-15*pass)*m:0;
            I point=pass?(150+35*pass)*m:150*m;
            if(target && extraFloor>=target)break;
            if(!target && pass==0){hist=saved;running=caps;}
            if(sweep && !target){
                point=max(point,divq(5*F,h,true));
                if(pass && point<=cut0)continue;
                joined=min(joined,hist.back()-point);
                cut0=point;
            }
            for(int round=0;round<22;round++){
            I z=hist.back();
            vector<I> cond2(3*n+2,0);
            I restrict=max((trialG==160*m && h<43?280*m:trialG),divq(5*F,h,true));
            if(sweep)restrict=point;
            if(active)restrict=divq(split,h,true);
            vector<I> omega(h+1);
            I gate=h*restrict;
            if(target){
                assert(z>target);
                restrict=z-target;
                for(int l=h-1;l>=0;l--){
                    I path=l+1==h?0:omega[l+1]+(l+1<start?F:running[l+1-start]);
                    omega[l]=path;
                }
                for(int l=h-1;l>=0;l--)omega[l]=omega[l+1]+divq(W(z)*F,min(F,z+omega[l]));
                gate=divq(W(omega[0])*restrict,z);
                if(gate<=sq(PU)/2)break;
            }
            assert(gate>sq(PU)/2);
            I T=h*h*F,L=h*F,Q=h*F;
            for(auto it=hist.rbegin();it!=hist.rend();++it){
                L-=F-*it; Q+=ratio(F,*it)-F; T=max(T,up(L,Q));
            }
            I A=ratio(up(E,T),2*lo(PL,PL));
            I a2=sq(ratio(PU,range));
            I sig=F-divq(ratio(a2,F-a2),12,true);
            I xx=F/2-nu,base=sig/4;
            vector<pair<vector<I>,vector<I>>> profiles;
            if(den>=128){
                vector<I> path(h,0);
                for(int t=h-2;t>=0;t--)path[t]=path[t+1]+(t+1<start?F:running[t+1-start]);
                for(int t=0;t<h;t++)for(I level:{hist[t]-path[t],F-path[t]}){
                    vector<I> sums(h+1),rec(h+1);
                    for(int l=0;l<h;l++){
                        I r=max(hist[l],min(F,level+path[l]));
                        sums[l+1]=sums[l]+r;rec[l+1]=rec[l]+ratio(F,r);
                    }
                    profiles.emplace_back(move(sums),move(rec));
                }
            }
            if(!profiles.empty()){
                I best=0;
                for(auto const& [ls,qs]:profiles)best=max(best,up(ls[h],qs[h]));
                A=min(A,ratio(up(E,best),2*lo(PL,PL)));
            }
            auto loss=[&](I x){
                I theta=lo(2*PL,x)/h;
                I q=lo(theta,theta);
                I factor=F-lo(q,F-divq(sq(theta),30,true))/12;
                return up(sq(x),up(F-E,factor));
            };
            I credit=pospart(lo(xx,xx)-loss(xx));
            vector<I> cube(h+1);
            for(int t=h-1;t>=0;t--){
                I r=ratio(F,hist[t]);cube[t]=cube[t+1]+up(sq(r),r);
            }
            auto debit=[&](I C,I count,I norm,I u2){
                I old=divq(ratio(u2,F-u2),12,true);
                if(u2>490*m)return old;
                I q=up(2*PU,C);
                I coeff=divq(F,12,true)+divq(u2,20,true);
                I third=ratio(ratio(ratio(norm,count),count),count);
                return min(old,up(up(sq(q),coeff),third));
            };
            sig=max(sig,F-debit(F/2,h*F,cube[0],a2));
            base=sig/4;
            vector<I> tail(h+1);
            for(int j=h-1;j>=0;j--)tail[j]=tail[j+1]+ratio(F,hist[j]);
            I v0=(h*(p*I(e)*den+ii))%unit,v1=(h*(p*I(e)*den+jj))%unit;
            int sign=2*v1<=unit?1:2*v0>=unit?-1:0;
            I vmax=divq(W(max(dist(ii),dist(jj)))*F,unit,true);
            for(int i=start;i<h;i++){
                int j=h-i;
                auto dist2=[&](I w){I r=j*(p*I(e)*den+w)%unit;return min(r,unit-r);};
                I u=divq(W(min(dist2(ii),dist2(jj)))*F,unit);
                I minang=pospart(u-up(xx,ratio(j*F,j*F+i*z)));
                I a=lo(2*PL,minang)/j;
                I yy=lo(lo(a,a),F-divq(sq(a),12,true))/2;
                I pair=divq(W(h)*j*lo(z,yy)*F,2*sq(PU));
                if(pair>base && pair>A+loss(xx)){
                    I prob=ratio(pospart(A+loss(xx)-base),pair-base);
                    if(h<n)prob+=ratio(h*E,restrict);
                    if(prob<F)cond2[i]=F-prob;
                }
                I turn0=0,turn1=0;
                if(sign && v0<=v1){
                    I tmin=sign>0 ? ii:jj;
                    I iv=sign*((i*(p*I(e)*den+tmin))%unit);
                    if(2*iv>unit)iv-=unit;
                    if(2*iv < -unit)iv+=unit;
                    turn0=(W(iv)*F)/unit-1;turn1=(W(iv+i*(jj-ii))*F)/unit+1;
                    I qmin=divq(W(i)*F*F,i*F+tail[i]);
                    // When both blocks close the shorter distances add to half a turn.
                    I lower=turn0+lo(F/2-vmax,qmin);
                    I upper=turn1+up(xx,ratio(i,h));
                    auto dst=[&](I a){a=(a+2*F)%F;return min(a,F-a);};
                    auto enforce=[&](I w0,I w1,I q0,I q1){
                        I q=(q0+q1)/2,w=(w0+w1)/2;
                        if(2*w<=q || w>F/2 || q>=F)return;
                        I a=min(divq(W(w)*F,q),divq(W(690*m)*h*z,2*PU));
                        I b=min(a,divq(W(F/2-w)*F,F-q));
                        auto pen=[&](I t){
                            I u=ratio(up(2*PU,t),h*z),s=sq(u);
                            assert(u<=700*m);
                            return up(sq(t),F+divq(s,12,true)+divq(sq(s),40,true)*2);
                        };
                        auto paid=[&](I x,I v){return lo(2*(a-b),x)+b-up(pen(a),v)-up(pen(b),F-v);};
                        I bound=min(paid(w0,q0),paid(w1,q1));
                        if(h<n)bound=min(bound,divq(W(gate)*F,2*sq(PU)));
                        if(bound>A+loss(xx) && bound>base)
                            cond2[i]=max(cond2[i],F-ratio(pospart(A+loss(xx)-base),bound-base));
                    };
                    I qmax=ratio(i,h);
                    auto mcut=[&](I q){return min(dst(turn0+lo(F/2-vmax,q)),dst(turn1+up(xx,q)));};
                    if((lower>=0 && upper<=F)||(lower>=-F && upper<=0))
                        enforce(mcut(qmin),mcut(qmax),qmin,qmax);
                    auto other=[&](I q){return min(dst(turn0+lo(F/2-vmax,q)+F/2),dst(turn1+up(xx,q)+F/2));};
                    if((lower>=-F/2 && upper<=F/2)||(lower>=F/2 && upper<=3*F/2))
                        enforce(other(qmax),other(qmin),F-qmax,F-qmin);
                    for(int point=515;point<=865;point+=10){
                        I c0=point*m;
                        if(turn0+lo(c0-vmax,qmin)<c0-F/2 || turn1+divq(i*(c0-nu),h,true)>F/2)continue;
                        I a2=sq(ratio(up(2*PU,c0),h*z));
                        if(a2>=F || up(sq(PU),2*sq(c0))>=(h==n?h*z:min(h*z,gate)))continue;
                        I sg=F-debit(c0,h*F,cube[0],a2);
                        I diff=lo(sg,lo(c0,c0))-A-loss(c0-nu);
                        if(diff>0)cond2[i]=max(cond2[i],divq(W(diff)*F,up(sg,2*c0-F)));
                    }
                }
                I Rmax=i*E,combined=F;
                for(int r:{50,100,150,200,300,400,500,700,1000}){
                    I b=r*m;
                    I count=j*F+divq(i*W(F)*F,F+b);
                    I budget=target?divq(W(omega[i]+divq(W(omega[0]-omega[i])*F,F+b))*restrict,z):lo(count,restrict);
                    if(h<n && budget<sq(PU)/2+1)continue;
                    I y2=sq(ratio(PU,lo(count,z)));
                    if(y2>=F || sq(PU)>=2*lo(count,z))continue;
                    I norm=cube[i]+ratio(ratio(ratio(cube[0]-cube[i],F+b),F+b),F+b);
                    I sigb=F-debit(F/2,count,norm,y2);
                    I need=lo(2*lo(PL,PL),pospart(sigb/4-loss(xx)));
                    I Lb=h*F+i*b,Qb=j*F+i*ratio(F,F+b);
                    auto residual=[&](){return pospart(up(E,Lb)-divq(W(need)*F,Qb));};
                    I value=residual();
                    for(int t=h-1;t>=0;t--){
                       I fac=t<i?F+b:F;
                       Lb-=lo(fac,F-hist[t]);
                       Qb+=ratio(ratio(F,hist[t])-F,fac);
                       value=max(value,residual());
                    }
                    if(!profiles.empty()){
                        I best=0;
                        for(auto const& [ls,qs]:profiles){
                            I lhs=ls[h]+up(b,ls[i]);
                            I rhs=qs[h]-qs[i]+ratio(qs[i],F+b);
                            best=max(best,pospart(up(E,lhs)-divq(W(need)*F,rhs)));
                        }
                        value=min(value,best);
                    }
                    Rmax=min(Rmax,ratio(value,b));
                    if(sign && v0<=v1 && nu>10*m){
                        I qmin=divq(W(i)*F*F,i*F+up(F+b,tail[i]));
                        I qmax=ratio(i*F,i*F+j*(F+b));
                        for(int pt:{510,520,530,545,565,600,650,700,780}){
                            I C=pt*m;
                            if(turn0+lo(C-vmax,qmin)<C-F/2 || turn1+up(C-nu,qmax)>F/2)break;
                            I requirement=up(2*sq(PU),sq(C));
                            if(requirement>=(h<n?min(budget,lo(count,z)):lo(count,z)))break;
                            I yb=sq(ratio(up(2*PU,C),lo(count,z)));
                            if(yb>=F)break;
                            I cost=up(2*sq(PU),up(sq(C),debit(C,count,norm,yb)));
                            I basecost=lo(2*lo(PL,PL),lo(nu,F-nu)+credit);
                            if(cost>=basecost)break;
                            I upper=value+ratio(pospart(need-(basecost-cost)),count);
                            if(up(upper,Qb)<lo(lo(4*lo(PL,PL),nu),C-F/2)){
                                combined=min(combined,ratio(upper,lo(b,nu)));break;
                            }
                        }
                    }
                }
                if(h==n && den>=128 && j>=7 && (i==M || i==e || i==d)){
                    I top=min(running[i-start],F-hist[i]);
                    for(I low=top-10*m;low>=70*m;low-=10*m){
                        I R=Rmax,high=F-low;
                        I left=i*F,recl=i*F;
                        I best=up(E,i*F);
                        auto dist3=[&](I w){I r=i*(p*I(e)*den+w)%unit;return min(r,unit-r);};
                        I v=divq(W(min(dist3(ii),dist3(jj)))*F,unit);
                        I s2=sq(ratio(PU,i*hist[i-1]));
                        if(s2>=490*m)break;
                        I sig0=F-debit(F/2,i*F,cube[0]-cube[i],s2);
                        for(int pt=1;pt<=50;pt++){
                            I C=pt*10*m;
                            I value=lo(2*lo(PL,PL),lo(sig0,lo(C,C)));
                            if(value>=lo(i*F,low))break;
                            I need=value-up(2*sq(PU),sq(pospart(C-v)));
                            if(need<=0)continue;
                            I O=up(2*sq(PU),sq(C));
                            if(O>=i*low)break;
                            left=i*F;recl=i*F;
                            best=0;
                            for(int l=i;l>=0;l--){
                                if(l<i){left-=F-hist[l];recl+=ratio(F,hist[l])-F;}
                                best=max(best,pospart(up(E,left)-divq(W(need)*F,recl)));
                            }
                            I den1=F-ratio(O,i*low);
                            if(den1>0 && W(best)*F<W(R)*den1)R=ratio(best,den1);
                        }
                        if(R>=low)break;
                        bool impossible=false;
                        I count=divq(W(j)*F*F,high);
                        I minproduct=F+divq(W(j-1)*z*F,high);
                        for(int pt=50;pt>=10;pt-=2){
                            I C=pt*10*m;
                            I t2=sq(ratio(up(2*PU,C),minproduct));
                            if(t2>=490*m)continue;
                            I sig1=F-debit(C,count,cube[i],t2);
                            I value=lo(sig1,lo(lo(C,C),F-ratio(R,low)));
                            I net=value-sq(pospart(C-u));
                            if(net<=0)continue;
                            I need=lo(2*lo(PL,PL),net);
                            I right=j*high,rec=j*ratio(F,high);
                            bool ok=true;
                            for(int l=h;l>=i;l--){
                                if(l<h){right-=high-hist[l];rec+=ratio(F,hist[l])-divq(W(F)*F,high);}
                                if(up(R+up(E,right),rec)>=need){ok=false;break;}
                            }
                            if(ok){impossible=true;break;}
                        }
                        if(!impossible)break;
                        combined=min(combined,low);
                    }
                }
                if(den>=128 && i*hist[i-1]>=4500*m){
                    auto firstdist=[&](I w){I r=i*(p*I(e)*den+w)%unit;return min(r,unit-r);};
                    I turn0=divq(W(min(firstdist(ii),firstdist(jj)))*F,unit);
                    I w=u,W1=min(F/2,w+divq(W(j)*(jj-ii)*F,unit,true)+1);
                    I y=sq(ratio(up(2*PU,W1),j*z));
                    if(y<490*m){
                        I s0=F-debit(F/2,i*F,cube[0]-cube[i],sq(ratio(PU,i*hist[i-1])));
                        I st=F-debit(W1,j*F,cube[i],y);
                        I longer=lo(st,lo(w,w));
                        I xx=F/2-turn0;
                        I extra=up(sq(xx),F-E);
                        vector<std::pair<I,I>> left,right;
                        auto make=[&](int a,int b,vector<std::pair<I,I>>& list){
                            I l=(b-a)*F,q=l;
                            list.emplace_back(l,q);
                            for(int k=b-1;k>=a;k--){
                                l-=F-hist[k];q+=ratio(F,hist[k])-F;
                                list.emplace_back(l,q);
                            }
                        };
                        make(0,i,left);make(i,h,right);
                        for(int wt:{300,600,1000,1500,2000}){
                            I b=wt*m,fac=F+b;
                            I count=j*F+divq(i*W(F)*F,fac);
                            if(h<n && up(2*sq(PU),divq(fac,4*i,true)+divq(sq(W1),j,true))>restrict)continue;
                            I norm=cube[i]+ratio(ratio(ratio(cube[0]-cube[i],fac),fac),fac);
                            I y2=sq(ratio(PU,lo(count,z)));
                            if(y2>490*m)continue;
                            I sigb=F-debit(F/2,count,norm,y2);
                            I broken=lo(sigb,lo(F/2-W1,F/2-W1));
                            auto test=[&](I P){
                                I a0=lo(F-P,s0/4)-extra;
                                if(a0<=0)return F;
                                I first=lo(2*lo(PL,PL),lo(fac,a0));
                                I last=lo(2*lo(PL,PL),lo(F-P,longer));
                                I both=lo(2*lo(PL,PL),lo(P,broken));
                                I worst=-F;
                                for(auto [l,q]:left){
                                    I u=up(E,up(fac,l))-divq(W(first)*F,q);
                                    I rec=ratio(q,fac);
                                    for(auto [L,Q]:right)
                                        worst=max(worst,u+up(E,L)-divq(W(last)*F,Q)-divq(W(both)*F,rec+Q));
                                }
                                return worst;
                            };
                            if(test(0)>=0)continue;
                            for(int pt:{150,180,210,240,270,300,330,360,400,440,480}){
                                I P=pt*m;
                                I value=test(P);
                                if(value==F)break;
                                combined=min(combined,max(ratio(Rmax,P),ratio(pospart(value),lo(P,b))));
                            }
                        }
                    }
                }
                if(d<10 && i%d==0 && den>=128 && sign && v0<=v1 && turn0>0 && turn1<nu && i*hist[i-1]>=4500*m){
                    auto firstdist=[&](I w){I r=i*(p*I(e)*den+w)%unit;return min(r,unit-r);};
                    I turn0=divq(W(min(firstdist(ii),firstdist(jj)))*F,unit);
                    I w=u,W1=min(F/2,w+divq(W(j)*(jj-ii)*F,unit,true)+1);
                    for(int pt0:{360,395,425,450,470,490,500}){
                    I S=pt0*m,T=F/2-S;
                    if(S<turn1)continue;
                    I y=sq(ratio(up(2*PU,T),j*z));
                    if(y<490*m){
                        I s0=F-debit(F/2,i*F,cube[0]-cube[i],sq(ratio(PU,i*hist[i-1])));
                        I st=F-debit(T,j*F,cube[i],y);
                        I longer=lo(st,lo(T,T));
                        I xx=S-turn0,extra2=up(sq(max(abs(W1-T),abs(w-T))),F-E);
                        I extra=up(sq(xx),F-E);
                        vector<std::pair<I,I>> left,right;
                        auto make=[&](int a,int b,vector<std::pair<I,I>>& list){
                            I l=(b-a)*F,q=l;
                            list.emplace_back(l,q);
                            for(int k=b-1;k>=a;k--){
                                l-=F-hist[k];q+=ratio(F,hist[k])-F;
                                list.emplace_back(l,q);
                            }
                        };
                        make(0,i,left);make(i,h,right);
                        for(int wt:{300,600,1000,1500,2000}){
                            I b=wt*m,fac=F+b;
                            I count=j*F+divq(i*W(F)*F,fac);
                            if(h<n && up(2*sq(PU),divq(up(fac,sq(S)),i,true)+divq(sq(T),j,true))>restrict)continue;
                            I norm=cube[i]+ratio(ratio(ratio(cube[0]-cube[i],fac),fac),fac);
                            I y2=sq(ratio(PU,lo(count,z)));
                            if(y2>490*m)continue;
                            I sigb=F-debit(F/2,count,norm,y2);
                            I broken=sigb/4;
                            auto test=[&](I P){
                                I a0=lo(F-P,lo(s0,lo(S,S)))-extra;
                                if(a0<=0)return F;
                                I first=lo(2*lo(PL,PL),lo(fac,a0));
                                I a1=lo(F-P,longer)-extra2;
                                I last=lo(2*lo(PL,PL),pospart(a1));
                                I both=lo(2*lo(PL,PL),lo(P,broken));
                                I worst=-F;
                                for(auto [l,q]:left){
                                    I u=up(E,up(fac,l))-divq(W(first)*F,q);
                                    I rec=ratio(q,fac);
                                    for(auto [L,Q]:right)
                                        worst=max(worst,u+up(E,L)-divq(W(last)*F,Q)-divq(W(both)*F,rec+Q));
                                }
                                return worst+divq(up(2*sq(PU),pospart(-a1)),j,true);
                            };
                            if(test(0)>=0)continue;
                            for(int pt:{240,270,300,330,360,400,440,480}){
                                I P=pt*m;
                                I value=test(P);
                                if(value==F)break;
                                combined=min(combined,max(ratio(Rmax,P),ratio(pospart(value),lo(P,b))));
                            }
                        }
                    }
                }
                }
                if((h==n || target) && den>=256 && !anchors.empty()){
                    for(auto a:anchors)if(i>a.k && h-a.k>=3 && a.bad<F){
                        I len=h-a.k,top=a.high;
                        auto dst=[&](I w){I r=len*(p*I(e)*den+w)%unit;return min(r,unit-r);};
                        I v=divq(W(min(dst(ii),dst(jj)))*F,unit);
                        for(int wt:{80,150,240,350,500,700,1000,1500,2200}){
                            I b=wt*m,fac=F+b;
                            I total=0,path=0;
                            for(int l=h-1;l>=a.k;l--){
                                if(l+1<h)path+=running[l+1-start];
                                I r=min(top,z+path);
                                total+=divq(W(z)*F,l<i?up(r,fac):r);
                            }
                            I turn=F/2;
                            if(target){
                                I budget=divq(W(total)*restrict,z);
                                turn=min(turn,downroot(W(divq(W(budget)*F,2*sq(PU)))*F));
                                if(turn<50*m)continue;
                            }
                            I cost=up(2*sq(PU),up(F-E,sq(pospart(turn-v))));
                            I lam=min(F,divq(W(700*m)*total,up(2*PU,turn)));
                            I u=ratio(up(up(2*PU,turn),lam),total);
                            I coeff=F+up(sq(u),divq(F,12,true)+divq(sq(u),20,true));
                            I sig0=lo(lam,2*F-up(lam,coeff));
                            I price=lo(2*lo(PL,PL),lo(F-a.bad,lo(sig0,lo(turn,turn))));
                            if(price<=cost)continue;
                            I need=price-cost;
                            I L=up(top,len*F+(i-a.k)*b);
                            I Q=(h-i)*ratio(F,top)+(i-a.k)*ratio(F,lo(top,fac));
                            I best=0;
                            for(int l=h;l>=a.k;l--){
                                if(l<h){
                                    I c=l<i?fac:F;
                                    if(hist[l]>top){res.ok=true;res.last=n;return res;}
                                    L-=lo(top-hist[l],c);
                                    Q+=ratio(F,lo(hist[l],c))-divq(W(F)*F,up(top,c));
                                }
                                best=max(best,pospart(up(fac,a.init)+up(E,L)-divq(W(need)*F,Q)));
                            }
                            Rmax=min(Rmax,ratio(best,b));
                        }
                    }
                }
                cond2[n+i]=Rmax;cond2[2*n+i]=combined;
            }
            vector<I> result,restr;
            auto reply=block(n,d,e,ii,jj,den,bins,step,trace,trialG,branch,h,0,0,restrict,&cond2,&result,&running,&hist,nullptr,&restr);
            if(target && (reply.ok || (int(result.size())==h && result.back()>=target+reply.gap))){
                extraFloor=max(extraFloor,target);
                cap=min(cap,F-target);
                break;
            }
            if(sweep && !target && reply.gap<F && int(result.size())==h){
                cap=min(cap,max(point,reply.gap));
                extraFloor=max(extraFloor,min(joined,result.back()-reply.gap));
            }
            if(reply.ok){
                if(active){res.ok=true;res.last=n;return res;}
                signedok=true;cap=min(cap,restrict);if(sweep)extraFloor=max(extraFloor,joined);break;}
            if(int(result.size())!=h)break;
            bool better=false;
            for(int t=0;t<int(restr.size());t++)if(restr[t]<running[t]){running[t]=restr[t];better=true;}
            for(int ix=0;ix<h;ix++)if(result[ix]>hist[ix]){hist[ix]=result[ix];better=true;}
            if(!better)break;
            }
            if(!target && (signedok || (sweep && point>=cap)))break;
            }
            if(active)return block(n,d,e,ii,jj,den,bins,step,trace,trialG,branch,0,0,0,0,nullptr,nullptr,nullptr,nullptr,&hist);
            hist=move(saved);
        }
        if((h==e || h==d) && h<n && cap>=500*m && den>=64 && z>=800*m){
            int stride=h==d?p:(h-(p*e+1)/d)%h;
            I u=divq(W(2)*PU*(h==d?jj:den-ii),I(d)*e*den,true);
            if(arcs(h,stride,u,z,500*m,h*E)<0)cap=500*m;
        }
        if(!signedok && !bank && cap==F && !(goal && h<goal) && den>=256)cap=endpoint(hist,caps,start,nu,E,h==n);
        if(z>=740*m){
            int r=h*(p*I(e)*den+ii)/unit;
            if(h*(p*I(e)*den+jj)<=I(r+1)*unit){
                int q=min(r,h-1-r);
                int guard=gapgrid[h][q][z/m];
                if(guard)cap=min(cap,guard*m);
                if(h==n && z>=820*m)cap=0;
            }
        }
        if(!signedok && !bank && cap==F && !(goal && h<goal)){if(h<n && !goal){hist.resize(n,0);caps.resize(n-start,F);}if(!goal && sieve(hist)){res.ok=true;res.last=n;}return res;}
        if(!signedok)++res.phys;
        if(h==n){res.ok=true;return res;}
        if(bank){
            cap=min(cap,dual);
            I gap=divq(bank,h,true);
            if(lo(z,z)>gap)cap=min(cap,z-downroot(W(z)*z-W(gap)*F));
        }
        if(goal && h<goal)cap=min(cap,oldcaps->at(h-start));
        if(goal==h){res.gap=cap;res.ok=cap<=cutoff;return res;}
        I forced=cond?(*cond)[h]:(h==d ? bd:(h==e ? be:0LL));
        if(cond)cap=min(cap,(*cond)[2*n+h]);
        I Rmax=cond?(*cond)[n+h]:h*E;
        I increment=up(E,ceiling);carried+=increment;
        I branchmin=0;
        missing+=F-ceiling;
        if(branch>=0 && (h==M || h==e)){
            I limit=divq(split,h,true);
            if(band>=0)cap=min(cap,divq(levels[upper]*m,h,true));
            if(band>=0 ? band==0 : !(branch & (h==M?1:2)))cap=min(cap,band>=0?F:limit);
            else{
                branchmin=limit;
                if(d==9 && e==11 && h==11)carried=guard392(ii,jj,den,E,limit,hist.data(),carried);
                if(d==8 && e==15 && h==15 && z>=900*m && limit>=300*m && 15*E<=80*m)carried=min(carried,5*m);
                if(d==11 && e==12 && 5*ii>=3*den && h==12 && z>=920*m && limit>=230*m && 12*E<=55*m)carried=min(carried,9*m);
                if(d==12 && e==13 && 5*ii>=2*den && h==13 && z>=910*m && limit>=250*m && 13*E<=66*m)carried=min(carried,15*m);
                if(d==13 && e==15 && h==13 && z>=925*m && limit>=250*m && 13*E<=46*m)carried=min(carried,4*m);
                if(d==13 && e==15 && h==15 && z>=720*m && limit>=140*m && 15*E<=55*m){
                    I price=up(328*m,F-missing/h),vsum=0,inv=0,ss=0,s=0;
                    for(int t=h-1;t>=0;t--){
                        I x=F-hist[t];
                        s+=x; ss+=sq(x);
                        inv+=ratio(F,hist[t]);
                        vsum=max(vsum,ss-lo(s,s)/h);
                    }
                    I B=up(208*m,root(W(vsum)*F));
                    I R=min(carried,Rmax);
                    I extra=0;
                    I maxarg=1200*m;
                    for(int pass=0;pass<96;pass++){
                        I add=divq(W(pospart(price-limit-extra))*R,limit-R,true);
                        if(price+add>lo(z,630*m))break;
                        I coef=F/2-divq(sq(maxarg)+up(420*m,maxarg)+133*m,24,true);
                        I A=lo(z,coef);
                        I x=ratio(B+root(W(B)*B+W(4)*A*add),2*A);
                        I rem=pospart(2932*m-up(3865*m,x));
                        I leak=divq(W(497*m)*lo(rem,rem),inv-F);
                        I bonus=min(limit,leak);
                        if(bonus<=extra && 210*m+x>=maxarg)break;
                        extra=max(extra,bonus);
                        maxarg=min(maxarg,210*m+x);
                        if(extra+limit>price){
                            I error=divq(W(B)*B,4*A,true);
                            I prob=ratio(error,extra+limit-price+error);
                            carried=min(carried,up(price,prob)+error);
                        }
                    }
                }
                if(h==d || h==e){
                    int stride=h==d?p:(h-(p*e+1)/d)%h;
                    I u=divq(W(2)*PU*(h==d?jj:den-ii),I(d)*e*den,true);
                    carried=arcs(h,stride,u,z,limit,min(carried,Rmax),&hist);
                    if(carried<0){res.ok=true;res.last=n;return res;}
                }
                for(auto a:anchors){
                    int j=h-a.k;
                    if(j<1 || j>10 || a.bad>=F || branchmin<20*m)continue;
                    auto dst=[&](I w){I r=j*(p*I(e)*den+w)%unit;return min(r,unit-r);};
                    I v=divq(W(min(dst(ii),dst(jj)))*F,unit);
                    I need=0,room=min(Rmax,carried);
                    for(int t=1;t<=100;t++){
                        I r=t*5*m,ang=lo(2*PL,r)/j;
                        I price=j*lo(z,lo(lo(ang,ang),pospart(F-divq(sq(ang),12,true)))/2);
                        if(price<=0)continue;
                        I cost=divq(up(2*sq(PU),sq(pospart(r-v))),j,true);
                        I spend=a.init+up(a.high,j*E+cost);
                        I base=lo(price,F-a.bad);
                        if(price>branchmin && base>spend){
                            if(W(base-spend)*branchmin>W(room)*(price-branchmin)){res.ok=true;res.last=n;return res;}
                            need=max(need,divq(W(base-spend)*branchmin,price-branchmin));
                        }else if(price<=branchmin){
                            if(base>spend){res.ok=true;res.last=n;return res;}
                            if(price<branchmin)room=min(room,divq(W(spend-base)*branchmin,branchmin-price,true));
                        }
                    }
                    if(room<need){res.ok=true;res.last=n;return res;}
                    carried=min(carried,room);
                }
                ceiling-=limit;
                I price=divq(sq(PU),2*h,true);
                I x=F/2-nu;
                I theta=lo(2*PL,x)/h;
                I t2=lo(theta,theta);
                I factor=F-lo(t2,F-divq(sq(theta),30,true))/12;
                I need=lo(2*lo(PL,PL),pospart(sig/4-up(sq(x),up(F-E,factor))));
                I lb=h*F,qb=lb;
                auto rem=[&](){return pospart(up(E,lb)-divq(W(need)*F,qb));};
                I J=rem();
                for(int l=h-1;l>=0;l--){
                    lb-=F-hist[l];qb+=ratio(F,hist[l])-F;
                    J=max(J,rem());
                }
                if(limit>price)carried=min(carried,divq(W(J)*limit,limit-price,true));
                for(int pt=1;pt<=50;pt++){
                    I turn=10*pt*m;
                    I penalty=divq(up(2*sq(PU),sq(turn)),h,true);
                    if(penalty>=limit)break;
                    I price0=lo(2*lo(PL,PL),lo(sig,lo(turn,turn)));
                    I tilt=up(2*sq(PU),up(F-E,sq(pospart(turn-nu))));
                    if(price0<=tilt)continue;
                    I lhs=h*F,rhs=lhs,worst0=0;
                    for(int l=h;l>=0;l--){
                        if(l<h){lhs-=F-hist[l];rhs+=ratio(F,hist[l])-F;}
                        I val=up(E,lhs);
                        if(up(val,rhs)<=price0-tilt)continue;
                        I num=up(val,rhs)-(price0-tilt);
                        I deno=lo(limit,rhs)-price0;
                        if(deno<=0 || W(num)*limit>=W(carried)*deno){worst0=carried;break;}
                        worst0=max(worst0,divq(W(num)*limit,deno,true));
                    }
                    carried=min(carried,worst0);
                }
                if(d==12 && e==13 && 5*ii>=2*den && h==13 && z>=910*m && limit>=230*m && carried<=56*m)carried=min(carried,25*m);
            }
        }
        Rmax=min(Rmax,carried);carried=Rmax;
        I anchored=pref,coeffs[24];
        fill(coeffs,coeffs+24,10000*F);
        for(auto &[k,bad,spent,init,high]:anchors){
            spent+=increment;
            I length=h-k;
            auto dst=[&](I w){I r=length*(p*I(e)*den+w)%unit;return min(r,unit-r);};
            I u=divq(W(min(dst(ii),dst(jj)))*2*PL,length*unit);
            I q=lo(z,lo(lo(u,u),F-divq(sq(u),12,true))*length/2);
            if(q>0 && bad<F && lo(q,F-bad)>spent){
                cap=min(cap,ratio(spent,F-bad));
                anchored=max(anchored,F-bad-ratio(spent,q));
                for(int t=0;t<24;t++){
                    I m0=(6+2*t)*m;
                    I top=max(ratio(Rmax,m0)+ratio(2*(spent-Rmax),q),ratio(2*spent,q));
                    coeffs[t]=min(coeffs[t],pospart(2*bad-F+top));
                }
            }
        }
        if(branchmin && Rmax<branchmin)anchors.push_back({h,ratio(Rmax,branchmin),Rmax,Rmax,ceiling});
        cap=min(cap,F);
        if(forced>0)cap=min(cap,ratio(Rmax,forced));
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
        I drop=bank?divq(bank,h,true):F;
        auto after=[&](I b,I loss){
            return b>0 && lo(b,b)>loss ? downroot(W(b)*b-W(loss)*F):0LL;
        };
        auto sinebound=[&](int j){
            auto pos=[&](I w){I r=j*(p*I(e)*den+w)%unit;return min(r,unit-r);};
            I u=divq(W(min(pos(ii),pos(jj)))*PL,unit);
            return lo(u,F-divq(sq(u),6,true));
        };
        I fast=max({z-cap,extraFloor,gainfloor,refFloor});
        if(prior && h<int(prior->size()))fast=max(fast,prior->at(h));
        if(goal && h<goal)fast=max(fast,floors->at(h));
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
        // Two preserved cuts enclose a short block. Tilt only the block.
        if(h>start && den>=16){
            I mid=0,Qt=0;
            for(int j=1;j<=min(10,h-start);j++){
                int i=h-j;
                Qt+=ratio(F,hist[i]);
                I edge=caps[i-start];
                if(edge+cap>65*m && edge>=22*m && cap>=22*m){
                    auto dst=[&](I w){I r=j*(p*I(e)*den+w)%unit;return min(r,unit-r);};
                    I v=divq(W(min(dst(ii),dst(jj)))*F,unit);
                    I both=edge+cap;
                    for(int t=1;t<=48;t++){
                        I r=t*5*m;
                        I trial=up(2*sq(PU),sq(r));
                        if(trial>=j*z)break;
                        I y2=sq(ratio(up(2*PU,r),j*z));
                        if(y2>=920*m)break;
                        I s=F-divq(ratio(y2,F-y2),12,true);
                        if(s<=0)break;
                        I V0=lo(s,lo(r,r));
                        I S=divq(W(2*lo(PL,PL))*V0,Qt);
                        if(!S)continue;
                        I extra=V0-sq(pospart(r-v));
                        if(extra<=0)continue;
                        I b=divq(W(2*lo(PL,PL))*extra,Qt)-h*E;
                        if(b<=0)continue;
                        // b <= S iE/g_i + (S/g_h-1)_+ hE. Replace S by a uniform upper.
                        I upper=divq(trial,j,true);
                        I A=up(upper,i*E),B=up(upper,h*E);
                        I total=0;
                        if(W(b)*edge<=W(A)*F)total=edge+cap;
                        else {
                            I r0=ratio(A,b);
                            total=max(total,min(edge,r0)+cap);
                            I den1=b+h*E-ratio(A,edge);
                            if(den1>0)total=max(total,edge+min(cap,ratio(B,den1)));
                            else total=edge+cap;
                            I den2=b+h*E-ratio(B,cap);
                            if(den2>0)total=max(total,cap+min(edge,ratio(A,den2)));
                            else total=edge+cap;
                        }
                        both=min(both,total);
                    }
                    fast=max(fast,min(z,hist[i-1]-mid-both));
                }
                mid+=edge;
            }
        }
        // Tilt the first block and the enclosed block separately.
        if(den>=32 && h>start && (h==e || h==M || h==d)){
            I mid=0,Qt=0;
            for(int j=1;j<=min(10,h-start);j++){
                int i=h-j;
                Qt+=ratio(F,hist[i]);
                I edge=caps[i-start];
                if(edge>50*m && cap>50*m){
                    auto lower=[&](I k){
                        auto dst=[&](I w){I r=k*(p*I(e)*den+w)%unit;return min(r,unit-r);};
                        return divq(W(min(dst(ii),dst(jj)))*F,unit);
                    };
                    I u=lower(i),v=lower(j),Qi=0,total=min(edge,5*m)+cap;
                    for(int l=0;l<i;l++)Qi+=ratio(F,hist[l]);
                    for(I low=5*m;low<edge;low+=5*m){
                        I R=i*E;
                        for(int t=1;t<=50;t++){
                            I r=t*10*m;
                            I y2=sq(ratio(up(2*PU,r),i*hist[i-1]));
                            if(y2>=920*m)break;
                            I Y=lo(pospart(F-divq(ratio(y2,F-y2),12,true)),lo(r,r));
                            I y=divq(W(2*lo(PL,PL))*Y,Qi);
                            I demand=divq(W(2*lo(PL,PL))*pospart(Y-sq(pospart(r-u))),Qi);
                            if(y>=low || !demand)continue;
                            I bound=pospart(i*E-demand);
                            if(W(bound)*low<W(R)*(low-y))R=divq(W(bound)*low,low-y,true);
                        }
                        I gem=cap,B=j*E+R;
                        if(low>R)for(int t=1;t<=70;t++){
                            I r=t*5*m;
                            if(up(2*sq(PU),sq(r))>=j*z)break;
                            I y2=sq(ratio(up(2*PU,r),j*z));
                            if(y2>=920*m)break;
                            I Y=lo(pospart(F-divq(ratio(y2,F-y2),12,true)),lo(r,r));
                            I net=lo(Y,F-ratio(R,low))-sq(pospart(r-v));
                            if(net>0 && W(net)*2*lo(PL,PL)>W(B)*Qt)
                                gem=min(gem,divq(W(B)*Y,net,true));
                        }
                        total=max(total,min(edge,low+5*m)+gem);
                    }
                    fast=max(fast,min(z,hist[i-1]-mid-total));
                }
                mid+=edge;
            }
        }
        if(!goal && den>=256 && h>=16 && h<n && z<600*m && fast<320*m)fast=max(fast,onward(hist,caps,start,nu,E,fast,cap));
        if(branch>=0 && (fast>ceiling || cap<branchmin)){
            res.ok=true;res.last=n;return res;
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
        for(I s=12*m;s<=320*m;s+=4*m){
            I dev=max(abs(PL-h*s),abs(PU-h*s));
            I ov=pospart(PU-h*s+root(W(dev)*dev+W(h)*var*F)+1)/2;
            I wt=max(pospart(paid-ov),lo(z,pospart(PL-ov)));
            wt=max(wt,pospart(center-ov));
            if(h*s>PU){
                I b=divq(W(h)*s-PU,h);
                I minov=ov*4/5;
                I bound=pospart(var-lo(2*b,minov)-divq(W(2)*minov*minov,h*F));
                I alt1=pospart(PL-minov-root(W(h)*vr*var));
                I alt2=pospart(PL-ov-root(W(h)*vr*bound));
                wt=max(wt,min(alt1,alt2));
            }
            I tangent=wt+divq(W(lo(wt/h,wt/h))*wt,3*F);
            I gain=pospart(lo(sn,tangent)-h*divq(sq(D),2,true));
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
        int span=min(9,d);
        {
            shortcost=F;
            for(int j=1;j<span;j++)shortcost=min(shortcost,lo(z,angular(j)));
        }
        assert(shortcost>0);
        vector<I> price(N*K,0),cost(N),brk(N),lim(N);
        for(int j=0;j<=h*bins;j++){
            I W0=I(j)*F/bins,W1=min(h*F,divq(W(j+1)*F,bins,true));
            I mean=F-missing/h;
            I B=min(Rmax,up(E,up(mean,h*F-W0))),energy=up(E,up(mean,W1));
            I G=cap;
            if(n-h<d && cap<z){
                I dist=F/d-divq((d-1)*t1,d*e,true);
                I mincost=lo(lo(16*dist/(n-h),dist/(n-h)),lo(F-E,lo(z-cap,z-cap)));
                if(mincost>2*n*E){
                    I bound=ratio(2*n*E,mincost);
                    if(bound<F)G=min(G,ratio(B,F-bound));
                }
            }
            if(n-h<d && G<z){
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
            for(auto [b,a]:stops)if(b>energy && W(a)*up(E,h*F-W0)<W(G)*(b-energy))G=min(G,divq(W(a)*up(E,h*F-W0),b-energy+lo(a,lo(E,h*F-W0)),true));
            brk[j]=max(max(forced,anchored),y>uA+sq(x)?F-ratio(uA+sq(x),y):0LL);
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
        for(int width=1;width<=min(span,h-start+1);width++){
            vector<I> row(N*K);
            auto const& prev=width==1?best:series[width-2];
            for(int k=0;k<K;k++){
                I lam=lamof(k), charge=up(lam,P),mx=-8000000000000000000LL;
                for(int j=0;j<N;j++){
                    int loc=k*N+j;
                    I before=prev[width==1?j:loc];
                    if(width==2)before-=divq(W(lam)*lo(E,I(j)*F/bins),shortcost);
                    mx=max(mx,before);
                    row[loc]=mx+price[loc];
                    {
                        if(width==1 && k)continue;
                        charge=lam+divq(W(lam)*up(E,divq(W(j+1)*F,bins,true)),shortcost,true);
                    }
                    cur[j]=min(cur[j],row[loc]+charge);
                }
            }
            next.push_back(move(row));
        }
        if(h>start && den>=64){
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
        // Weighted radial cuts. A simultaneous bound over every suffix.
        if(den>=16){
            for(int t=0;t<24;t++){
                I M=(6+2*t)*m,price=0;
                for(int j=0;j<=h*bins;j++){
                    I coeff=pospart(F+ratio(cost[j],M)-2*brk[j]);
                    price=max(price,up(lim[j],anchors.empty()?coeff:min(coeff,coeffs[t])));
                }
                debt[t]=max(debt[t],z-M/2)-price-M/2;
                fast=max(fast,min(z,debt[t]));
            }
        }
        if(den>=128){
            for(int t=0;t<28;t++){
                I M=(24+3*t)*m,least=F,previous=-F;
                for(int j=0;j<=h*bins;j++){
                    least=min(least,wd[t][j]);previous=max(previous,best[j]);
                    I coeff=pospart(F+ratio(cost[j],M)-2*brk[j]);
                    I loss=up(lim[j],coeff);
                    I bound=max({z-M/2,least,H-previous-M/2})-loss-M/2;
                    wd[t][j]=bound;
                    cur[j]=min(cur[j],H-bound);
                }
            }
        }
        if(den>=256 && h>=max(start,14)){
            // Pairwise radial energy. Down-round probability floors, up-round caps.
            constexpr I S=10000,U=F/S;
            auto ceilU=[](I x){return (x+U-1)/U;};
            auto side=[](I a,I p,I x){
                // max (a v - p v^2/S), for 0<=v<=x
                if(a<=0)return 0LL;
                if(a*S>=2*p*x)return a*x-p*x*x/S;
                return (a*a*S+4*p-1)/(4*p);
            };
            for(int t=0;t<3;t++){
                I R=(450+200*t),previous=0;
                for(int j=0;j<=h*bins;j++){
                    I v=brk[j]/U,b=R+ceilU(cost[j]),y=ceilU(lim[j]);
                    I end=(side(b,v,y)+2*R-1)/(2*R);
                    previous=max(previous,best[j]);
                    I base=pospart(min(H-z,previous))+end*U;
                    I mx=h>max(14,start)?0:base;
                    if(h>max(14,start)){
                        for(int l=0;l<=min(j,(h-1)*bins);l++){
                            I u=oldbreak[l]/U,a=R+ceilU(oldcost[l]),x=ceilU(oldmax[l]);
                            I r=pospart(u+v-S);
                            I price=side(a,u,x)+side(b,v,y);
                            if(mx>=open[t][l]+((price+2*R-1)/(2*R))*U)continue;
                            if(r>0){
                                // Tangent in x+y, sharp separate diagonal remainders.
                                I low=0,high=x+y;
                                for(int step=0;step<9;step++){
                                    I d=(low+high)/2;
                                    I c=2*r*d/S;
                                    auto opt=[](I a,I p,I x){return a<=0?0LL:!p?x:min(x,(a*S)/(2*p));};
                                    I pick=opt(a-c,u-r,x)+opt(b-c,v-r,y);
                                    price=min(price,side(a-c,u-r,x)+side(b-c,v-r,y)+(r*d*d+S-1)/S);
                                    if(pick>d)low=d+1;else high=d;
                                    if(low>=high)break;
                                }
                            }
                            mx=max(mx,open[t][l]+((price+2*R-1)/(2*R))*U);
                        }
                    }
                    mx=min(mx,base);fresh[t][j]=mx;
                    cur[j]=min(cur[j],mx+end*U);
                }
                open[t].swap(fresh[t]);
            }
        }
        oldcost=move(cost);oldbreak=move(brk);oldmax=move(lim);oldbefore=best;
        for(int j=1;j<N;j++)oldbefore[j]=max(oldbefore[j],oldbefore[j-1]);
        series=move(next);best=move(cur);

        caps.back()=min(caps.back(),*max_element(oldmax.begin(),oldmax.begin()+h*bins+1));
        if(branchmin)for(int j=0;j<=h*bins;j++)
            if(oldmax[j]<branchmin)best[j]=-F;
        I worst=*max_element(best.begin(),best.begin()+h*bins+1);
        if(branch>=0 && H-worst>ceiling){res.ok=true;res.last=n;return res;}
        hist.push_back(max(fast,min(z,H-worst)));
        for(I& b:best)b=min(b,H-hist.back());
        if(trace)cout<<h<<" "<<z<<" "<<Z<<" "<<V<<" "<<bank<<" "<<signedok<<" "<<cap<<" "<<H-worst<<"\n";
    }
    assert(false);
}
int main(){
    int amount;cin>>amount;
    for(int i=0;i<amount;i++){int h,r,z,w;cin>>h>>r>>z>>w;gapgrid[h][r][z]=w;}
    for(int h=9;h<=20;h++)for(int r=0;r<h;r++)for(int z=1;z<=1000;z++){
        int &v=gapgrid[h][r][z],w=gapgrid[h][r][z-1];if(w && (!v || w<v))v=w;
    }
    int count=0;
    for(int u=0;u<count;u++){
        Bank b;
        cin>>b.n>>b.h>>b.r>>b.z>>b.v>>b.mode>>b.full>>b.k>>b.kz;
        assert(cin && b.n==20);
        banks.push_back(b);
    }
    int n,d,e,i,j,T,bins,step,trace;
    while(cin>>n>>d>>e>>i>>j>>T>>bins>>step>>trace){
        upperHull=n; auto r=block(n,d,e,i,j,T,bins,step,trace,d>=16?(n>=43?160*m:280*m):320*m);
        if(!r.ok && T>=128 && (d<=7 || d==11 || d==9 || d==12 || d==13) && r.start>=11){
            int first=r.start;
            for(int k=first;k<=n;k++){
                lowerHull=k;upperHull=k;
                r=block(n,d,e,i,j,T,bins,step,trace,320*m);
                if(!r.ok && T>=512 && (d<=7 || d==11 || d==9 || d==12 || d==13))for(int extra:{0,16}){
                    for(int branch=0;branch<4;branch++){
                        r=block(n,d,e,i,j,T,bins,step,trace,240*m,branch+extra);
                        if(!r.ok)break;
                    }
                    if(r.ok)break;
                }
                if(!r.ok)break;
            }
            lowerHull=0;upperHull=n;
        }
        if(!r.ok && T>=512 && d>=6)r=block(n,d,e,i,j,T,bins,step,trace,240*m);
        if(!r.ok && T>=1024 && d>=6)r=block(n,d,e,i,j,T,bins,step,trace,350*m);
        if(!r.ok && T>=256 && (d>=7 || T>=1024))for(int extra:{12,20,0}){
            for(int branch=0;branch<4;branch++){
                for(int u:{240}){
                    r=block(n,d,e,i,j,T,bins,step,trace,u*m,branch+extra);
                    if(r.ok)break;
                }
                if(!r.ok)break;
            }
            if(r.ok)break;
        }
        if(!r.ok && T>=1024 && d>=2 && r.start>=9 && r.start<=n && r.H>=720*m){
            int room=192;
            auto verify=[&](auto&& self,int a,int b,int c,int f)->bool{
                assert(0<=a && a<b && b<=35 && 0<=c && c<f && f<=35);
                if(--room<0){r.ok=false;return false;}
                r=block(n,d,e,i,j,T,bins,step,trace,240*m,100+1296*(a+36*b)+c+36*f);
                if(r.ok)return true;
                if(n%d==0 || r.start>n/d*d){
                    if(f-c==1)return false;
                    return self(self,a,b,c,(c+f)/2) && self(self,a,b,(c+f)/2,f);
                }
                if(e==n || r.start>e){if(b-a==1)return false;return self(self,a,(a+b)/2,c,f) && self(self,(a+b)/2,b,c,f);}
                if(b-a==1 && f-c==1)return false;
                if(b-a>=f-c)return self(self,a,(a+b)/2,c,f) && self(self,(a+b)/2,b,c,f);
                return self(self,a,b,c,(c+f)/2) && self(self,a,b,(c+f)/2,f);
            };
            bool complete=false;
            int first=r.start;
            assert(first>=9 && first<=n);
            for(int k=first;k<=n;k++){
                lowerHull=upperHull=k;
                room=2500;
                complete=trace?verify(verify,(trace-1)/100,(trace-1)/100+1,(trace-1)%100,(trace-1)%100+1):verify(verify,0,35,0,35);
                if(!complete){cerr<<"fail m "<<k<<" "<<room<<endl;break;}
            }
            lowerHull=0;upperHull=n;
            assert(complete==r.ok);
        }
        cout<<n<<" "<<d<<" "<<e<<" "<<i<<" "<<j<<" "<<T<<" "<<r.ok<<" "<<r.start<<" "<<r.last<<" "<<r.z<<" "<<r.H<<" "<<r.Z<<" "<<r.V<<" "<<r.E<<" "<<r.phys<<endl;
    }
}
