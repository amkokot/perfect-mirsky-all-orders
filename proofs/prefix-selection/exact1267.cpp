// Integer verification only. Three tails, first two pinned. Compile with assertions.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>
#include <cmath>
using namespace std;
using I=long long;
using W=__int128;
constexpr I F=1000000000LL,P=3141592654LL,e=120;
I floorq(W a,I d=F){assert(d>0);W t=a/d-(a%d<0);assert(t<=9000000000000000000LL&&t>=-9000000000000000000LL);return (I)t;}
I ceilq(W a,I d=F){return -floorq(-a,d);}
I mul(I a,I b){return floorq(W(a)*b);}
I up(I a,I b){return ceilq(W(a)*b);}
I dist(I a){a=abs(a)%(2*P);return min(a,2*P-a);}
I cosine(I a){
  assert(abs(a)<=65*F);I t=dist(a);
  I V=10000*F,term=V,v=V;
  for(int j=1;j<=16;j++){term=floorq(W(term)*t*t/(2*j*(2*j-1)),F*F);v+=(j&1)?-term:term;}
  return floorq(v,10000);
}
I sine(I a){return cosine(P/2-a);}
I rt(W a){
 assert(a>=0&&a<10*W(F)*F);
 I r=sqrt((long double)a);
 while(W(r)*r<a)r++;
 while(r&&W(r-1)*(r-1)>=a)r--;
 return r;
}
struct match{int d[4];};
vector<match> all;
void gen(match m,int i,int mask){
 if(i==3){all.push_back(m);return;}
 for(int j=0;j<=4;j++)if(j==4||(j<3&&!(mask&(1<<j)))){
     m.d[i]=j;gen(m,i+1,mask|(1<<j));
 }
}
I cap,Zr,Zi,L,R;
I project(I f){return mul(cosine(f),Zr)+mul(sine(f),Zi)-2*e;}
struct path{
 int n=0;I d=0,a[8]{};
 void edge(I w,I t){assert(n<8);a[n++]=w;d+=t;}
 I loss(bool head,int k)const{
    if(!head&&n==1)return mul(a[0],F-cosine(d)-e);
    if(!head&&n==2){
       I co=min(F,cosine(d)+e);
       return a[0]+a[1]-rt(W(a[0])*a[0]+W(a[1])*a[1]+ceilq(W(2)*a[0]*a[1]*co));
    }
    I s=head?cap:F,q=head?(10-k)*F:0,T=max(0LL,dist(d)-e);
    for(int i=0;i<n;i++){
       if(a[i]<10)return 0;
       q+=ceilq(W(F)*F,a[i]);s=min(s,a[i]*3/5);
    }
    assert(q>0);
    s=min(s,floorq(W(T)*F*20,21*q));
    return mul(s,T)-ceilq(W(21)*s*s*q,4*F*F)/10-1;
 }
};
I verify(const match &m,I h,I *x,I *p,I *b,I *f){
 bool used[4]{},matched[4]{};
 path head;head.d=10*f[4];
 I y=0;int k=0;
 for(int i=0;i<3;i++)if(m.d[i]<4)matched[m.d[i]]=true;
 for(int j=0;j<3;j++)if(!matched[j]){k++;head.edge(x[j],-p[j]);y-=x[j];}
 // Follow each path from a pin or an unmatched tail column, then cycles.
 for(int pass=0;pass<3;pass++)for(int i=0;i<3;i++){
   if(used[i]||(pass==0&&i>=2)||(pass==1&&matched[i]))continue;
   path a;int l=i;
   do {
     assert(!used[l]);used[l]=true;int j=m.d[l];
     a.edge(mul(b[l],x[j]),f[l]-p[j]);
     y-=up(b[l],x[j]);
     l=j;
   }while(l>=2&&l<4&&!used[l]);
   if(pass==1||l==4){
      for(int u=0;u<a.n;u++)head.edge(a.a[u],0);
      head.d+=a.d;
   }else{
      assert(l<2||l==i);y+=a.loss(false,0);
   }
 }
 return k*h+y+head.loss(true,k);
}
int main(){
 gen(match{},0,0);assert(all.size()==34);
 int count,sector;cin>>sector>>count;assert(count>0&&(sector==7||sector==5));
 if(sector==7){Zr=-900964170;Zi=388167605;L=7*P/9;R=P;}
 else{Zr=232105740;Zi=951051686;L=P/3;R=P/2;}
 assert(project(L)+4*e<cosine(P/9));
 assert(project(R)+4*e<cosine(P/(sector==7?7:10)));
 I worst=F;long long tests=0;
 for(int c=0;c<count;c++){
    I h,b[4],f[5];int n;
    cin>>h>>n>>f[4];h*=1000000;f[4]*=1000;
    assert(h>=590000000&&h<=F&&n>0&&f[4]>L+e&&f[4]<R-e);
    cap=h>=700000000?150000000:140000000;
    I D=F-project(f[4]);assert(D>0&&W(D)*h*40>W(21)*cap*cap);
    for(I &v:b){cin>>v;v*=1000;assert(0<v&&v<=F);}
    for(int i=0;i<4;i++){cin>>f[i];f[i]*=1000;assert(abs(f[i])<=12*F);}
    for(int j=0;j<n;j++){
      I x[5]{},p[5]{};for(int i=0;i<4;i++){cin>>x[i];assert(0<=x[i]&&x[i]<=F);}
      x[4]=h;cin>>p[1];assert(cin&&0<=p[1]&&p[1]<=6284000000LL);
      assert(x[3]==0&&sector==5); I E=-10*D;
      I a=mul(7870000000LL,sine(f[4]-L)-e),d=mul(7870000000LL,sine(R-f[4])-e);
      for(int i=0;i<4;i++){
        I r=f[i]-p[i];E+=mul(x[i],mul(b[i],project(r)));
        a+=mul(x[i],mul(b[i],sine(r-L)-e));d+=mul(x[i],mul(b[i],sine(R-r)-e));
      }
      assert(a>0&&d>0);
      for(auto &m:all){
        I g=E+verify(m,h,x,p,b,f);
        if(g<=0){cerr<<"failed "<<c<<" "<<j<<" "<<g<<"\n";return 1;}
        tests++;worst=min(worst,g);
      }
    }
 }
 cout<<"PASS "<<count<<" "<<tests<<" "<<worst<<"\n";
}
