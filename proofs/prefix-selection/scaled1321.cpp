// A decreasing radius profile for every N = n - 1 >= 449. See SCALED-WINDOWS.md.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>
#include <functional>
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
I dn(I a,I b){return divq(W(a)*F,b);}
I half(I a){return (a+1)/2;}
// N=n-1 >= L, all estimates below use the same normalization.
struct Band{
 I L,d,t,u,l,H,X,tau,D,mn,mx,r;
 Band(I L,I d,I t,I u): L(L),d(d),t(t),u(u){
    r=ratio(1,L); mn=F-(d-2)*r; mx=F+r;
    I c=F-ratio(5*F,L*L*lo(mn,mn));
    I p=2*sq(PU),w=min(u,F/2);
    X=ratio(up(p,min(up(w,d*F-w),up(F-t,(d-1)*F+t))),d*d*lo(c,lo(mn,mn)));
    D=ratio(up(2*PU,u),mn);
    I k=F-divq(d*X,L*L,true),s=F-divq(sq(D),6*L*L,true);
    I f=ratio(F,mn)-dn(t,d*mx);
    if(t)f=min(f,ratio(up(F-t,(d-1)*F+t),d*lo(mn,t)));
    tau=ratio(ratio(up(PU,f),lo(c,k))+half(D),s);
    l=dn(PL,tau);
    H=F-divq((d-1)*X,L*L,true)-max(divq(up(mx,sq(tau)),2*d*L,true),divq(sq(D),2*L*L,true));
    assert(X*d<=14*F);
 }
 bool certify(int J){
    if(l<520*m || H<980*m)return false;
    if(l>mx)return true;
    I a=min(l,F)-d*r, h=divq(F-a,J,true);
    // F_j = H - loss[j], a lower bound through a+j*h.
    vector<I> loss(J+1),R(J+1),Z(J+1),V(J+1);
    auto idx=[&](I x){return min<I>(J,divq(pospart(x-a),h,true));};
    for(int it=0;it<26;++it){
      // Upper averages of the two reciprocal deviations and the mean-square loss.
      I rr=0,zz=0,vv=0;
      for(int j=0;j<=J;++j){
        I x=a+j*h,w=j?h:a,b=H-loss[j],b2=lo(b,b);
        rr+=up(w,ratio(sq(F-b),b));zz+=up(w,ratio(sq(F-b2),b2));vv+=up(w,F-b2);
        R[j]=ratio(rr,x); Z[j]=ratio(zz,x); V[j]=ratio(F,F-ratio(vv,x));
      }
      auto check=[&](I left,I b,I z,I v){
         return z<=165*m && v<=1150*m && lo(L*left,lo(b,b))>=40*F;
      };
      I last=H-loss[J],last2=lo(last,last);
      if(!check(F,last,Z[J]+divq(ratio(sq(F-last2),last2),L,true),
             ratio(F,dn(F,V[J])-divq(F-last2,L,true))))return false;
      I sum=0;
      vector<I> next=loss;
      for(int j=1;j<=J;++j){
         I y=a+j*h, left=max(l,y-h),right=min(F,y+d*r);
         if(left>right)continue;
         I k=idx(right),b=H-loss[idx(y+(d-1)*r)],z=Z[k],v=V[k];
         if(!check(left,b,z,v))return false;
         I K=11600*m+22*z,rad=lo(b,b)-ratio(K,L*left);
         assert(rad>0);
         I cap=ratio(K,lo(left,b+downroot(W(rad)*F)));
         I Y=up(X,right);
         I var=pospart(up(up(PU,tau),right)-lo(PL,PL));
         I center=pospart(PL-root(W(var)*up(R[k],v)));
         // One stopping angle, 8/h for a cut of rank h.
         I w=8*F-PL,ov=half(root(W(w)*w+W(var)*F)-w);
         I sn=lo(dn(lo(2*PL,t),mx),F-divq(sq(D),6*L*L,true));
         I gain=pospart(lo(sn,pospart(center-ov))-half(up(right,sq(D))));
         I value=lo(F-divq(d*X,L*L,true),gain)/d;
         I angle=ratio(32*F,L*lo(left,left));
         I A=ratio(angle,F-divq(angle,L,true)),B=pospart(Y-value);
         I base=min(Y,A+B);
         I T=dn(lo(2*lo(PL,PL),999*m),up(right,F+R[k])),U=ratio(2*sq(PU),left);
         vector<I> vals;
         for(I q=0;q<d;++q){
            I nu=max(0LL,min(q*F+dn(lo(left,t),mx),(d-q)*F-ratio(up(right,u),mn))/d);
            I g=cap;
            if(nu>10000000LL){
              I trial=min(F/2-nu,ratio(pospart(Y-B),lo(T,nu)));
              I paid=lo(T,lo(nu,nu+2*trial));
              if(paid>Y){
                I debit=Y+up(U,sq(trial));
                g=min(g,min(debit,A+B+ratio(up(B,pospart(debit-A-B)),paid-Y+B)));
              }
              if(lo(T,lo(nu,F-nu))>Y){
                I x=half(pospart(ratio(Y,lo(T,nu))-nu));
                g=min(g,Y+up(U,sq(x)));
              }
            }
            vals.push_back(g);
         }
         // At most one preserved cut for free. Each extra one costs an entire short block.
         I delta=F-ratio((d-1)*F,L*mn);
         I mass=F+ratio(Y*d*d*(d-1),8*L*lo(b,lo(delta,delta)));
         sort(vals.rbegin(),vals.rend());
         I price=0;
         for(I g:vals){
             price+=min(base,g);
             if(g<=base || !mass)continue;
             price+=min(g-base,up(g,mass));
             mass=pospart(mass-dn(g-base,g));
         }
         // A cut is spread over length d/N. Integrate the window price divided by d.
         sum+=divq(up(h,price),d,true);
         if(sum>loss[j])next[j]=sum+100000000LL;
         next[j]=max(next[j],next[j-1]);
         if(next[j]>H-290*m)return false;
      }
      // Only a verified supersolution counts. No convergence assumption.
      if(loss==next)return true;
      loss.swap(next);
    }
    return false;
 }
};

#ifdef NDEBUG
#error Enable assertions
#endif
int leaves=0, grids=0, deepest=0;
bool cover(int d,int i=0,int T=1){
    Band p(449,d,i*F/T,divq(W(i+1)*F,T,true));
    int J=T<=16?32:T<=64?64:T<=256?128:256;
    if(p.certify(J)){
      leaves++;grids+=J;deepest=max(deepest,T);
      return true;
    }
    if(T>=4096){cout<<"OPEN "<<d<<" "<<i<<" "<<T<<endl;return false;}
    return cover(d,i*2,T*2)&&cover(d,i*2+1,T*2);
}
int main(){
 bool ok=true;
 for(int d=2;d<=59;d++){
   if(!cover(d))ok=false;
 }
 cout<<(ok?"PASS ":"FAIL ")<<leaves<<" "<<grids<<" "<<deepest<<endl;
 return ok?0:1;
}
