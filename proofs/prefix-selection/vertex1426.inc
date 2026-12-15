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
