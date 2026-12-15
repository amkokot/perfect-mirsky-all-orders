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
