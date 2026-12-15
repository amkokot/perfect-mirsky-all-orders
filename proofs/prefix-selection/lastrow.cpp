// Joint radius and angle test with an exact final-row charge in ten intervals.
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <set>
#include <algorithm>
using namespace std;
using I=long long;
constexpr int n=13,K=96;
using Vec=array<I,K+1>;
constexpr I inf=2000000000000000000LL;
using Key=array<int,4>;
void put(map<int,I>& A,int k,I v){
    if(!A.count(k)||v>A[k]) A[k]=v;
}
int main(){
    int cases;cin>>cases;assert(cases==10);for(int box=0;box<cases;box++){
        int L[n],U[n]; I b[n],c[3][n]; set<int>D;
        for(int& x:L){cin>>x;D.insert(x);}
        for(int& x:U){cin>>x;D.insert(x);}
        for(auto& x:b)cin>>x;
        for(auto& row:c)for(auto& x:row)cin>>x;
        map<int,I> dp[3][n+1];
        for(auto& r:dp)r[0][1000]=0;
        for(int l=0;l<n;l++)for(int h=l;h<n;h++){
            I toll[n],W;cin>>W; Vec C;
            for(I& x:toll)cin>>x;

            for(I& x:C)cin>>x;
            assert(cin);
            for(int g=0;g<3;g++){
                auto price=[&](int i,int x){return (c[g][i]+toll[i])*x;};
                map<Key,Vec>A;
                for(auto [prev,v]:dp[g][l])for(int x:D)if(L[l]<=x&&x<=min(U[l],prev)){
                    I top=v-price(l,x);
                    if(l==h)put(dp[g][h+1],x,top+b[l]*x*C[K]);
                    else{
                        auto [it,newkey]=A.try_emplace(Key{l,l,x,x});
                        if(newkey)it->second.fill(-inf);
                        it->second[0]=max(it->second[0],top);
                    }
                }
                for(int k=l+1;k<=h;k++){
                    map<Key,Vec>N;
                    auto slot=[&](Key key)->Vec&{
                        auto [it,fresh]=N.try_emplace(key);
                        if(fresh)it->second.fill(-inf);
                        return it->second;
                    };
                    for(const auto& [key,v]:A){
                        auto [s,t,prev,y]=key;
                        for(int x:D)if(L[k]<=x&&x<=min(prev,U[k])){
                            I cost=price(k,x),a=b[s]*x,d=b[k]*y;
                            if(k==h){
                                I best=-inf;
                                for(int m=0;m<=K;m++)if(v[m]>-inf)
                                    for(int j=0;j<=K-m;j++)
                                        best=max(best,v[m]+a*C[j]+d*C[K-m-j]);
                                assert(best>-inf);
                                put(dp[g][h+1],x,best-cost-(h==n-1?((t==n-2?W:-W))*y:0));
                            }else{
                                Vec& p=slot({k,t,x,y});
                                Vec& q=slot({s,k,x,x});
                                for(int m=0;m<=K;m++)if(v[m]>-inf)
                                    for(int j=0;j<=K-m;j++){
                                        p[m+j]=max(p[m+j],v[m]-cost+a*C[j]);
                                        q[m+j]=max(q[m+j],v[m]-cost+d*C[j]);
                                    }
                            }
                        }
                    }
                    A.swap(N);
                }
            }
        }
        I worst=-inf;
        for(auto& r:dp){assert(!r[n].empty());for(auto [x,v]:r[n])worst=max(worst,v);}
        cout<<box<<" "<<worst<<endl;
        assert(worst<-2000000000000LL);

    }
}
