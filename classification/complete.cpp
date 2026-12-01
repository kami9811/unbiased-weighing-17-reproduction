// Complete four disjoint systems of fourteen rows in a branch over a fixed triple clique.
#include <array>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using Row=std::array<int,17>;
using Mask=std::array<uint64_t,32>;
using Frame=std::vector<int>;
int n;
std::vector<Row> base,oriented;
std::vector<Mask> orth,legal;
std::vector<std::array<int,3>> triples;
int dot(const Row& a,const Row& b){return std::inner_product(a.begin(),a.end(),b.begin(),0);}
bool allowed(int v){return v==0||std::abs(v)==3;}
void add(Mask& m,int j){m[j/64]|=uint64_t(1)<<(j%64);}
void drop(Mask& m,int j){m[j/64]&=~(uint64_t(1)<<(j%64));}
Mask intersect(Mask a,const Mask& b){for(int k=0;k<(n+63)/64;k++)a[k]&=b[k];return a;}
int first(const Mask& m){for(int k=0;k<(n+63)/64;k++)if(m[k])return k*64+std::countr_zero(m[k]);return -1;}
int size(const Mask& m){int c=0;for(int k=0;k<(n+63)/64;k++)c+=std::popcount(m[k]);return c;}
void completions(Mask pool,int need, Frame& selected,std::vector<Frame>& out){
    if(!need){out.push_back(selected);return;}
    if(size(pool)<need)return;
    // A clique uses at most one vertex per independent color class.
    std::vector<std::pair<int,int>> order;Mask remaining=pool;int color=0;
    while(first(remaining)>=0){
        ++color;Mask layer=remaining;int v;
        while((v=first(layer))>=0){
            drop(remaining,v);drop(layer,v);
            for(int k=0;k<(n+63)/64;k++)layer[k]&=~orth[v][k];
            order.emplace_back(v,color);
        }
    }
    for(auto it=order.rbegin();it!=order.rend();++it){
        auto [v,c]=*it;if(c<need)return;
        drop(pool,v);selected.push_back(v);
        completions(intersect(pool,orth[v]),need-1,selected,out);selected.pop_back();
    }
}
void print(const Row& a){for(int x:a)std::cout<<(x+3)%3;std::cout<<' ';}
int main(){
    int nori,nt,nq;if(!(std::cin>>n>>nori>>nt>>nq)||n>2048)return 1;
    std::array<Row,17> anchor;
    base.resize(n);oriented.resize(nori);triples.resize(nt);
    auto read=[](auto& a){for(auto& r:a)for(auto& x:r)std::cin>>x;};
    read(anchor);read(base);read(oriented);read(triples);
    orth.resize(n);legal.resize(n);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        int d=dot(base[i],base[j]);if(d==0)add(orth[i],j);if(allowed(d))add(legal[i],j);
    }
    std::vector<Mask> own(nt),cross(nt);
    for(int t=0;t<nt;t++)for(int i=0;i<n;i++){
        bool inside=true,outside=true;
        for(int j:triples[t]){int d=dot(base[i],oriented[j]);inside&=d==0;outside&=allowed(d);}
        if(inside)add(own[t],i);if(outside)add(cross[t],i);
    }
    long long total=0;
    for(int q=0;q<nq;q++){
        std::array<int,4> quad;for(int& t:quad)std::cin>>t;
        std::array<std::vector<Frame>,4> options;bool ok=true;
        for(int j=0;j<4;j++){
            Mask pool=own[quad[j]];
            for(int k=0;k<4;k++)if(k!=j)pool=intersect(pool,cross[quad[k]]);
            Frame selected;completions(pool,14,selected,options[j]);
            if(options[j].empty()){ok=false;break;}
        }
        if(!ok)continue;
        std::array<int,4> chosen{};
        auto extend=[&](auto&& self,int i)->void{
            if(i==4){
                ++total;for(auto& row:anchor)print(row);
                for(int k=0;k<4;k++){for(int t:triples[quad[k]])print(oriented[t]);
                    for(int v:options[k][chosen[k]])print(base[v]);}
                std::cout<<'\n';return;
            }
            for(int j=0;j<int(options[i].size());j++){
                bool fits=true;
                for(int k=0;k<i&&fits;k++)for(int u:options[i][j])for(int v:options[k][chosen[k]])
                    if(!(legal[u][v/64]&(uint64_t(1)<<(v%64))))fits=false;
                if(fits){chosen[i]=j;self(self,i+1);}
            }
        };
        extend(extend,0);
    }
    if(!std::cin)return 2;
    std::cerr<<nq<<" "<<total<<"\n";
}
