// Independent mate generation as an exact cover of twenty projection slots.
// Input: 17 anchor rows, 8 generators, and five short dual vectors per branch.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Word=array<int,17>;
using U=uint64_t;
using Mask=array<U,16>;
int dot(const Word& a,const Word& b){return inner_product(a.begin(),a.end(),b.begin(),0);}
Word readword(){
    string s; cin>>s;
    if(s.size()!=17 || s.find_first_not_of("012")!=string::npos)throw runtime_error("input");
    Word a;for(int i=0;i<17;i++)a[i]=(s[i]=='2'?-1:s[i]-'0');return a;
}
void add(Mask& m,int v){m[v/64]|=U(1)<<(v%64);}
void removebit(Mask& m,int v){m[v/64]&=~(U(1)<<(v%64));}

struct Audit {
    array<Word,17> anchor; int n=0,blocks=0;
    vector<Word> rows;
    vector<unsigned> slots;
    array<Mask,20> classes{};
    vector<Mask> ortho,legal,conflict;
    array<int,17> chosen{};
    vector<array<int,17>> mates;

    void read(){
        for(auto& w:anchor)w=readword();
        array<Word,8> gen;for(auto& g:gen)g=readword();
        array<Word,5> dirs;for(auto& a:dirs)a=readword();
        for(int s=1;s<6561;s++){
            Word x{};int z=s;
            for(auto& g:gen){int c=z%3;z/=3;for(int i=0;i<17;i++)x[i]+=c*g[i];}
            for(int& e:x){e=(e+36)%3;if(e==2)e=-1;}
            if(dot(x,x)!=9 || *find_if(x.begin(),x.end(),[](int q){return q!=0;})<0)continue;
            bool ok=true;
            for(auto& w:anchor){auto v=abs(dot(w,x));if(v!=3 && v!=0)ok=false;}
            if(!ok)continue;
            int id=rows.size();unsigned covered=0;
            for(int i=0;i<5;i++){
                int d=dot(dirs[i],x);
                if(!d)continue;
                if(abs(d)!=3)throw runtime_error("dual");
                int slot=0,missing=0;
                for(int j=0;j<17;j++)if(dirs[i][j]){
                    if(!x[j]){covered|=1u<<(4*i+slot);++missing;}++slot;
                }
                if(slot!=4 || missing!=1)throw runtime_error("slot");
            }
            rows.push_back(x);slots.push_back(covered);
            for(int i=0;i<20;i++)if(covered>>i&1)add(classes[i],id);
        }
        n=rows.size();blocks=(n+63)/64;if(blocks>16)throw runtime_error("capacity");
        ortho.resize(n);legal.resize(n);conflict.resize(n);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int v=abs(dot(rows[i],rows[j]));
            if(v==0){add(ortho[i],j);if(!(slots[i]&slots[j]))add(legal[i],j);}
            if(v!=3 && v!=0)add(conflict[i],j);
        }
    }
    void tail(Mask pool,int depth){
        if(depth==17){mates.push_back(chosen);return;}
        int count=0;for(int i=0;i<blocks;i++)count+=popcount(pool[i]);
        for(int i=0;i<blocks;i++)while(pool[i]){
            if(count--<17-depth)return;
            int v=64*i+countr_zero(pool[i]);removebit(pool,v);Mask next{};
            for(int j=i;j<blocks;j++)next[j]=pool[j]&ortho[v][j];
            chosen[depth]=v;tail(next,depth+1);
        }
    }
    void cover(const Mask& pool,unsigned missing,int depth){
        if(!missing){tail(pool,depth);return;}
        if(depth==17)return;
        int smallest=n+1,slot=-1;
        for(unsigned m=missing;m;m&=m-1){
            int j=countr_zero(m),count=0;
            for(int b=0;b<blocks;b++)count+=popcount(pool[b]&classes[j][b]);
            if(!count)return;
            if(count<smallest){smallest=count;slot=j;}
        }
        for(int b=0;b<blocks;b++)for(U bits=pool[b]&classes[slot][b];bits;bits&=bits-1){
            int v=64*b+countr_zero(bits);Mask next{};
            for(int j=0;j<blocks;j++)next[j]=pool[j]&legal[v][j];
            chosen[depth]=v;cover(next,missing&~slots[v],depth+1);
        }
    }
    // Count 2-, 3-, 4-, and 5-cliques via strictly increasing vertex indices.
    array<unsigned long long,6> clique_counts() const {
        size_t m=mates.size(),nb=(m+63)/64;
        vector<vector<U>> forbid(n,vector<U>(nb));
        for(size_t i=0;i<m;i++){
            Mask f{};for(int u:mates[i])for(int b=0;b<blocks;b++)f[b]|=conflict[u][b];
            for(int b=0;b<blocks;b++)for(U bits=f[b];bits;bits&=bits-1)
                forbid[64*b+countr_zero(bits)][i/64]|=U(1)<<(i%64);
        }
        vector<vector<int>> next(m);
        for(size_t i=0;i<m;i++){
            for(size_t b=i/64;b<nb;b++){
                U mask=0;for(int v:mates[i])mask|=forbid[v][b];
                for(U bits=~mask;bits;bits&=bits-1){
                    size_t j=64*b+countr_zero(bits);
                    if(j>i && j<m)next[i].push_back(j);
                }
            }
        }
        array<unsigned long long,6> counts{};
        counts[1]=m;
        for(size_t i=0;i<m;i++){
            counts[2]+=next[i].size();
            for(int j:next[i]){
                vector<int> common;
                set_intersection(next[i].begin(),next[i].end(),next[j].begin(),next[j].end(),back_inserter(common));
                counts[3]+=common.size();
                for(int k:common){
                    vector<int> four;
                    set_intersection(common.begin(),common.end(),next[k].begin(),next[k].end(),back_inserter(four));
                    counts[4]+=four.size();
                    for(int l:four){
                        auto emit=[](const Word& w){for(auto x:w)cout<<((x+3)%3);cout<<' ';};
                        for(const auto& w:anchor) emit(w);
                        for(int index:vector<int>{int(i),j,k,l})
                            for(int row:mates[index]) emit(rows[row]);
                        cout<<'\n';
                    }
                    for(int l:four)for(int h:four)counts[5]+=binary_search(next[l].begin(),next[l].end(),h);
                }
            }
        }
        return counts;
    }
};
int main(){
    int w,c;
    while(cin>>w>>c){
        Audit a;a.read();
        Mask pool{};for(int i=0;i<a.n;i++)add(pool,i);
        a.cover(pool,(1u<<20)-1,0);
        a.clique_counts();
    }
}