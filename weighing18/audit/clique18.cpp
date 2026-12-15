// Count every clique in the lower triangle graph from clique18.py.
// Input is 64-bit little endian. Requires assertions enabled.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <algorithm>
#include <iostream>
#include <fstream>
#ifdef NDEBUG
#error assertions_required
#endif
using namespace std;
using word=uint64_t;
constexpr int N=36880,W=(N+63)/64;
word G[N][W];
uint64_t countBySize[19];
int path[19];
vector<int> pools[19];
int record=0;
ofstream eights("check18.eights");
void more(int n){
    auto& p=pools[n];
    if(!p.empty())assert(n<18);
    countBySize[n+1]+=p.size();
    if(n==7)for(int v:p){
        for(int k=0;k<n;k++)eights<<path[k]<<" ";
        eights<<v<<"\n";
    }
    if(!p.empty() && n+1>record){
        record=n+1;
        for(int i=0;i<n;i++)cerr<<path[i]<<" ";
        cerr<<p.front()<<endl;
    }
    for(size_t j=1;j<p.size();j++){
        int x=p[j];
        path[n]=x;
        auto& q=pools[n+1];q.clear();
        for(size_t k=0;k<j;k++){
            int y=p[k];
            if((G[x][y>>6]>>(y&63))&1)q.push_back(y);
        }
        if(!q.empty())more(n+1);
    }
}
int main(){
    assert(fread(G,sizeof(word),N*W,stdin)==N*W);
    assert(fgetc(stdin)==EOF);
    countBySize[1]=N;
    for(int i=0;i<N;i++){
        path[0]=i;
        for(int a=0;a<W;a++)for(word w=G[i][a];w;w&=w-1){
            int j=(a<<6)+__builtin_ctzll(w);
            assert(j<i);
            path[1]=j;countBySize[2]++;
            auto& p=pools[2];
            p.clear();
            for(int b=0;b<=a;b++){
                for(word t=G[i][b]&G[j][b];t;t&=t-1)p.push_back(64*b+__builtin_ctzll(t));
            }
            more(2);
        }
    }
    for(int i=1;i<=9;i++)cout<<i<<' '<<countBySize[i]<<endl;
    assert(record==8);
    assert(countBySize[2]==26652656&&countBySize[8]>0&&countBySize[9]==0);
}
