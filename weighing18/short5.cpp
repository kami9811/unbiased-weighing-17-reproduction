// Read 648 grouped row lines. Exhaust all eligible 18-frames and test compatibility.
#include <algorithm>
#include <fstream>
#include <cassert>
#include <array>
#include <vector>
#include <cstdint>
#include <bitset>
#include <iostream>
#ifdef NDEBUG
#error assertions_required
#endif
using namespace std;
constexpr int N=648;
using Mask=bitset<N>;
using Row=array<int,18>;
using Frame=array<int,18>;
using Word=uint64_t;
Row lines[N];
int labels[N];
Mask orth[N],groups[10];
int quota[10];
vector<int> banned[N];
vector<Frame> frames;
Frame partial;
int product(const Row& a,const Row& b){
 int s=0;for(int i=0;i<18;++i)s+=a[i]*b[i];return s;
}
// Pick an unfilled group with minimum available rows and use its entire quota.
void complete(Mask pool,int used){
 if(used==18){frames.push_back(partial);return;}
 int g=-1,best=N+1;
 for(int h=0;h<10;h++)if(quota[h]){
    int k=(pool&groups[h]).count();
    if(k<quota[h])return;
    if(k<best){g=h;best=k;}
 }
 assert(g!=-1);
 int t=quota[g];quota[g]=0;
 Mask choices=pool&groups[g];
 pool&=~groups[g];
 for(int i=0;i<N;i++)if(choices[i]){
    partial[used]=i;
    if(t==1)complete(pool&orth[i],used+1);
    else for(int j=i+1;j<N;++j)if(choices[j]&&orth[i][j]){
        partial[used+1]=j;
        complete(pool&orth[i]&orth[j],used+2);
    }
 }
 quota[g]=t;
}
vector<vector<Word>> adj;
long long visits=0;
// In each call, P consists of the common neighbours still available.
// Return true as soon as k further pairwise compatible frames can be chosen.
bool exists(vector<int>& P,int k){
 ++visits;
 if(k==1)return !P.empty();
 while(int(P.size())>=k){
    int v=P.back();P.pop_back();
    vector<int> next;
    const auto& row=adj[v];
    for(int x:P)if((row[x>>6]>>(x&63))&1ULL)next.push_back(x);
    if(int(next.size())>=k-1 && exists(next,k-1))return true;
 }
 return false;
}
int main(){
 for(int i=0;i<N;i++){
    int g;cin>>g;assert(cin&&g>=0&&g<10);
    groups[g].set(i);cin>>labels[i];assert(labels[i]>=18&&labels[i]<668);
    for(auto& a:lines[i]){cin>>a;assert(cin&&abs(a)<=1);}
    assert(product(lines[i],lines[i])==9);
 }
 int tail;assert(!(cin>>tail));
 for(int h=0;h<10;++h){
    quota[h]=h<8?2:1;assert(groups[h].count()==(h<8?63:72));
 }
 for(int i=0;i<N;++i)for(int j=0;j<N;++j){
    int p=abs(product(lines[i],lines[j]));
    assert(p%3==0);
    if(p==0)orth[i].set(j);
    if(p>3)banned[i].push_back(j);
 }
 complete(~Mask(),0);
 const int m=frames.size(),w=(m+63)/64;
 cout<<"frames="<<m<<endl;
 assert(m==36880);
 ofstream saved("all144.txt");
 for(const auto& frame:frames){
     for(int x:frame)saved<<labels[x]<<' ';
     saved<<'\n';
 }
 saved.close();assert(saved.good());
 vector<vector<Word>> conflict(N,vector<Word>(w));
 for(int j=0;j<m;++j)for(int x:frames[j])for(int y:banned[x])
    conflict[y][j>>6]|=1ULL<<(j&63);
 adj.assign(m,vector<Word>(w,~0ULL));
 vector<int> P;long long twice=0;
 for(int i=0;i<m;++i){
    auto& r=adj[i];
    for(int x:frames[i])for(int j=0;j<w;++j)r[j]&=~conflict[x][j];
    if(m%64)r.back()&=(1ULL<<(m%64))-1;
    assert(!((r[i>>6]>>(i&63))&1ULL));
    for(auto a:r)twice+=__builtin_popcountll(a);
    P.push_back(i);
 }
 cout<<"compatible pairs="<<twice/2<<endl;
 auto copy=P;
 bool hit=exists(copy,8);
 cout<<"eight="<<hit<<endl;assert(hit);
 visits=0;bool nine=exists(P,9);
 cout<<"nine="<<nine<<" search calls="<<visits<<endl;
 assert(!nine);
}
