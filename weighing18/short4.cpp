#include <algorithm>
#include <cassert>
#include <array>
#include <vector>
#include <iostream>
#ifdef NDEBUG
#error assertions_required
#endif
#include <cstdlib>
using namespace std;
template<int S> struct Bits{
 static constexpr int m=(S+63)/64;
 unsigned long long a[m]={};
 inline void add(int i){a[i/64]|=1ULL<<(i%64);}
 inline void del(int i){a[i/64]&=~(1ULL<<(i%64));}
 inline int first(int j=0) const{for(;j<m;j++)if(a[j])return 64*j+__builtin_ctzll(a[j]);return -1;}
 inline int size()const{int k=0;for(auto w:a)k+=__builtin_popcountll(w);return k;}
 inline void operator&=(const Bits& o){for(int i=0;i<m;i++)a[i]&=o.a[i];}
 inline void subtract(const Bits& o){for(int i=0;i<m;i++)a[i]&=~o.a[i];}
};
using row=array<int,18>;
using Q=Bits<1536>;using H=Bits<768>;
Q adj[1536]; H ort[768],own[1536],ok[1536];
int qnum,rnum,id;long long leaves,steps,tries;
int dot(const row& x,const row& y){int s=0;for(int j=0;j<18;j++)s+=x[j]*y[j];return s;}
void read(row& x){for(auto& a:x){cin>>a;assert(cin&&abs(a)<=1);}assert(dot(x,x)==9);}
template<class T> int color(T S,T* adj,int goal){
 int n=0;
 while(S.first()>=0 && ++n<goal){
   T c=S;
   for(int i=c.first();i>=0;i=c.first(i/64)){S.del(i);c.del(i);c.subtract(adj[i]);}
 }
 return n;
}
bool clique(H A,int k){
 if(!k)return true;
 if(A.size()<k||color(A,ort,k)<k)return false;
 for(int v=A.first();v>=0;v=A.first(v/64)){
    A.del(v);H B=A;B&=ort[v];if(clique(B,k-1))return true;
 }
 return false;
}
int which[9];
H cross[768];
array<row,4> firstQ[1536];
// Select k rows for one residual set. Retain all cross-compatible rows for the other.
bool pairtest(H A, H B, int k,int goal=14){
 if(!k)return clique(B,goal);
 if(A.size()<k||B.size()<goal||color(A,ort,k)<k)return false;
 for(int v=A.first();v>=0;v=A.first(v/64)){
    A.del(v);H S=A,T=B;S&=ort[v];T&=cross[v];
    if(pairtest(S,T,k-1,goal))return true;
 }
 return false;
}
long long allsingle=0,pairs=0;
Q mySecond[1536],otherSecond[1536],adjSecond[1536];

array<row,4> secQ[1536];
H myExtra[1536],otherExtra[1536];
int extra[9];
long long secondTuples=0;
// Complete the union of the two quartets in each matrix (shared lines count once).
bool finalize(){
 ++secondTuples;
 H B[9]; int sizes[9];int p[9];
 for(int i=0;i<9;i++){
   p[i]=i;B[i]=own[which[i]];B[i]&=myExtra[extra[i]];
   for(int j=0;j<9;j++) if(j!=i){B[i]&=ok[which[j]];B[i]&=otherExtra[extra[j]];}
   int same=0;
   for(auto& r:firstQ[which[i]])for(auto& s:secQ[extra[i]])if(abs(dot(r,s))==9)++same;
   sizes[i]=10+same;
   if(B[i].size()<sizes[i]||color(B[i],ort,sizes[i])<sizes[i])return false;
 }
 sort(p,p+9,[&](int i,int j){return B[i].size()-sizes[i]<B[j].size()-sizes[j];});
 for(int i=0;i<9;i++)if(!clique(B[p[i]],sizes[p[i]]))return false;
 ++allsingle;
 for(int i=0;i<9;i++)for(int j=i+1;j<9;j++){
    ++pairs;int a=p[i],b=p[j];
    if(!pairtest(B[a],B[b],sizes[a],sizes[b]))return false;
 }
 return true;
}

void setup(const vector<array<row,4>>& X,const vector<row>& R){
 int n;cin>>n;assert(n<=1536);
 vector<array<row,4>> Y(n);for(auto& q:Y)for(auto& r:q)read(r);
 for(int i=0;i<qnum;i++)firstQ[i]=X[i];
 for(int i=0;i<n;i++){
   secQ[i]=Y[i];
   for(int j=0;j<rnum;j++){
    int b=0;for(auto& x:Y[i])b=max(b,abs(dot(x,R[j])));
    if(!b)myExtra[i].add(j); if(b<=3)otherExtra[i].add(j);
   }
 }
 for(int i=0;i<qnum;i++)for(int j=0;j<n;j++){
    bool same=true,other=true;
    for(auto& x:X[i])for(auto& y:Y[j]){
        int w=abs(dot(x,y));
        if(w!=0&&w!=9)same=false;
        if(w>3)other=false;
    }

    if(same)mySecond[i].add(j);
    if(other)otherSecond[i].add(j);
 }
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
    bool good=true;
    for(auto& x:Y[i])for(auto& y:Y[j]) if(abs(dot(x,y))>3)good=false;
    if(good)adjSecond[i].add(j);
 }
}
// Each slot is a matrix. The permutation P tracks the original slot indices.
bool selectSecond(array<Q,9> pool,int d,array<int,9> P){
 if(d==9)return finalize();
 int a=d;
 for(int j=d+1;j<9;j++)if(pool[j].size()<pool[a].size())a=j;
 swap(pool[d],pool[a]);swap(P[d],P[a]);
 for(int v=pool[d].first();v>=0;v=pool[d].first(v/64)){
     pool[d].del(v);auto next=pool;
     for(int j=d+1;j<9;j++)next[j]&=adjSecond[v];
     extra[P[d]]=v;if(selectSecond(next,d+1,P))return true;
 }
 return false;
}
bool second(){
 array<Q,9> pool;
 for(int j=0;j<9;j++){
     pool[j]=mySecond[which[j]];
     for(int h=0;h<9;h++)if(j!=h)pool[j]&=otherSecond[which[h]];
     if(pool[j].first()<0)return false;
 }
 return selectSecond(pool,0,{0,1,2,3,4,5,6,7,8});
}

bool feasible(){
 ++leaves;
 if(id==134)return second();
 H pool[9];int p[9];
 for(int i=0;i<9;i++){
   p[i]=i;pool[i]=own[which[i]];
   for(int j=0;j<9;j++) if(j!=i)pool[i]&=ok[which[j]];
 }
 sort(p,p+9,[&](int i,int j){return pool[i].size()<pool[j].size();});
 for(int a=0;a<9;a++){
   ++tries;
   if(!clique(pool[p[a]],14))return false;
 }
 ++allsingle;
 for(int a=0;a<9;a++)for(int b=a+1;b<9;b++){
   ++pairs;
   if(!pairtest(pool[p[a]],pool[p[b]],14))return false;
 }
 for(int i=0;i<9;i++)cerr<<which[i]<<" ";cerr<<endl;
 return true;
}
// Exhaust all nine-cliques in the first quartet graph, pruned by proper colorings.
bool visit(Q S,int d){
 ++steps;
 if(d==9)return feasible();
 if(S.size()<9-d)return false;
#ifndef UNCOLORED
 if(d<8&&color(S,adj,9-d)<9-d)return false;
#endif
 for(int v=S.first();v>=0;v=S.first(v/64)){
    S.del(v); Q U=S; U&=adj[v];which[d]=v;
    if(visit(U,d+1))return true;
 }
 return false;
}
int main(){
 int count=0;
 while(cin>>id>>qnum>>rnum){
    steps=tries=leaves=allsingle=pairs=0;assert(qnum<=1536&&rnum<=768);
    vector<array<row,4>> X(qnum);vector<row> R(rnum);
    for(auto& q:X)for(auto& r:q)read(r);
    for(auto& r:R)read(r);
    for(int i=0;i<rnum;i++){
      ort[i]=H{};cross[i]=H{};for(int j=0;j<rnum;j++) if(abs(dot(R[i],R[j]))<=3)cross[i].add(j);
      for(int j=0;j<rnum;j++) if(!dot(R[i],R[j]))ort[i].add(j);
    }
    Q S;
    for(int i=0;i<qnum;i++){
      S.add(i);adj[i]=Q{};ok[i]=own[i]=H{};
      for(int j=0;j<qnum;j++)if(i!=j){
       bool good=true;
       for(auto& x:X[i])for(auto& y:X[j]){int u=dot(x,y);if(u!=0&&u!=3)good=false;}
       if(good)adj[i].add(j);
      }
      for(int j=0;j<rnum;j++){
       int b=0;for(auto& x:X[i])b=max(b,abs(dot(x,R[j])));
       if(!b)own[i].add(j); if(b<=3)ok[i].add(j);
      }
    }
    secondTuples=0;
    if(id==134)setup(X,R);
    bool z=visit(S,0);
    cout<<id<<" q="<<qnum<<" residual="<<rnum<<" nodes="<<steps<<" nine="<<leaves<<" tuples="<<secondTuples<<" tests="<<tries<<" singles="<<allsingle<<" pairs="<<pairs<<" survives="<<z<<endl;
    assert(!z);
    count++;
 }
 assert(count==27);
 cout<<"All 27 dual-distance-four cases excluded."<<endl;
}
