// Independent paired enumeration. Compile C++17 with assertions enabled.
#include <array>
#include <vector>
#include <cstdint>
#include <cassert>
#include <iostream>
#include <fstream>
#include <algorithm>
#include <set>
#ifdef NDEBUG
#error assertions_required
#endif
using namespace std;
using word=uint64_t;
using Row=array<int,18>;
using Frame=array<int,18>;
struct Pair {int x,y;};
using Mask=array<word,12>; // 768 bits per paired class
using Pool=array<Mask,8>;
vector<Pair> groups[8];
vector<int> singles[10];
Row rows[668];
bool orth[668][668], present[668];
Pool nbr[6048];
array<word,2> finish[6048][2]; // for groups 8 and 9
Frame selected;
set<Frame> generated;
long long visits[9],processed;
void extend(int d,const Pool &p, array<word,2> a, array<word,2> b){
  visits[d]++;
  if(d==8){
    for(int w=0;w<2;w++)for(word u=a[w];u;u&=u-1){
      selected[16]=singles[8][64*w+__builtin_ctzll(u)];
      for(int t=0;t<2;t++)for(word v=b[t];v;v&=v-1){
        selected[17]=singles[9][64*t+__builtin_ctzll(v)];
        assert(orth[selected[16]][selected[17]]);
        auto f=selected;sort(f.begin(),f.end());
        assert(generated.insert(f).second);
        processed++;
      }
    }
    return;
  }
  for(int w=0;w<12;w++)for(word u=p[d][w];u;u&=u-1){
     int i=64*w+__builtin_ctzll(u);
     int k=d*756+i;
     array<word,2> aa,bb;
     for(int t=0;t<2;t++){
        aa[t]=a[t]&finish[k][0][t];bb[t]=b[t]&finish[k][1][t];
     }
     if(!(aa[0]|aa[1])||!(bb[0]|bb[1]))continue;
     Pool q;
     bool ok=true;
     for(int h=d+1;h<8;h++){
        word m=0;
        for(int t=0;t<12;t++)m|=(q[h][t]=p[h][t]&nbr[k][h][t]);
        if(!m){ok=false;break;}
     }
     if(ok){
        selected[2*d]=groups[d][i].x;selected[2*d+1]=groups[d][i].y;
        extend(d+1,q,aa,bb);
     }
  }
}
int main(){
  ifstream z("check18.in");
  int g,id;
  while(z>>g>>id){
    assert(0<=g&&g<10&&18<=id&&id<668&&!present[id]);
    present[id]=true;singles[g].push_back(id);
    for(int &a:rows[id])assert(z>>a);
  }
  for(int i=18;i<668;i++)if(present[i])for(int j=18;j<668;j++)if(present[j]){
    int d=0;
    for(int k=0;k<18;k++)d+=rows[i][k]*rows[j][k];
    assert(d%3==0);
    orth[i][j]=(d==0);
  }
  for(int i:singles[8])for(int j:singles[9])assert(orth[i][j]);
  Pool p={};
  for(int h=0;h<8;h++){
    assert(singles[h].size()==63);
    for(int i:singles[h])for(int j:singles[h])if(i<j&&orth[i][j])groups[h].push_back({i,j});
    assert(groups[h].size()==756);
    for(int j=0;j<756;j++)p[h][j>>6]|=word(1)<<(j&63);
  }
  assert(singles[8].size()==72&&singles[9].size()==72);
  for(int h=0;h<8;h++)for(int i=0;i<756;i++){
    auto a=groups[h][i];int k=h*756+i;
    auto good=[&](int v){return orth[v][a.x]&&orth[v][a.y];};
    for(int t=h+1;t<8;t++)for(int j=0;j<756;j++){
      auto b=groups[t][j];
      if(good(b.x)&&good(b.y))nbr[k][t][j>>6]|=word(1)<<(j&63);
    }
    for(int t=0;t<2;t++)for(int j=0;j<72;j++)if(good(singles[t+8][j]))finish[k][t][j>>6]|=word(1)<<(j&63);
  }
  array<word,2> ab={~word(0),255};
  extend(0,p,ab,ab);
  cout<<"paired groups 8 x 756, single groups 2 x 72. visited";
  for(auto u:visits)cout<<' '<<u;
  cout<<"\nframes generated "<<processed<<endl;
  assert(processed==36880);
  ofstream out("check18.frames");
  for(const auto& f:generated){
    for(int a:f)out<<a<<" ";
    out<<"\n";
  }
  assert(out.good());
  ifstream recorded("../all144.txt");
  if(recorded){
    Frame f;
    while(recorded>>f.front()){
      for(int j=1;j<18;j++)assert(recorded>>f[j]);
      sort(f.begin(),f.end());
      assert(generated.erase(f)==1);
    }
    cout<<"comparison to all144.txt: "<<generated.size()<<" unmatched"<<endl;
    assert(generated.empty());
  }
}
