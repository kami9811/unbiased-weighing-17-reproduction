// Independent all-family export adapted from the single-direction frame_search.cpp.
// The compared export.cpp instead uses all five directions simultaneously.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using U=uint64_t;
using Vec=array<int,17>;
using Frame=array<int,17>;
constexpr int blocks=16; // 955 weight-nine lines in each rootless code.
using Bits=array<U,blocks>;

struct Line {
    unsigned plus=0,minus=0;
    explicit Line(const Vec& x) {
        for(int j=0;j<17;j++) {
            if(x[j]==1) plus|=1u<<j;
            if(x[j]==-1) minus|=1u<<j;
        }
    }
    int dot(const Line& v) const {
        return popcount((plus&v.plus)|(minus&v.minus))-popcount((plus&v.minus)|(minus&v.plus));
    }
};
Vec read_vec(istream& in) {
    string x; in>>x;
    if(x.size()!=17 || x.find_first_not_of("012")!=string::npos) throw runtime_error("bad word");
    Vec v{}; for(int j=0;j<17;j++) v[j]=(x[j]=='2'?-1:x[j]-'0');
    return v;
}
void print_vec(ostream& out, const Vec& x) {
    for(int a:x)out<<(a+3)%3;
}
void clear_bit(Bits& b,int i){ b[i/64]&=~(U(1)<<(i%64)); }
void set_bit(Bits& b,int i){ b[i/64]|=U(1)<<(i%64); }

struct Search {
    int seed=0,ext=0,n=0,nw=0;
    vector<Vec> original, rows, dirs;
    vector<Line> lines;
    vector<Bits> orth;
    vector<Frame> mates;
    vector<vector<int>> neighbors;
    vector<int> best;
    unsigned long long edges=0;
    size_t quartets=0;
    void load(istream& in) {
        vector<Line> anchor;
        for(int j=0;j<17;j++){original.push_back(read_vec(in));anchor.emplace_back(original.back());}
        vector<Vec> g(8);
        for(auto& v:g)v=read_vec(in);
        for(int j=0;j<5;j++)dirs.push_back(read_vec(in));
        for(int coeff=1;coeff<6561;coeff++){
            int h=coeff;
            while(h%3==0)h/=3;
            if(h%3!=1)continue;
            Vec x{};h=coeff;
            for(int j=0;j<8;j++,h/=3) for(int k=0;k<17;k++) x[k]+=(h%3)*g[j][k];
            for(auto& z:x){z=(z%3+3)%3;if(z==2)z=-1;}
            Line l(x);
            if(l.dot(l)!=9)continue;
            bool ok=true;
            for(const auto& w:anchor){int d=abs(l.dot(w));if(d!=3 && d!=0){ok=false;break;}}
            if(ok){rows.push_back(x);lines.push_back(l);}
        }
        n=rows.size(); nw=(n+63)/64;
        if(n>blocks*64)throw runtime_error("bitset size");
        orth.resize(n);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(lines[i].dot(lines[j])==0)set_bit(orth[i],j);
    }
    void complete(Bits pool,Frame& path,int depth) {
        if(depth==17){mates.push_back(path);return;}
        // Color the candidate graph into independent sets. A color can occur once.
        array<uint16_t,1024> order,bound; int length=0,color=0;
        Bits left=pool;
        for(;;){
            bool empty=true; Bits free=left; ++color;
            for(int b=0;b<nw;b++){
                while(free[b]){
                    empty=false;int u=64*b+countr_zero(free[b]);
                    order[length]=u;bound[length++]=color;
                    clear_bit(left,u);clear_bit(free,u);
                    for(int t=b;t<nw;t++) free[t]&=~orth[u][t];
                }
            }
            if(empty)break;
        }
        for(int j=length-1;j>=0;j--){
            if(depth+bound[j]<17)break;
            int u=order[j];clear_bit(pool,u);
            Bits child{};for(int b=0;b<nw;b++)child[b]=pool[b]&orth[u][b];
            path[depth]=u;complete(child,path,depth+1);
        }
    }
    void enumerate() {
        // Minimize the number of rows meeting a short dual direction.
        int min_count=n+1,bestdir=-1;
        for(int j=0;j<5;j++){
            Line a(dirs[j]);int count=0;
            for(const auto& x:lines)count+=x.dot(a)!=0;
            if(count<min_count){min_count=count;bestdir=j;}
        }
        auto a=dirs[bestdir];Line axis(a);
        vector<int> support;for(int i=0;i<17;i++)if(a[i])support.push_back(i);
        if(support.size()!=4)throw runtime_error("invalid direction");
        array<vector<int>,4> bins;Bits remaining{};
        for(int i=0;i<n;i++){
            int d=lines[i].dot(axis);
            if(d==0){set_bit(remaining,i);continue;}
            if(abs(d)!=3)throw runtime_error("non-dual direction");
            int zeros=0;
            for(int b=0;b<4;b++)if(rows[i][support[b]]==0){bins[b].push_back(i);++zeros;}
            if(zeros!=1)throw runtime_error("bad coordinate signature");
        }
        // One row misses each of the four support positions in every frame:
        // after orientation, their sum is 3a and each has three positive matches.
        Frame path{};
        for(int i:bins[0])for(int j:bins[1]){
            if(lines[i].dot(lines[j]))continue;
            for(int k:bins[2]){
                if(lines[k].dot(lines[i])||lines[k].dot(lines[j]))continue;
                for(int l:bins[3]){
                    if(lines[l].dot(lines[i])||lines[l].dot(lines[j])||lines[l].dot(lines[k]))continue;
                    // Four orthogonal rows exhausting the norm of a force the sum equation.
                    path[0]=i;path[1]=j;path[2]=k;path[3]=l;
                    Bits eligible{};
                    for(int b=0;b<nw;b++)eligible[b]=remaining[b]&orth[i][b]&orth[j][b]&orth[k][b]&orth[l][b];
                    ++quartets;complete(eligible,path,4);
                }
            }
        }
    }
    void build_edges(){
        int m=mates.size(),mb=(m+63)/64;
        vector<vector<U>> uses(n,vector<U>(mb)),ok(n,vector<U>(mb,~U(0)));
        for(int u=0;u<m;u++)for(int i:mates[u])uses[i][u/64]|=U(1)<<(u%64);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(abs(lines[i].dot(lines[j]))>3)
            for(int b=0;b<mb;b++)ok[i][b]&=~uses[j][b];
        neighbors.resize(m);
        for(int u=0;u<m;u++){
            vector<U> bits(mb,~U(0));
            for(int i:mates[u])for(int b=u/64;b<mb;b++)bits[b]&=ok[i][b];
            for(int b=u/64;b<mb;b++)while(bits[b]){
                int v=64*b+countr_zero(bits[b]);bits[b]&=bits[b]-1;
                if(v>u && v<m){neighbors[u].push_back(v);neighbors[v].push_back(u);++edges;}
            }
        }
        for(auto& row:neighbors)sort(row.begin(),row.end());
    }
    array<unsigned long long,6> clique_counts(ostream& witnesses) const {
        array<unsigned long long,6> totals{};
        totals[1]=mates.size();
        for(int i=0;i<int(mates.size());++i){
            const auto& ni=neighbors[i];
            auto forward=upper_bound(ni.begin(),ni.end(),i);
            totals[2]+=ni.end()-forward;
            for(auto it=forward;it!=ni.end();++it){
                int j=*it;
                const auto& nj=neighbors[j];
                vector<int> common;
                set_intersection(it+1,ni.end(),nj.begin(),nj.end(),back_inserter(common));
                totals[3]+=common.size();
                for(auto k=common.begin();k!=common.end();++k){
                    const auto& nk=neighbors[*k];
                    vector<int> four;
                    set_intersection(k+1,common.end(),nk.begin(),nk.end(),back_inserter(four));
                    totals[4]+=four.size();
                    for(auto l=four.begin();l!=four.end();++l){
                        witnesses<<seed<<' '<<ext<<' ';
                        for(const auto& row:original){print_vec(witnesses,row);witnesses<<' ';}
                        for(int f:array<int,4>{i,j,*k,*l})
                            for(int u:mates[f]){print_vec(witnesses,rows[u]);witnesses<<' ';}
                        witnesses<<'\n';
                        const auto& nl=neighbors[*l];
                        for(auto m=l+1;m!=four.end();++m)
                            totals[5]+=binary_search(nl.begin(),nl.end(),*m);
                    }
                }
            }
        }
        if(totals[2]!=edges)throw runtime_error("edge total error");
        return totals;
    }
    void run(ostream& out,ostream& witnesses) {
        enumerate();build_edges();
        const auto totals=clique_counts(witnesses);
        int max_family=1;
        for(int k=1;k<=5;++k)if(totals[k])max_family=k+1;
        out<<seed<<' '<<ext<<' '<<n<<' '<<quartets;
        for(int k=1;k<=5;++k)out<<' '<<totals[k];
        out<<' '<<max_family<<'\n'<<flush;
    }
};
int main(int argc,char** argv) {
    if(argc!=2)return 2;
    ofstream witnesses(argv[1]);
    if(!witnesses)throw runtime_error("could not open output");
    int i,j;
    while(cin>>i>>j){Search s;s.seed=i;s.ext=j;s.load(cin);s.run(cout,witnesses);}
}
