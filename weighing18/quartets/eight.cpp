// Exclusion of 8 frames at dual distance 4, order 18, weight 9.
// Input: records from input.py.  Compile with C++17 and assertions.
#include <algorithm>
#include <cstdlib>
#include <map>
#include <fstream>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <memory>
#include <vector>
#ifdef NDEBUG
#error This check requires assertions
#endif
using namespace std;

using Vec = array<int,18>;
using Four = array<int,4>;
using Eight = array<int,8>;

int dot(const Vec& x, const Vec& y) {
    int z=0;
    for(int j=0;j<18;j++) z += x[j]*y[j];
    return z;
}

template<int n> struct Mask {
    uint64_t w[n/64]{};
    void insert(int x){ assert(x>=0 && x<n); w[x/64]|=1ULL<<(x%64); }
    int pop(){
        for(int i=0;i<n/64;i++) if(w[i]){
            int j=__builtin_ctzll(w[i]);
            w[i]&=w[i]-1;
            return 64*i+j;
        }
        return -1;
    }
    int size() const{
        int s=0;
        for(auto x:w) s+=__builtin_popcountll(x);
        return s;
    }
    Mask operator&(const Mask& b) const{
        Mask r;
        for(int i=0;i<n/64;i++) r.w[i]=w[i]&b.w[i];
        return r;
    }
};
constexpr int maxRows=704, maxSets=1472;
using R=Mask<maxRows>;
using F=Mask<maxSets>;

struct Quartet {
    Four rows;
    R within, across;
};
struct Case {
    vector<Vec> lines, directions;
    vector<Quartet> A,B;
    R perpendicular[maxRows], compatible[maxRows];
    F edgesA[maxSets], edgesB[maxSets], partner[maxSets], outside[maxSets];
    int needed[maxSets][maxSets];
    Eight I,J;
    long long roots=0, assignments=0, singles=0;
    array<Vec,8> G;

    // Generate signs in the order + then -, with first sign fixed.
    void directionsAt(Vec& a, Four support, int j, int start){
        if(j==4){
            for(int s=0;s<8;s++){
                for(int i=0;i<4;i++) a[support[i]]=(s&(8>>i)) ? -1 : 1;
                bool good=true;
                for(auto& v:G) if(dot(a,v)%3!=0) good=false;
                if(good) directions.push_back(a);
            }
            for(int i:support) a[i]=0;
        } else {
            for(int i=start;i<18;i++){
                support[j]=i;
                directionsAt(a,support,j+1,i+1);
            }
        }
    }
    void readCode(){
        for(auto& g:G) for(int& x:g){cin>>x; assert(cin && x>=0 && x<3);}
        for(auto& g:G) for(auto& h:G) assert(dot(g,h)%3==0);
        for(int i=1;i<6561;i++){
            int k=i;
            Vec v{};
            for(auto& g:G){
                for(int h=0;h<18;h++) v[h]+=k%3*g[h];
                k/=3;
            }
            for(int& x:v) x=(x+1)%3-1;
            auto first=find_if(v.begin(),v.end(),[](int x){return x!=0;});
            assert(first!=v.end()); // all nonzero coefficient vectors give nonzero words
            if(*first==1 && dot(v,v)==9) lines.push_back(v);
        }
        assert(lines.size()<=maxRows);
        for(int i=0;i<(int)lines.size();i++) for(int j=0;j<(int)lines.size();j++){
            int v=abs(dot(lines[i],lines[j]));
            if(v==0) perpendicular[i].insert(j);
            if(v<=3) compatible[i].insert(j);
        }
        Vec a{};
        directionsAt(a,{},0,0);
        assert(!directions.empty());
    }
    // Four orthogonal lines with absolute projection three exhaust
    // the direction, by Pythagoras. No sum matching is needed.
    void quartets(vector<Quartet>& list, R choices, Quartet q, int d){
        if(d==4){
            list.push_back(q);
            return;
        }
        for(int i;(i=choices.pop())>=0;){
            Quartet next=q;
            next.rows[d]=i;
            next.within=q.within & perpendicular[i];
            next.across=q.across & compatible[i];
            quartets(list, choices & perpendicular[i], next, d+1);
        }
    }
    bool cross(const Quartet& q,const Quartet& r){
        for(int i:q.rows) for(int j:r.rows) if(abs(dot(lines[i],lines[j]))>3) return false;
        return true;
    }
    void build(vector<Quartet>& list, F* edges, const Vec& a){
        R all, choices;
        for(int i=0;i<(int)lines.size();i++){
            all.insert(i);
            if(abs(dot(lines[i],a))==3) choices.insert(i);
        }
        quartets(list,choices,Quartet{{},all,all},0);
        assert(list.size()<=maxSets);
        for(int i=0;i<(int)list.size();i++) for(int j=0;j<i;j++)
            if(cross(list[i],list[j])){
                edges[i].insert(j);
                edges[j].insert(i);
            }
    }
    void prepareSecond(){
        assert(directions.size()>=2);
        build(B,edgesB,directions[1]);
        for(int i=0;i<(int)A.size();i++) for(int j=0;j<(int)B.size();j++){
            int common=0;
            bool same=true;
            for(int u:A[i].rows) for(int v:B[j].rows){
                if(u==v) ++common;
                else if(dot(lines[u],lines[v])!=0) same=false;
            }
            if(same){
                partner[i].insert(j);
                needed[i][j]=10+common;
            }
            if(cross(A[i],B[j])) outside[i].insert(j);
        }
    }
    // Greedy independent sets partition an orthogonality graph into
    // colour classes. Every orthogonal set meets each class at most once.
    bool enough(R pool,int k){
        for(int c=1;c<=k;c++){
            R available=pool;
            int x=available.pop();
            if(x<0) return false;
            if(c==k) return true;
            do{
                pool.w[x/64]&=~(1ULL<<(x%64));
                for(int h=0;h<maxRows/64;h++) available.w[h]&=~perpendicular[x].w[h];
            } while((x=available.pop())>=0);
        }
        return true;
    }
    // Run the callback on each possible completion, stopping on success.
    template<class Test> bool extend(R pool,int k,R allowed, const Test& test){
        if(k==0) return test(allowed);
        if(pool.size()<k || !enough(pool,k)) return false;
        for(int x;(x=pool.pop())>=0;)
            if(extend(pool & perpendicular[x],k-1,allowed & compatible[x],test)) return true;
        return false;
    }
    bool possible(R pool,int k){
        return extend(pool,k,R{},[](R){return true;});
    }

    struct Slot { R pool; int need; int slack; };
    template<bool two> bool tests(){
        ++assignments;
        Slot residual[8];
        for(int h=0;h<8;h++){
            R pool=A[I[h]].within;
            if(two) pool=pool & B[J[h]].within;
            for(int t=0;t<8;t++) if(h!=t){
                pool=pool & A[I[t]].across;
                if(two) pool=pool & B[J[t]].across;
            }
            int k=two ? needed[I[h]][J[h]] : 14;
            int s=pool.size()-k;
            if(s<0 || !enough(pool,k)) return false;
            residual[h]={pool,k,s};
        }
        sort(residual,residual+8,[](const Slot& a,const Slot& b){return a.slack<b.slack;});
        for(auto& r:residual) if(!possible(r.pool,r.need)) return false;
        ++singles;
        for(int h=0;h<8;h++) for(int t=0;t<h;t++){
            auto& a=residual[t];
            auto& b=residual[h];
            if(!extend(a.pool,a.need,b.pool,[&](R allowed){return possible(allowed,b.need);}))
                return false;
        }
        return true;
    }

    // Match the second set of four rows to each of the eight positions.
    using Options=array<F,8>;
    void match(const Options& choices,unsigned free){
        if(!free){
            if(tests<true>()){
                cerr<<"inconclusive: all pair tests passed"<<endl;
                abort();
            }
            return;
        }
        int slot=-1, best=maxSets+1;
        for(int i=0;i<8;i++) if(free&(1u<<i)){
            int n=choices[i].size();
            if(!n) return;
            if(n<best){best=n;slot=i;}
        }
        free^=1u<<slot;
        F values=choices[slot];
        for(int v;(v=values.pop())>=0;){
            J[slot]=v;
            Options next;
            for(int i=0;i<8;i++) if(free&(1u<<i))
                next[i]=choices[i] & edgesB[v];
            match(next,free);
        }
    }
    // It suffices to know that each listed transformation is a signed
    // permutation preserving the first direction up to sign and permuting
    // all weight-nine lines. No group order or generation claim is needed.
    vector<vector<int>> permutations;
    void symmetry(){
        ifstream input("auts.txt");
        assert(input);
        map<Four,int> lookup;
        for(int i=0;i<(int)A.size();i++) lookup[A[i].rows]=i;
        assert(lookup.size()==A.size());
        for(int t=0;t<32;t++){
            Vec p{};
            array<bool,19> used{};
            for(int &v:p){
                input>>v;
                assert(input && v!=0 && v>=-18 && v<=18 && !used[abs(v)]);
                used[abs(v)]=true;
            }
            auto transform=[&](const Vec& x){
                Vec y{};
                for(int i=0;i<18;i++) y[i]=(p[i]>0?1:-1)*x[abs(p[i])-1];
                return y;
            };
            assert(abs(dot(transform(directions[0]),directions[0]))==4);
            vector<int> induced;
            for(auto& x:lines){
                Vec y=transform(x);
                if(*find_if(y.begin(),y.end(),[](int v){return v!=0;})<0)
                    for(int& v:y) v=-v;
                auto it=find(lines.begin(),lines.end(),y);
                assert(it!=lines.end());
                induced.push_back(it-lines.begin());
            }
            vector<int> action;
            for(auto& q:A){
                Four result=q.rows;
                for(int& z:result) z=induced[z];
                sort(result.begin(),result.end());
                action.push_back(lookup.at(result));
            }
            permutations.push_back(action);
        }
    }
    bool minimal() const{
        for(auto& action:permutations){
            Eight image=I;
            for(int& h:image) h=action[h];
            sort(image.begin(),image.end());
            if(image<I) return false;
        }
        return true;
    }
    int code;
    void examine(){
        ++roots;
        if(code==148){
            if(!minimal()) return;
            if(tests<false>()){
                cerr<<"inconclusive for code 148"<<endl;
                abort();
            }
            return;
        }
        if(roots==1) prepareSecond();
        Options choices;
        for(int i=0;i<8;i++){
            F p=partner[I[i]];
            for(int j=0;j<8;j++) if(j!=i) p=p & outside[I[j]];
            if(!p.size()) return;
            choices[i]=p;
        }
        match(choices,255);
    }
    void choose(F pool,int d){
        if(d==8){examine();return;}
        if(pool.size()<8-d) return;
        for(int i;(i=pool.pop())>=0;){
            I[d]=i;
            choose(pool & edgesA[i],d+1);
        }
    }
    void run(int index){
        code=index;
        readCode();
        build(A,edgesA,directions.front());
        if(code==148) symmetry();
        F all;
        for(int i=0;i<(int)A.size();i++) all.insert(i);
        choose(all,0);
        cout<<index<<" "<<directions.size()<<" "<<A.size()<<" "<<B.size()<<" "
            <<roots<<" "<<assignments<<" "<<singles<<" 0"<<endl;
    }
};

int main(){
    cout<<"code dual4 firstQ secondQ cliques assignments singles pairs_passed"<<endl;
    int index,n=0;
    while(cin>>index){
        auto check=make_unique<Case>();
        check->run(index);
        ++n;
    }
    assert(cin.eof() && n==27);
}
