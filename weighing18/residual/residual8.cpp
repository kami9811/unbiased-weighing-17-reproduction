// Independent replay of the five nonempty eight-quartet cases, W(18,9).
// C++17, Clang or GCC. Read the original 18.magma file on standard input.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error This verification requires assertions.
#endif
using namespace std;
using Row = array<int, 18>;
using Quartet = array<int, 4>;
using Frame = vector<int>;
using Eight = array<int, 8>;

int dot(const Row &x, const Row &y) {
    return inner_product(x.begin(), x.end(), y.begin(), 0);
}

vector<Row> lines, directions;
int gram[700][700];

void make_lines(const vector<Row> &g) {
    assert(g.size() == 8);
    for (auto &x : g) for (auto &y : g) assert(dot(x,y)%3 == 0);
    lines.clear();
    for (int m=1; m<6561; ++m) {
        Row r{};
        int t=m;
        for (auto &x : g) {
            for (int j=0; j<18; ++j) r[j] += (t%3)*x[j];
            t/=3;
        }
        for (int &a : r) a=(a+1)%3-1;
        auto it=find_if(r.begin(),r.end(),[](int a){return a!=0;});
        assert(it!=r.end());
        if (*it==1 && dot(r,r)==9) lines.push_back(r);
    }
    assert(lines.size()==642 && set<Row>(lines.begin(),lines.end()).size()==642);
    for (size_t i=0; i<lines.size(); ++i) for (size_t j=0; j<lines.size(); ++j)
        gram[i][j]=abs(dot(lines[i],lines[j]));
    // Enumerate all projective words of weight four, in support order.
    directions.clear();
    for (int i=0; i<18; ++i) for (int j=i+1; j<18; ++j)
    for (int k=j+1; k<18; ++k) for (int l=k+1; l<18; ++l)
    for (int s=0; s<8; ++s) {
        Row a{};
        a[i]=1; a[j]=1-2*((s>>2)&1); a[k]=1-2*((s>>1)&1); a[l]=1-2*(s&1);
        if (all_of(g.begin(), g.end(), [&](auto &x){return dot(a,x)%3==0;}))
            directions.push_back(a);
    }
    assert(directions.size()==2);
}

// Four orthogonal lines nonorthogonal to a exhaust the squared projection
// of a. There is exactly one missing coordinate per line on its support.
vector<Quartet> make_quartets(const Row &a) {
    array<Frame,4> groups;
    for (size_t r=0; r<lines.size(); ++r) {
        if (!dot(lines[r],a)) continue;
        assert(abs(dot(lines[r],a))==3);
        int h=0;
        for (int j=0; j<18; ++j) if (a[j]) {
            if (!lines[r][j]) groups[h].push_back(r);
            ++h;
        }
    }
    vector<Quartet> out;
    for (int i : groups[0]) for (int j : groups[1]) if (!gram[i][j])
    for (int k : groups[2]) if (!gram[i][k] && !gram[j][k])
    for (int l : groups[3]) if (!gram[i][l] && !gram[j][l] && !gram[k][l])
        out.push_back({i,j,k,l});
    for (const auto &q : out) {
        Row sum{};
        for (int i : q) {
            int sign=dot(lines[i],a)/3;
            for (int j=0; j<18; ++j) sum[j]+=sign*lines[i][j];
        }
        for (int j=0; j<18; ++j) assert(sum[j]==3*a[j]);
    }
    return out;
}

// 1024 bits suffice for all quartets in one direction and for all row indices.
using Word = unsigned long long;
struct Mask {
    array<Word,16> w{};
    void add(int v) { w.at(v/64) |= 1ULL<<(v%64); }
    bool has(int v) const { return (w.at(v/64)>>(v%64))&1; }
    void unite(const Mask &b) {
        for (int i=0; i<16; ++i) w[i]|=b.w[i];
    }
    void restrict_to(const Mask &b) {
        for (int i=0; i<16; ++i) w[i]&=b.w[i];
    }
    void remove(const Mask &b) {
        for (int i=0; i<16; ++i) w[i]&=~b.w[i];
    }
    int size() const {
        int n=0;
        for (Word x : w) n+=__builtin_popcountll(x);
        return n;
    }
    int extract() {
        for (int i=0; i<16; ++i) if (w[i]) {
            int v=64*i+__builtin_ctzll(w[i]);
            w[i]&=w[i]-1;
            return v;
        }
        return -1;
    }
    Frame list() const {
        Frame a;
        Mask temp=*this;
        for (int i=temp.extract(); i>=0; i=temp.extract()) a.push_back(i);
        return a;
    }
    bool operator<(const Mask &b) const { return w<b.w; }
};
struct Data {
    vector<Quartet> q;
    vector<Mask> own, cross, adjacent;
    explicit Data(const Row &a) : q(make_quartets(a)), own(q.size()), cross(q.size()), adjacent(q.size()) {
        assert(q.size()<=1024);
        for (size_t i=0; i<q.size(); ++i) {
            for (size_t r=0; r<lines.size(); ++r) {
                int m=0;
                for (int v : q[i]) m=max(m,gram[r][v]);
                if (m<=3) cross[i].add(r);
                if (m==0) own[i].add(r);
            }
            for (size_t j=0; j<q.size(); ++j)
                if (all_of(q[j].begin(),q[j].end(),[&](int v){return cross[i].has(v);}))
                    adjacent[i].add(j);
        }
    }
};
const Data *A, *B;
vector<Mask> same, other;
int overlap[1024][1024];

// same[h] allows equality of lines or orthogonality at the same slot.
// other[h] enforces the cross condition for all distinct slots.
void prepare_pairs() {
    same.resize(A->q.size());
    other.resize(A->q.size());
    for (size_t h=0; h<A->q.size(); ++h) {
        const auto &q=A->q[h];
        for (size_t j=0; j<B->q.size(); ++j) {
            bool fits=true;
            for (int x : q) for (int y : B->q[j]) {
                if (x==y) ++overlap[h][j];
                else if (gram[x][y]) fits=false;
            }
            if (fits) same[h].add(j);
            if (all_of(q.begin(),q.end(),[&](int x){return B->cross[j].has(x);}))
                other[h].add(j);
        }
    }
}

long long eights=0, tuples=0, singles=0, survivors=0;
bool need_pairs;
size_t max_list=0;
array<long long,29> bad_pairs{};
long long completions=0, incompatible=0;

// Within a slot, every required completion is an orthogonal basis of
// the orthogonal complement of the fixed rows. For any live candidate
// p, some selected row must therefore have nonzero product with p.
// Branch on the first such row, taking p with the fewest possibilities.
Mask conflict[700], forbidden[700];
using Options = vector<Frame>;
map<pair<Mask,int>, Options> memo;

bool visit(Mask active,int need,Frame &chosen,Options &out) {
    if (!need) {
        out.push_back(chosen);
        return !need_pairs;  // Only code 134 requires the full lists.
    }
    if (active.size()<need) return false;
    int best=1025;
    Mask hits, temp=active;
    for (int p=temp.extract(); p>=0; p=temp.extract()) {
        Mask h=active;
        h.restrict_to(conflict[p]);
        int count=h.size();
        if (count<best) {
            best=count;
            hits=h;
            if (best==1) break;
        }
    }
    for (int i=hits.extract(); i>=0; i=hits.extract()) {
        chosen.push_back(i);
        Mask next=active;
        next.remove(conflict[i]);
        if (visit(next,need-1,chosen,out)) return true;
        chosen.pop_back();
        active.w[i/64] &= ~(1ULL<<(i%64));
    }
    return false;
}

const Options &solve(const Mask &pool,int need) {
    auto result=memo.try_emplace(make_pair(pool,need));
    Options &out=result.first->second;
    if (result.second) {
        Frame chosen;
        visit(pool,need,chosen,out);
        set<Frame> seen;
        for (auto &solution : out) {
            assert(int(solution.size())==need);
            sort(solution.begin(),solution.end());
            assert(seen.insert(solution).second);
            for (int i=0; i<need; ++i) {
                assert(pool.has(solution[i]));
                for (int j=0; j<i; ++j) assert(!gram[solution[i]][solution[j]]);
            }
        }
    }
    return out;
}

// Precompute which lines are forbidden by a left completion, then
// compare with the entire right list until a compatible mate is found.
bool can_pair(const Options &left,const Options &right) {
    for (auto &u : left) {
        Mask barred;
        for (int i : u) barred.unite(forbidden[i]);
        for (auto &v : right)
            if (none_of(v.begin(),v.end(),[&](int j){return barred.has(j);})) return true;
    }
    return false;
}

void check_slots(const Eight &a,const Eight &b) {
    if (B) ++tuples;
    // Orthogonality to a slot's own quartets implies cross-compatibility
    // with those quartets as well, so one common filter suffices.
    Mask common=A->cross[a[0]];
    for (int i=0; i<8; ++i) {
        common.restrict_to(A->cross[a[i]]);
        if (B) common.restrict_to(B->cross[b[i]]);
    }
    array<const Options*,8> choices;
    for (int i=0; i<8; ++i) {
        Mask m=common;
        m.restrict_to(A->own[a[i]]);
        if (B) m.restrict_to(B->own[b[i]]);
        int need=B ? 10+overlap[a[i]][b[i]] : 14;
        choices[i]=&solve(m,need);
        if (choices[i]->empty()) return;
    }
    ++singles;
    if (!need_pairs) {
        ++survivors;
        return;
    }
    for (auto c : choices) {
        max_list=max(max_list,c->size());
        completions+=c->size();
    }
    int bad=0;
    for (int i=0; i<8; ++i) for (int j=0; j<i; ++j)
        if (!can_pair(*choices[i],*choices[j])) {
            ++incompatible;
            ++bad;
        }
    ++bad_pairs[bad];
    if (!bad) ++survivors;
}

void assign(const Eight &a,Eight &b,const Eight &order,const array<Frame,8> &opts,int d) {
    if (d==8) return check_slots(a,b);
    int i=order[d];
    for (int j : opts[i]) {
        bool legal=true;
        for (int k=0; k<d; ++k)
            if (!B->adjacent[j].has(b[order[k]])) { legal=false; break; }
        if (legal) {
            b[i]=j;
            assign(a,b,order,opts,d+1);
        }
    }
}
void handle(const Eight &a) {
    ++eights;
    Eight b{}, order{};
    if (!B) return check_slots(a,b);
    array<Frame,8> opts;
    for (int i=0; i<8; ++i) {
        Mask m=same[a[i]];
        for (int j=0; j<8; ++j) if (i!=j) m.restrict_to(other[a[j]]);
        opts[i]=m.list();
        if (opts[i].empty()) return;
        order[i]=i;
    }
    stable_sort(order.begin(),order.end(),[&](int i,int j){return opts[i].size()<opts[j].size();});
    assign(a,b,order,opts,0);
}

// Increasing subsets of the first graph. No coloring or symmetry pruning.
void enumerate(Eight &a,int d,const Frame &v) {
    for (int i=0; i+8-d<=(int)v.size(); ++i) {
        a[d]=v[i];
        if (d==7) handle(a);
        else {
            Frame w;
            for (size_t j=i+1; j<v.size(); ++j)
                if (A->adjacent[v[i]].has(v[j])) w.push_back(v[j]);
            if (w.size()>=size_t(7-d)) enumerate(a,d+1,w);
        }
    }
}

void verify(int id,const vector<Row> &g) {
    make_lines(g);
    Data first(directions[0]), second(directions[1]);
    A=&first;
    B=id==148 ? nullptr : &second;
    need_pairs=id==134;
    if (B) prepare_pairs();
    Frame all(A->q.size());
    iota(all.begin(),all.end(),0);
    cout<<"code="<<id<<" first="<<all.size();
    if (B) cout<<" second="<<B->q.size();
    cout<<endl;
    eights=tuples=singles=survivors=completions=incompatible=0;
    max_list=0;
    bad_pairs.fill(0);
    memo.clear();
    for (size_t i=0; i<lines.size(); ++i) {
        conflict[i]=Mask{};
        for (size_t j=0; j<lines.size(); ++j) {
            if (gram[i][j]) conflict[i].add(j);
            if (gram[i][j]>3) forbidden[i].add(j);
        }
    }
    Eight a{};
    enumerate(a,0,all);
    cout<<"eight="<<eights<<" tuples="<<tuples<<" singles="<<singles<<" survivors="<<survivors<<endl;
    cout<<"distinct_subproblems="<<memo.size()<<endl;
    if (need_pairs) {
        cout<<"completions="<<completions<<" max_list="<<max_list
            <<" incompatible="<<incompatible<<endl;
        cout<<"incompatible_pairs_histogram=";
        for (int k=0; k<=28; ++k) if (bad_pairs[k]) cout<<' '<<k<<':'<<bad_pairs[k];
        cout<<endl;
    }
    assert(!survivors);
    if (id==134) assert(eights==3434400);
    if (id==138) assert(eights==13824 && tuples==6400);
    if (id==148) assert(eights==4262400);
    if (id==151) assert(eights==20736);
    if (id==156) assert(eights==12288 && tuples==0);
}
int main(int argc,char **argv) {
    assert(argc==2);
    int selected=stoi(argv[1]);
    assert(selected==134 || selected==138 || selected==148 || selected==151 || selected==156);
    string line;
    int id=0,checked=0;
    vector<Row> g;
    while (getline(cin,line)) {
        if (line.find("LinearCode<")!=string::npos) { ++id; g.clear(); }
        if (id!=selected) continue;
        auto pos=line.find("[ GF(3) |");
        if (pos==string::npos) continue;
        Row r{};
        size_t n=0;
        for (char c : line.substr(pos+9)) if (c>='0' && c<='2') r.at(n++)=c-'0';
        assert(n==18 && g.size()<8);
        g.push_back(r);
        if (g.size()==8) { verify(id,g); ++checked; }
    }
    assert(id==160 && checked==1);
}
