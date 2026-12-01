// Independent rooted completion using residual planes and column deficits.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int n=17, blocks=16;
using Bits=std::array<std::uint64_t,blocks>;
using Row=std::array<int,n>;
using Triple=std::array<int,3>;
using Frame=std::array<int,14>;

Row read_word() {
    std::string text;
    std::cin>>text;
    if (text.size()!=n || text.find_first_not_of("012")!=std::string::npos)
        throw std::runtime_error("invalid input word");
    Row row{};
    for (int j=0;j<n;++j) row[j]=text[j]=='2'?-1:text[j]-'0';
    return row;
}

void emit(std::ostream& out,const Row& row) {
    for (int x:row) out<<(x+3)%3;
    out<<' ';
}

int dot(const Row& a,const Row& b) {
    return std::inner_product(a.begin(),a.end(),b.begin(),0);
}

bool possible(int dot_product) { return dot_product==0 || dot_product==3 || dot_product==-3; }

void set(Bits& a,int i) { a[i/64]|=std::uint64_t(1)<<(i%64); }
void drop(Bits& a,int i) { a[i/64]&=~(std::uint64_t(1)<<(i%64)); }

int take(Bits& a,int width) {
    for (int b=0;b<width;++b) if (a[b]) {
        int i=std::countr_zero(a[b]);
        a[b]&=a[b]-1;
        return 64*b+i;
    }
    return -1;
}

struct Search {
    std::string label;
    Row root;
    std::vector<Row> anchor, based, oriented, residual;
    std::vector<Triple> triples;
    std::vector<Bits> perpendicular, allowable, neighbors, own, cross;
    std::array<Bits,n> present{};
    std::array<unsigned long long,4> counts{};
    std::ostream& output;
    int width;
    bool test_pairs;
    unsigned long long pair_obstructions=0;

    Search(std::string key,int row_count,std::ostream& out,bool pair_method):
        label(std::move(key)),output(out),test_pairs(pair_method) {
        for (int i=0;i<n;++i) anchor.push_back(read_word());
        root=read_word();
        if (dot(root,root)!=3) throw std::runtime_error("wrong root weight");
        for (int i=0;i<row_count;++i) {
            Row row=read_word();
            int value=dot(row,root);
            if (!possible(value) || dot(row,row)!=9) throw std::runtime_error("bad candidate");
            for (const Row& a:anchor) if (!possible(dot(a,row))) throw std::runtime_error("candidate fails anchor");
            if (!value) {
                based.push_back(row);
            } else {
                if (value<0) for (int& x:row) x=-x;
                oriented.push_back(row);
                for (int j=0;j<n;++j) row[j]-=root[j];
                if (dot(row,row)!=6) throw std::runtime_error("residual length");
                residual.push_back(row);
            }
        }
        if (based.size()>64*blocks) throw std::runtime_error("bit capacity");
        width=(based.size()+63)/64;
        perpendicular.resize(based.size());
        allowable.resize(based.size());
        for (int i=0;i<int(based.size());++i) {
            for (int j=0;j<n;++j) if (based[i][j]) set(present[j],i);
            for (int j=0;j<i;++j) {
                int z=dot(based[i],based[j]);
                if (z==0) { set(perpendicular[i],j); set(perpendicular[j],i); }
                if (possible(z)) { set(allowable[i],j); set(allowable[j],i); }
            }
        }
        find_triples();
    }

    int count(const Bits& b) const {
        int result=0;
        for (int i=0;i<width;++i) result+=std::popcount(b[i]);
        return result;
    }

    Bits intersect(Bits a,const Bits& b) const {
        for (int i=0;i<width;++i) a[i]&=b[i];
        return a;
    }

    void find_triples() {
        std::map<Row,int> lookup;
        for (int i=0;i<int(residual.size());++i)
            if (!lookup.emplace(residual[i],i).second) throw std::runtime_error("duplicate line");
        for (int i=0;i<int(residual.size());++i) for (int j=i+1;j<int(residual.size());++j) {
            if (dot(residual[i],residual[j])!=-3) continue;
            Row last{};
            for (int k=0;k<n;++k) last[k]=-residual[i][k]-residual[j][k];
            if (auto found=lookup.find(last); found!=lookup.end() && found->second>j)
                triples.push_back({i,j,found->second});
        }
        if (triples.size()>64*blocks) throw std::runtime_error("triple capacity");
        neighbors.resize(triples.size());
        own.resize(triples.size());
        cross.resize(triples.size());
        for (int t=0;t<int(triples.size());++t) {
            for (int u=0;u<t;++u) {
                bool good=true;
                for (int i:triples[t]) for (int j:triples[u]) good &= dot(residual[i],residual[j])==0;
                if (good) { set(neighbors[t],u); set(neighbors[u],t); }
            }
            for (int i=0;i<int(based.size());++i) {
                bool orth=true,allowed=true;
                for (int j:triples[t]) {
                    int z=dot(based[i],residual[j]);
                    orth &= z==0;
                    allowed &= possible(z);
                }
                if (orth) set(own[t],i);
                if (allowed) set(cross[t],i);
            }
        }
    }

    std::array<int,n> deficits(int triple) const {
        std::array<int,n> requirement{};
        requirement.fill(9);
        for (int u:triples[triple])
            for (int j=0;j<n;++j) requirement[j]-=oriented[u][j]!=0;
        return requirement;
    }

    // Return true when a visitor asks to stop after a found clique.
    bool frames(Bits pool,int depth,const std::array<int,n>& deficit,Frame& frame,
                const std::function<bool(const Frame&)>& visit) const {
        if (depth==14) {
            if (std::any_of(deficit.begin(),deficit.end(),[](int d){return d!=0;}))
                throw std::runtime_error("column deficit on square orthogonal completion");
            return visit(frame);
        }
        const int needed=14-depth;
        for (int j=0;j<n;++j) if (!deficit[j]) {
            for (int b=0;b<width;++b) pool[b]&=~present[j][b];
        }
        if (count(pool)<needed) return false;
        for (int j=0;j<n;++j) {
            int avail=count(intersect(pool,present[j]));
            if (avail<deficit[j] || count(pool)-avail<needed-deficit[j]) return false;
        }
        std::vector<int> order, bound;
        Bits remaining=pool;
        for (int color=1;count(remaining);++color) {
            Bits unused=remaining;
            for (int u;(u=take(unused,width))>=0;) {
                drop(remaining,u);
                order.push_back(u);
                bound.push_back(color);
                for (int b=0;b<width;++b) unused[b]&=~perpendicular[u][b];
            }
        }
        for (int i=int(order.size())-1;i>=0;--i) {
            if (bound[i]<needed) break;
            int u=order[i];
            drop(pool,u);
            auto next_deficit=deficit;
            for (int j=0;j<n;++j) next_deficit[j]-=based[u][j]!=0;
            frame[depth]=u;
            if (frames(intersect(pool,perpendicular[u]),depth+1,next_deficit,frame,visit)) return true;
        }
        return false;
    }

    void full_families(const std::array<int,4>& quad,const std::array<Bits,4>& pool,
                       std::array<Frame,4>& selected,int completed) {
        if (completed==15) {
            ++counts[3];
            output<<label<<' ';
            for (const Row& row:anchor) emit(output,row);
            for (int i=0;i<4;++i) {
                for (int t:triples[quad[i]]) emit(output,oriented[t]);
                for (int row:selected[i]) emit(output,based[row]);
            }
            output<<'\n';
            return;
        }
        int index=-1,minimum=int(based.size())+1;
        for (int i=0;i<4;++i) if (!(completed&(1<<i))) {
            int available=count(pool[i]);
            if (available<14) return;
            if (available<minimum) { minimum=available; index=i; }
        }
        auto visit=[&](const Frame& frame) {
            auto next=pool;
            for (int i=0;i<4;++i) if (i!=index && !(completed&(1<<i)))
                for (int row:frame) next[i]=intersect(next[i],allowable[row]);
            full_families(quad,next,selected,completed|(1<<index));
            return false;
        };
        frames(pool[index],0,deficits(quad[index]),selected[index],visit);
    }

    bool permits_pair(int left,int right,Bits pool_left,Bits pool_right) const {
        if (count(pool_left)>count(pool_right)) {
            std::swap(left,right);
            std::swap(pool_left,pool_right);
        }
        Frame first{},second{};
        auto visit=[&](const Frame& a) {
            auto available=pool_right;
            for (int u:a) available=intersect(available,allowable[u]);
            return frames(available,0,deficits(right),second,[](const Frame&){return true;});
        };
        return frames(pool_left,0,deficits(left),first,visit);
    }

    void handle_quad(const std::array<int,4>& quad) {
        ++counts[0];
        std::array<Bits,4> pools{};
        for (int i=0;i<4;++i) {
            pools[i]=own[quad[i]];
            for (int j=0;j<4;++j) if (i!=j) pools[i]=intersect(pools[i],cross[quad[j]]);
            if (count(pools[i])<14) return;
        }
        ++counts[1];
        std::array<Frame,4> chosen{};
        for (int i=0;i<4;++i)
            if (!frames(pools[i],0,deficits(quad[i]),chosen[i],[](const Frame&){return true;})) return;
        ++counts[2];
        if (test_pairs) {
            for (int i=0;i<4;++i) for (int j=0;j<i;++j)
                if (!permits_pair(quad[i],quad[j],pools[i],pools[j])) {
                    ++pair_obstructions;
                    return;
                }
        }
        full_families(quad,pools,chosen,0);
    }

    void run() {
        int triple_width=(triples.size()+63)/64;
        Bits pool{};
        for (int i=0;i<int(triples.size());++i) set(pool,i);
        std::array<int,4> quad{};
        auto visit=[&](const auto& recurse,Bits left,int depth)->void {
            if (depth==4) { handle_quad(quad); return; }
            for (int u;(u=take(left,triple_width))>=0;) {
                Bits next{};
                for (int b=0;b<triple_width;++b) next[b]=left[b]&neighbors[u][b];
                quad[depth]=u;
                recurse(recurse,next,depth+1);
            }
        };
        visit(visit,pool,0);
        std::cout<<label<<' '<<triples.size();
        for (auto c:counts) std::cout<<' '<<c;
        if (test_pairs) std::cout<<' '<<pair_obstructions;
        std::cout<<std::endl;
    }
};

int main(int argc,char** argv) {
    if (argc!=2 && (argc!=3 || std::string(argv[2])!="--pairs"))
        throw std::runtime_error("usage: rooted_completion output.txt [--pairs]");
    std::ofstream output(argv[1]);
    if (!output) throw std::runtime_error("cannot open output");
    std::string label;
    int candidates;
    while (std::cin>>label>>candidates) Search(label,candidates,output,argc==3).run();
}
