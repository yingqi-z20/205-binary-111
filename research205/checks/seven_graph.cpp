// Exact graph certificate for y,81 y,...,81^6 y all avoiding 111.
// Compile with clang++/g++ -O3 -std=c++17.  No files read or written.
// Only small integer operations on states and a positive-vector test.
// No exponents in the question are enumerated.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <vector>

namespace {
using State = std::uint64_t;
using Index = std::uint32_t;
constexpr State Q = 282429536481ULL;
static_assert(Q == 81ULL*81*81*81*81*81);
constexpr unsigned width = 25;
constexpr Index mask = (1u<<width)-1;
void check(bool value, const char *message) {
    if (!value) {
        std::fprintf(stderr, "Check failed: %s\n", message);
        std::exit(1);
    }
}
unsigned forbidden(State c) {
    unsigned excluded = 0;
    for(unsigned j=0;j<7;++j) {
        const unsigned last = c&7;
        if(last==7) excluded |= 1; // 0 yields 111
        if(last==3) excluded |= 2; // 1 yields 111
        c /= 81;
    }
    return excluded;
}
State step(State c, unsigned a) {
    return (c>>1) + 2*Q*a;
}
// Identifiers start at one. Zero denotes no edge.
struct IndexSet {
    std::vector<Index> table;
    std::vector<State> values;
    IndexSet():table(1u<<width,0),values(1,0) {
        values.reserve(18000001);
    }
    Index slot(State v) const {
        // Unsigned wraparound is used only for hashing. Collisions
        // are resolved with comparisons of the full states.
        Index i=(v*11995408973635179863ULL)>>(64-width);
        while(table[i] && values[table[i]]!=v) i = (i+1)&mask;
        return i;
    }
    Index find(State v) const { return table[slot(v)]; }
    void insert(State v) {
        Index i=slot(v);
        if(!table[i]) {
            check(values.size()<=18000000 && v<4*Q, "state bound");
            table[i]=static_cast<Index>(values.size());
            values.push_back(v);
        }
    }
};
struct Edges { Index to[2]; };
std::vector<Edges> graph() {
    IndexSet h;
    h.insert(0);
    for(Index i=1;i<h.values.size();++i) {
        const State c=h.values[i];
        const unsigned ban=forbidden(c);
        for(unsigned a=0;a<2;++a) if(!(ban&(1u<<a))) h.insert(step(c,a));
    }
    check(h.values.size()==17296569+1, "reachable count");
    std::printf("Reachable: %zu\n",h.values.size()-1);
    // In the reachable subgraph, find states that can return to 0.
    std::vector<Index> core(h.values.size(),0);
    std::vector<Index> work;
    work.reserve(11000000);
    work.push_back(1);
    core[1]=1;
    for(Index i=0;i<work.size();++i) {
        const State c=h.values[work[i]];
        const unsigned a=(c>=2*Q);
        const State p=2*(c%(2*Q));
        for(State v=p;v<p+2;++v) {
            const Index j=h.find(v);
            if(!j || core[j] || (forbidden(v)&(1u<<a))) continue;
            check(step(v,a)==c, "predecessor");
            work.push_back(j);
            core[j]=static_cast<Index>(work.size());
        }
    }
    check(work.size()==10521994, "core count");
    std::printf("Can return to zero: %zu\n",work.size());
    std::fflush(stdout);
    std::vector<Edges> g(work.size()+1,Edges{{0,0}});
    for(Index i:work) {
        const State c=h.values[i];
        const unsigned ban=forbidden(c);
        auto &u=g[core[i]];
        for(unsigned a=0;a<2;++a) if(!(ban&(1u<<a))) {
            const Index j=h.find(step(c,a));
            check(j!=0,"closure");
            u.to[a]=core[j];
        }
        check(u.to[0] || u.to[1], "no empty row");
    }
    return g;
}
}

int main() {
    const auto g=graph();
    const Index m=static_cast<Index>(g.size());
    std::vector<State> v(m,1),w(m,0);
    v[0]=0;
    // Generate a test vector. The final comparison uses only this
    // integer vector, independently of how it has been generated.
    State peak=1;
    for(int i=0;i<325;++i) {
        check(peak<(State(1)<<63),"unsigned addition");
        State now=0;
        for(Index j=1;j<m;++j) {
            w[j]=v[g[j].to[0]]+v[g[j].to[1]];
            now=std::max(now,w[j]);
        }
        peak=now;
        v.swap(w);
        if(peak>=(State(1)<<61)) {
            for(auto &a:v) a=(a>>1)+(a&1);
            peak=(peak>>1)+(peak&1);
        }
    }
    const std::uint64_t den=100000000, low=115401887, high=115401901;
    check(peak<(State(1)<<63) && v[0]==0,"final range");
    for(Index i=1;i<m;++i) {
        const State y=v[g[i].to[0]]+v[g[i].to[1]];
        const __uint128_t x=v[i],z=__uint128_t(den)*y;
        check(x>0 && low*x<z && z<high*x, "strict Perron bounds");
    }
    std::puts("Certified: 1.15401887 < spectral radius < 1.15401901");
}

