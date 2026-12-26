// For every translate of a logarithmic missing-word set, certify that every
// infinite orbit of t -> B*t mod 1 lying in it starts at a rational point.
// Uses only integers. No GMP is needed.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <utility>
#include <vector>
#include "orbit.hpp"
#include "power2.hpp"
using Words = std::vector<u64>;
static u64 lower(u64 t,int p) {
    if(t==(u64(1)<<p))return 2*unit;
    return lower64(t<<(64-p));
}
static int B,extra,offset,limit;
static bool possible(int p,u64 x,u64 a) {
    const int n=p+offset, ell=p+extra;
    const u64 q=u64(1)<<n, u=u64(1)<<offset;
    u64 r=((x<<offset)-a)&(q-1);
    if(!r || r+u>=q) return true; // wrap or boundary, retain conservatively
    if(ell<3)return true;
    const u64 lo=lower(r-1,n)>>(bits+1-ell);
    const u64 hi=(lower(r+u,n)+1024)>>(bits+1-ell);
    return any_word(lo,hi);
}
using Solver=OrbitGraph<u64,true>;
static Stats stats[cap+1];
static Solver solvers[cap+1];
static bool run(int p,u64 a,const Words& prev) {
    Solver& s=solvers[p];
    s.g.clear();
    for(u64 b:prev)for(u64 x:{b*2,b*2+1})
        if(possible(p,x,a))s.g.push_back({x});
    auto& st=stats[p];
    ++st.calls;
    st.nodes+=s.g.size();
    st.peak=std::max<u64>(st.peak,s.g.size());
    if(s.g.empty())return true;
    s.edges(B,u64(1)<<p);s.components(st);
    for(auto& w:s.branch) {
        if(p==limit) {
            std::fprintf(stderr,"unresolved: p=%d a=%llu size=%zu\n",p,(unsigned long long)a,w.size());
            return false;
        }
        for(int i=0;i<2;++i)if(!run(p+1,2*a+i,w))return false;
    }
    return true;
}
int main(int argc,char** argv) {
    if(argc<2 || argc>7) {
        std::fprintf(stderr,"Usage: affine B [extra=3] [offset=1] [limit=46] [start=0] [stop=2^(offset+1)]\n");
        return 2;
    }
    B=std::atoi(argv[1]); extra=argc>2?std::atoi(argv[2]):3;
    offset=argc>3?std::atoi(argv[3]):1;
    limit=argc>4?std::atoi(argv[4]):46;
    if(B<2 || B>128 || extra<1 || extra>8 || offset<0 || offset>10 ||
       limit<4 || limit+offset>61 || limit+extra>60)return 2;
    int start=argc>5?std::atoi(argv[5]):0,stop=argc>6?std::atoi(argv[6]):2<<offset;
    if(start<0 || start>=stop || stop>(2<<offset))return 2;
    tables();
    std::printf("B=%d extra=%d offset=%d limit=%d start=%d stop=%d\n",B,extra,offset,limit,start,stop);
    std::fflush(stdout);
    for(int j=start;j<stop;++j)if(!run(1,j,{0}))return 1;
    for(int p=1;p<=limit && stats[p].calls;++p) {
        auto t=stats[p];
        std::printf("p=%d tests=%llu nodes=%llu kept=%llu branching=%llu peak=%llu period=%llu\n",p,
            (unsigned long long)t.calls,(unsigned long long)t.nodes,(unsigned long long)t.kept,
            (unsigned long long)t.graphs,(unsigned long long)t.peak,(unsigned long long)t.period);
    }
    std::puts("no branching component remains");
}
