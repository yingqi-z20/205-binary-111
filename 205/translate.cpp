// Restrict translations to [0,1/(B-1)). Grid denominator Q=(B-1)*2^p.
// Low levels use 62 fractional bits. Deep levels use GMP throughout.
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <gmpxx.h>
#include <type_traits>
#include "power2.hpp"
#include "orbit.hpp"
constexpr int layers=105, deep=44, precision=192;
static int B,offset,extra,limit,cache_bits;
static Stats stats[layers];
static wide rec;
using Big=mpz_class;
static const Big scale=Big(1)<<precision;
static Big from(wide x) {
    Big b=static_cast<unsigned long>(x>>64);
    b<<=64; b+=static_cast<unsigned long>(x);
    return b;
}
// Use one byte at a time for exponentiation at higher precision.
static Big factors[precision/8][256];
static void high_tables() {
    Big x=2*scale;
    for(auto& w:factors) {
        w[0]=scale;
        for(int j=128;j;j>>=1) {
            x=sqrt(x*scale);
            for(int l=0;l<256;l+=j*2)w[l+j]=(w[l]*x)>>precision;
        }
    }
}
static Big high_power(wide a,int n) {
    Big t=(from(a)<<(precision-n))/(B-1);
    Big x=scale;
    for(int i=0;i<precision/8;++i,t>>=8) {
        unsigned v=mpz_get_ui(t.get_mpz_t())&255;
        if(v)x=(x*factors[precision/8-1-i][v])>>precision;
    }
    return x;
}
static bool high_check(wide r,int p,int ell) {
    int n=p+offset;
    const wide t=wide(1)<<offset, q=wide(B-1)<<n;
    if(!r||r+t>=q)return true;
    Big lo=high_power(r-1,n)>>(precision+1-ell);
    Big hi=(high_power(r+t,n)+4096)>>(precision+1-ell);
    while(lo<=hi) {
        Big z=lo&(lo>>1)&(lo>>2);
        if(z==0)return true;
        int b=mpz_sizeinbase(z.get_mpz_t(),2)+2;
        lo=((lo>>b)+1)<<b;
    }
    return false;
}
static bool low_check(u64 r,int p,int ell) {
    int n=p+offset;
    const u64 t=u64(1)<<offset,q=u64(B-1)<<n;
    if(!r||r+t>=q||ell<3)return true;
    u64 l=lower64(u64((rec*(r-1))>>n));
    u64 h=lower64(u64((rec*(r+t))>>n))+1024;
    return any_word(l>>(bits+1-ell),h>>(bits+1-ell));
}
// Record cache only for the layers selected by the caller.
static std::vector<u64> good[deep];
static void init() {
    rec=(wide(1)<<64)/(B-1);
    tables();
    high_tables();
    for(int p=0;p<deep;++p) {
        u64 q=u64(B-1)<<(p+offset);
        if(q>(u64(1)<<cache_bits))break;
        auto& t=good[p];
        t.resize((q+63)/64);
        for(u64 i=0;i<q;++i)if(low_check(i,p,p+extra))
            t[i>>6]|=u64(1)<<(i&63);
    }
}

template<class T> struct Levels {
    OrbitGraph<T> graph[layers];
    template<class Prev>
    bool run(int p,T a,const std::vector<Prev>& parent) {
        auto& g=graph[p];
        g.g.clear();
        const T q=T(B-1)<<p;
        const T *cached=nullptr;
        if constexpr (std::is_same_v<T,u64>)cached=good[p].empty()?nullptr:good[p].data();
        auto insert=[&](T x) {
            T shifted=x<<offset;
            T r=shifted-a+(shifted<a?(q<<offset):0);
            if constexpr (std::is_same_v<T,u64>) {
                if(cached ? (cached[r>>6]>>(r&63))&1 : low_check(r,p,p+extra))
                    g.g.push_back({x});
            } else if(high_check(r,p,p+extra))g.g.push_back({x});
        };
        if(p==0) {
            for(T x=0;x<q;++x)insert(x);
        } else {
            for(T x:parent){insert(2*x);insert(2*x+1);}
        }
        Stats& st=stats[p];
        ++st.calls;
        st.nodes+=g.g.size();
        st.peak=std::max<u64>(st.peak,g.g.size());
        if(g.g.empty())return true;
        g.edges(B,q);g.components(st);
        for(const auto& w:g.branch) {
            if(p==limit) {
                std::fprintf(stderr,"unresolved: p=%d a=%s size=%zu\n",p,from(a).get_str().c_str(),w.size());
                return false;
            }
            for(T i:{T(0),T(1)}) {
                if constexpr (std::is_same_v<T,u64>) {
                    if(p+1==deep) {
                        static Levels<wide> longer;
                        if(!longer.run(p+1,2*a+i,w))return false;
                        continue;
                    }
                }
                if(!run(p+1,2*a+i,w))return false;
            }
        }
        return true;
    }
};
static Levels<u64> shorter;
int main(int argc,char** argv) {
    static_assert(sizeof(unsigned long)==8,"64-bit unsigned long required");
    if(argc<2 || argc>8) {
        std::fprintf(stderr,"Usage: translate B [offset=2] [extra=7] [limit=86] [cache_bits=0] [start=0] [stop=2^offset]\n");
        return 2;
    }
    B=std::atoi(argv[1]);offset=argc>2?std::atoi(argv[2]):2;
    extra=argc>3?std::atoi(argv[3]):7;
    limit=argc>4?std::atoi(argv[4]):86;
    cache_bits=argc>5?std::atoi(argv[5]):0;
    if(B<2||B>64||offset<0||offset>8||extra<1||extra>12||
       limit<1||limit>=layers||cache_bits<0||cache_bits>30)return 2;
    int start=argc>6?std::atoi(argv[6]):0,stop=argc>7?std::atoi(argv[7]):1<<offset;
    if(start<0||start>=stop||stop>(1<<offset))return 2;
    std::printf("B=%d offset=%d extra=%d limit=%d start=%d stop=%d\n",B,offset,extra,limit,start,stop);
    std::fflush(stdout);
    init();
    for(int j=start;j<stop;++j)
        if(!shorter.run(0,j,std::vector<u64>{}))return 1;
    for(int p=0;p<=limit && stats[p].calls;++p) {
        auto t=stats[p];
        std::printf("p=%d tests=%llu nodes=%llu kept=%llu branching=%llu peak=%llu period=%llu\n",p,
            (unsigned long long)t.calls,(unsigned long long)t.nodes,(unsigned long long)t.kept,
            (unsigned long long)t.graphs,(unsigned long long)t.peak,(unsigned long long)t.period);
    }
    std::puts("no branching component remains");
}
