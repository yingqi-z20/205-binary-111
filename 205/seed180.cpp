// Sparse products with even exponent, modulo 2^180-1. See seed156.md.
// c++ -std=c++17 -O3 seed180.cpp -lgmpxx -lgmp -o seed180
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <gmpxx.h>
#ifdef NDEBUG
#error Leave assertions enabled.
#endif
using U=unsigned long long;
using Z=mpz_class;
static_assert(sizeof(unsigned long)==8 && sizeof(U)==8);
constexpr U T=143738356261500ULL, rows=T/4, mask=(U(1)<<60)-1;
constexpr int H=54;
const Z D=(Z(1)<<180)-1;
Z power(U m) {
    Z z=3;
    mpz_powm_ui(z.get_mpz_t(),z.get_mpz_t(),m,D.get_mpz_t());
    return z*205%D;
}
struct Words {
    U a,b,c;
    Words()=default;
    explicit Words(U m) {
        Z z=power(m);
        a=z.get_ui()&mask;
        z>>=60;b=z.get_ui()&mask;
        z>>=60;c=z.get_ui();
    }
    Z full() const {return ((Z((unsigned long)c)<<120)+(Z((unsigned long)b)<<60)+Z((unsigned long)a))%D;}
    inline void update(){
        // Each limb stays <= mask+9. Carry into the next limb in parallel.
        U x=a*9, y=b*9, z=c*9;
        a=(x&mask)+(z>>60); b=(y&mask)+(x>>60); c=(z&mask)+(y>>60);
    }
};
std::FILE* out;
std::array<U,H+1> hist{};
U sum=0, total=0, rare_count=0;
static inline int weight(U u){return __builtin_popcountll(u);}
__attribute__((noinline)) void report(U a,U b,U c,U e,int low,bool rare) {
    Z z=power(e);
    Words y;
    y.a=a;y.b=b;y.c=c;
    assert(z==y.full() && e>=6 && e%2==0 && low==(e%4==2?5:13));
    z=(z-low+D)%D;
    int score=int(mpz_popcount(z.get_mpz_t()))+weight(low);
    if(rare)++rare_count;
    if(score>H){assert(rare);return;}
    ++hist[score];++total;sum+=e;
    assert(std::fprintf(out,"%llu\n",e)>0);
}
template<int low> inline void test(Words& y,U e) {
    const U a=y.a,b=y.b,c=y.c;
    bool rare=(a|b|c)>mask || a<low;
    if(__builtin_expect(rare || weight(a-low)+weight(b)+weight(c)+weight(low)<=H,0))
        report(a,b,c,e,low,rare);
    y.update();
}
template<int lanes=4> void scan(U first,U last){
    Words y[lanes];
    const U step=(last-first)/lanes;
    for(int j=0;j<lanes;++j)y[j]=Words(4*(first+j*step)+6);
    for(U i=first;i<first+step;++i){
#if defined(__clang__)
#pragma clang loop unroll(full)
#endif
        for(int j=0;j<lanes;++j){
            U m=4*(i+j*step)+6;
            test<5>(y[j],m);test<13>(y[j],m+2);
        }
    }
    for(int j=0;j<lanes;++j)assert(y[j].full()==power(4*(first+(j+1)*step)+6));
    for(U i=first+lanes*step;i<last;++i){
        U m=4*i+6;
        test<5>(y[lanes-1],m);test<13>(y[lanes-1],m+2);
    }
    assert(y[lanes-1].full()==power(4*last+6));
}
int main(int argc,char**argv){
    if(argc<4||argc>5){std::fprintf(stderr,"Usage: seed180 output-file first-block stop-block [blocks=256]\n");return 1;}
    int l=std::atoi(argv[2]),r=std::atoi(argv[3]),parts=argc==5?std::atoi(argv[4]):256;
    assert(0<=l && l<r && r<=parts && parts<=1000000000);
    U first=__uint128_t(rows)*l/parts, last=__uint128_t(rows)*r/parts;
    out=std::fopen(argv[1],"w");assert(out);
    assert(T%4==0 && first<last && last<=rows && power(4)==power(T+4));
    auto start=std::chrono::steady_clock::now();
    U next=first;
    int s=0;
    while(next<last){
        U end=std::min(last,next+(1ULL<<31));
        scan(next,end);
        next=end;
        ++s;
        if(s%32==0||next==last) {
            assert(!std::fflush(out));
            double time=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            std::printf("range=[%llu,%llu) H=%d total=%llu sum=%llu rare=%llu elapsed=%.3f\n",first,next,H,total,sum,rare_count,time);
            std::fflush(stdout);
        }
    }
    assert(!std::fclose(out));
    for(int w=0;w<=H;++w)if(hist[w])std::printf("weight=%d classes=%llu\n",w,hist[w]);
}
