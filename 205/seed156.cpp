// Enumerate candidate exponent classes modulo T_156. See seed156.md.
// c++ -std=c++17 -O3 seed156.cpp -lgmpxx -lgmp -o seed156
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
using U=std::uint64_t;
using Z=mpz_class;
static_assert(sizeof(unsigned long)==8);
constexpr U T=2157778612080ULL, rows=T/16, mask=(U(1)<<52)-1;
const Z D=(Z(1)<<156)-1;
Z power(U m) {
    Z z;
    z=3;
    mpz_powm_ui(z.get_mpz_t(),z.get_mpz_t(),m,D.get_mpz_t());
    return z*205%D;
}
struct Words {
    U a,b,c;
    explicit Words(U m) {
        Z z=power(m);
        a=z.get_ui()&mask;
        z>>=52;b=z.get_ui()&mask;
        z>>=52;c=z.get_ui();
    }
    Z full() const {return ((Z((unsigned long)c)<<104)+(Z((unsigned long)b)<<52)+Z((unsigned long)a))%D;}
    template<U multiplier> inline void update(){
        // Each limb stays <= mask+81. Carry into the next limb in parallel.
        U x=a*multiplier, y=b*multiplier, z=c*multiplier;
        a=(x&mask)+(z>>52); b=(y&mask)+(x>>52); c=(z&mask)+(y>>52);
    }
};
int limit;
std::FILE* out;
std::array<U,80> hist{};
U sum=0, total=0;
static inline int weight(U u){return __builtin_popcountll(u);}
__attribute__((noinline)) void report(const Words& y,U e,int low,int score) {
    Z z=power(e);
    Z residue, d=64;
    mpz_powm_ui(residue.get_mpz_t(),Z(3).get_mpz_t(),e,d.get_mpz_t());
    assert(z==y.full() && low==int(205*residue.get_ui()%64));
    assert(!(low&(low>>1)&(low>>2)));
    z=(z-low+D)%D;
    assert(score==int(mpz_popcount(z.get_mpz_t()))+weight(low));
    ++hist[score];++total;sum+=e;
    if(out)assert(std::fprintf(out,"%llu\n",static_cast<unsigned long long>(e))>0);
}
__attribute__((noinline)) void rare(const Words &y,U e,int low){
    Z z=(y.full()-low+D)%D;
    int score=int(mpz_popcount(z.get_mpz_t()))+weight(low);
    if(score<=limit)report(y,e,low,score);
}
template<int low,U mul> inline void test(Words& y,U e) {
    if(__builtin_expect((y.a|y.b|y.c)>mask || y.a<low,0)) rare(y,e,low);
    else {
        const int score=weight(low)+weight(y.a-low)+weight(y.b)+weight(y.c);
        if(__builtin_expect(score<=limit,0))report(y,e,low,score);
    }
    y.update<mul>();
}
void scan(U first,U last){
    Words y(16*first+6);
    for(U i=first;i<last;++i){
        U m=16*i;
        test<5,9>(y,m+6);test<45,9>(y,m+8);test<21,81>(y,m+10);
        test<37,9>(y,m+14);test<13,9>(y,m+16);test<53,81>(y,m+18);
    }
    assert(y.full()==power(16*last+6));
}
int main(int argc,char**argv){
    if(argc<2||argc>5){std::fprintf(stderr,"Usage: seed156 H [output-file [row-count [first-row]]]\n");return 1;}
    limit=std::atoi(argv[1]);assert(limit>=1&&limit<=75);
    if(argc>=3){out=std::fopen(argv[2],"w");assert(out);}
    U first=argc==5?std::strtoull(argv[4],nullptr,10):0;
    U last=first+(argc>=4?std::strtoull(argv[3],nullptr,10):rows);
    assert(T%16==0 && first<last && last<=rows && power(4)==power(T+4));
    for(U i=4;i<20;i+=2) {
        Z z=205;
        for(U j=0;j<i;++j)z=z*3%64;
        U a=z.get_ui();
        assert(bool(a&(a>>1)&(a>>2))==(i==4||i==12));
    }
    auto start=std::chrono::steady_clock::now();
    U next=first;
    int s=0;
    while(next<last) {
        U end=std::min(last,next+(U(1)<<25));
        scan(next,end);
        next=end;
        ++s;
        if(s%256==0||next==last) {
            if(out)assert(!std::fflush(out));
            double time=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            std::printf("range=[%llu,%llu) H=%d total=%llu sum=%llu elapsed=%.3f\n",first,next,limit,total,sum,time);
            std::fflush(stdout);
        }
    }
    if(out)assert(!std::fclose(out));
    for(int w=0;w<=limit;++w)if(hist[w])std::printf("weight=%d classes=%llu\n",w,hist[w]);
}
