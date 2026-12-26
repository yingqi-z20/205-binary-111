// Independent verification of 1 <= m <= 2^(bits+1).
// Split m/2 - 1 into four digit groups. Compute low words with 128-bit
// arithmetic, and recheck every survivor using the GMP limb functions.
// c++ -std=c++17 -O3 -pthread confirm.cpp -lgmpxx -lgmp -o confirm
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>
#include <gmpxx.h>
using U=std::uint64_t;
using D=unsigned __int128;
using Z=mpz_class;
static_assert(GMP_NUMB_BITS==64 && sizeof(unsigned long)==8);
constexpr int n=7, W=399;
using Wide=std::array<mp_limb_t,n>;
static void require(bool ok) {if(!ok)std::abort();}

struct Digit {
    std::vector<D> small;
    std::vector<Wide> big;
    void make(int begin,int end,int factor) {
        Z modulus=Z(1)<<W,base=9,value=factor;
        mpz_powm_ui(base.get_mpz_t(),base.get_mpz_t(),1UL<<begin,modulus.get_mpz_t());
        for(U j=0;j<(U(1)<<(end-begin));++j) {
            Wide x{};
            size_t len;
            mpz_export(x.data(),&len,-1,sizeof(mp_limb_t),0,0,value.get_mpz_t());
            big.push_back(x);
            small.push_back(D(x[0]) | (D(x[1])<<64));
            value=value*base%modulus;
        }
    }
};
Digit d0,d1,d2,d3;
struct Counts { U tail=0,source=0; int last=0; };

void verify(U a,U b,U c,U d,U m,D screen,Counts& cnt) {
    mp_limb_t t0[2*n],v[2*n],u[2*n];
    mpn_mul_n(t0,d0.big[a].data(),d1.big[b].data(),n);
    mpn_mul_n(v,d2.big[c].data(),d3.big[d].data(),n);
    mpn_mul_n(u,t0,v,n);
    require((D(u[0]) | (D(u[1])<<64))==screen);
    u[n-1]&=(mp_limb_t(1)<<(W-64*(n-1)))-1;
    Wide l1{},l2{};
    mpn_lshift(l1.data(),u,n,1);
    mpn_lshift(l2.data(),u,n,2);
    for(int k=0;k<n;++k) {
        U t=u[k]&l1[k]&l2[k];
        if(!t)continue;
        int p=k*64+__builtin_ctzll(t)-2;
        require(p>=126 && p<=W-3);
        if(p>cnt.last || (p==cnt.last && m<cnt.source)) {
            cnt.last=p;cnt.source=m;
        }
        ++cnt.tail;
        return;
    }
    std::fprintf(stderr,"No hit within %d bits for m=%llu\n",W,1ULL*m);
    std::abort();
}

int main(int argc,char** argv) {
    int bits=argc>1?std::atoi(argv[1]):47;
    int threads=argc>2?std::atoi(argv[2]):2;
    if(bits<35 || bits>52 || threads<1 || threads>32)return 2;
    const int A=16,B=29,C=std::min(bits-4,41),L=C+3;
    const U window=(U(1)<<(L+2))-1;
    auto start=std::chrono::steady_clock::now();
    // m=2(1+a+b*2^A+c*2^B+d*2^C)
    d0.make(0,A,205*9);
    d1.make(A,B,1);
    d2.make(B,C,1);
    d3.make(C,bits,1);
    require(U(d3.small[1])% (U(1)<<L)==1);
    // With j=d the last digit, (1+2^L h)^j=1+j 2^L h mod 2^(2L).
    const U jump=U((d3.small[1]-1)>>(L-2));
    std::vector<Counts> results(threads);
    std::atomic<U> next{0};
    std::vector<std::thread> pool;
    for(auto& out:results)pool.emplace_back([&] {
        Counts local;
        while(true) {
            U a=next.fetch_add(1);
            if(a>=d0.small.size())break;
            D x=d0.small[a];
            if((U(x)&(U(x)<<1)&(U(x)<<2))% (U(1)<<(A+3)))continue;
            for(U b=0;b<d1.small.size();++b) {
                D y=x*d1.small[b];
                if((U(y)&(U(y)<<1)&(U(y)<<2))% (U(1)<<(B+3)))continue;
                for(U c=0;c<d2.small.size();++c) {
                    D z=y*d2.small[c];
                    if((U(z)&(U(z)<<1)&(U(z)<<2))% (U(1)<<L))continue;
                    U w=U(z>>(L-2)),delta=U(z)*jump;
                    for(U d=0;d<d3.small.size();++d,w+=delta) {
                        if(w&(w<<1)&(w<<2)&window)continue;
                        D s=z*d3.small[d];
                        if(s&(s<<1)&(s<<2))continue;
                        U m=2*(1+a+(b<<A)+(c<<B)+(d<<C));
                        verify(a,b,c,d,m,s,local);
                    }
                }
            }
        }
        out=local;
    });
    for(auto& t:pool)t.join();
    Counts total;
    for(auto& f:results) {
        total.tail+=f.tail;
        if(f.last>total.last || (f.last==total.last && f.source<total.source)) {
            total.last=f.last;total.source=f.source;
        }
    }
    std::printf("m<=2^%d no-hit-128=%llu no-hit-399=0 max=%d first-m=%llu elapsed=%.3f\n",
       bits+1,1ULL*total.tail,total.last,1ULL*total.source,
       std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());
}
