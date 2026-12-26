// Exact search for 111 in low or shifted binary digits of 205*3^m.
// See README.md for the definitions of mode and bits. Uses GMP only in setup.
// c++ -std=c++17 -O3 -pthread sieve.cpp -lgmpxx -lgmp -o sieve
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>
#include <gmpxx.h>
#if defined(__aarch64__) && !defined(SCALAR)
#include <arm_neon.h>
#define VECTORS 1
#endif
using U = std::uint64_t;
using H = std::uint32_t;
using D = unsigned __int128;
using Z = mpz_class;
using W = std::array<U,8>;
constexpr int width = 512;
static_assert(sizeof(U) == 8 && sizeof(D) == 16 && sizeof(unsigned long) == 8);
static void check(bool ok) { if (!ok) std::abort(); }
template<class T> inline T hit(T x) { return x & (x >> 1) & (x >> 2); }

// Arithmetic mod 2^512, little-endian limbs.
W product(const W& x, const W& y, W w) {
    for(int i=0; i<8; ++i) {
        D c=0;
        for(int j=0; j<8-i; ++j) {
            c += D(x[i])*y[j] + w[i+j];
            w[i+j] = U(c);
            c >>= 64;
        }
    }
    return w;
}
int position(const W& x) {
    for(int i=0; i<8; ++i) {
        D block = x[i];
        if(i<7) block |= D(x[i+1]) << 64;
        U bits = U(hit(block));
        if(bits) return 64*i + __builtin_ctzll(bits);
    }
    return width;
}
W as_words(const Z& x) {
    check(x>=0 && x<(Z(1)<<width));
    W w{};
    size_t size;
    mpz_export(w.data(),&size,-1,sizeof(U),0,0,x.get_mpz_t());
    return w;
}
inline D as_low(const W& x) { return D(x[0]) | (D(x[1])<<64); }
struct Full { W a,b; };
struct Short { D a,b; D eval(D x) const {return a*x+b;} };
Short as_short(const Full& f) { return {as_low(f.a), as_low(f.b)}; }
Full powers[7][256]; // powers[r][i] is the iterate for i*256^r indices
Full step[56];        // step[k] is the iterate for 2^k indices
W initial, inv205;
constexpr int group_start=125;
constexpr int grouped=513;

void prepare(int mode, bool inverse) {
    const int v=std::max(mode,0);
    Z modulus = Z(1)<<width, modbig = modulus<<v;
    Z start, a, b;
    Z inv=205;
    check(mpz_invert(inv.get_mpz_t(),inv.get_mpz_t(),modulus.get_mpz_t()));
    inv205=as_words(inv);
    if(mode==-1 || mode==-2) {
        a=9;
        if(mode==-2) check(mpz_invert(a.get_mpz_t(),a.get_mpz_t(),modulus.get_mpz_t()));
        b=0;
        start=(205*a)%modulus;
    } else {
        // Drop the low v bits of 205*3^(+/- (2i+1)*2^v) modulo 2^(512+v).
        // The omitted v low bits are 205 mod 2^v, independent of i.
        Z h=3;
        for(int j=0; j<v; ++j) h=h*h%modbig;
        if(inverse)check(mpz_invert(h.get_mpz_t(),h.get_mpz_t(),modbig.get_mpz_t()));
        start=(205*h%modbig)>>v;
        a=h*h%modbig;
        Z low=205%(Z(1)<<v);
        check((a-1)%(Z(1)<<v)==0);
        b=(((a-1)>>v)*low)%modulus;
        a%=modulus;
    }
    initial=as_words(start);
    for(int k=0; k<56; ++k) {
        step[k]={as_words(a),as_words(b)};
        // The increment at every argument is divisible by 2^(k+3).
        Z d=Z(1)<<(k+3);
        check((a-1)%d==0 && b%d==0);
        if(k%8==0) {
            Z u=1,w=0;
            for(int i=0; i<256; ++i) {
                powers[k/8][i]={as_words(u),as_words(w)};
                u=(u*a)%modulus;
                w=(w*a+b)%modulus;
            }
        }
        b=(a+1)*b%modulus;
        a=a*a%modulus;
    }
}
W exact(U i) {
    W w=initial;
    for(int r=0; i; ++r,i>>=8) {
        const auto& f=powers[r][i&255];
        w=product(w,f.a,f.b);
    }
    return w;
}
struct Result {
    U low=0, middle=0, tail=0, open=0, index=0;
    int last=-1, at_v=0;
    void record(int p,U i,int v=0) {
        if(p==width) {
            ++open;
            std::fprintf(stderr,"Inconclusive at index %llu\n",1ULL*i);
        }
        if(p>last || (p==last && i<index)) { last=p; index=i; at_v=v; }
    }
    void merge(const Result& b) {
        low+=b.low; middle+=b.middle; tail+=b.tail; open+=b.open;
        if(b.last>last || (b.last==last && b.index<index)) {
            last=b.last; index=b.index; at_v=b.at_v;
        }
    }
};

// For v>=8, X_v=205+2^v Y_v, and X_(v+1)=X_v^2/205. Thus
// Y_(v+1)=Y_v+2^(v-1)*Y_v^2/205. Since Y_v is 4 mod 8, the
// bottom v+3 bits remain unchanged at every later step.
void follow(W y,U i,Result& s) {
    for(int v=group_start;;++v) {
        int p=position(y);
        s.record(p,i,v);
        if(p==width || p<=v)break;
        W d=product(y,inv205,W{}), a{};
        int j=(v-1)/64, r=(v-1)%64;
        for(int h=j;h<8;h++){
            a[h]=d[h-j]<<r;
            if(r && h>j)a[h]|=d[h-j-1]>>(64-r);
        }
        y=product(a,y,y);
    }
}

// Split 0<=i<2^bits as r+jP with 0<=r<P=2^(L-3).
// The L low bits are independent of j. Since the map for P indices
// is (1+2^L u)*z+2^L w, z_{r+jP} is linear in j mod 2^(2L).
// Thus the 32 bits at offset L-2 can also be sieved by addition.
struct Scan {
    int L;
    U P, J;
    std::vector<Short> jumps;
    Short generator;
    bool multi;
    std::atomic<U> next{0};
    Scan(int bits,int l,bool multi): L(l),P(U(1)<<(l-3)),J((U(1)<<bits)/P),jumps(J),generator(as_short(step[0])),multi(multi) {
        jumps[0]={1,0};
        auto g=as_short(step[L-3]);
        for(U j=1; j<J; ++j)
            jumps[j]={g.a*jumps[j-1].a,g.eval(jumps[j-1].b)};
    }
    inline void confirm(D z,U r,U j,Result& s) const {
        ++s.middle;
        D x=jumps[j].eval(z);
        if(hit(x)) return;
        ++s.tail;
        U i=r+j*P;
        W w=exact(i);
        check(as_low(w)==x);
        if(multi)follow(w,i,s);
        else s.record(position(w),i);
    }
    void worker(Result& out) {
        Result s;
        constexpr U block=U(1)<<16;
        for(;;) {
            U begin=next.fetch_add(block,std::memory_order_relaxed);
            if(begin>=P) break;
            D z=as_low(exact(begin));
            U end=std::min(begin+block,P);
            for(U r=begin; r<end; ++r,z=generator.eval(z)) {
                if(hit(U(z)&((U(1)<<L)-1))) continue;
                s.low+=J;
                const H start=H(z>>(L-2));
                const H delta=J>1 ? H((jumps[1].eval(z)-z)>>(L-2)) : 0;
                U j=0;
#ifdef VECTORS
                if(J>=16) {
                    const uint32x4_t lane={0,1,2,3};
                    const uint32x4_t weights={1,2,4,8};
                    uint32x4_t y=vmlaq_n_u32(vdupq_n_u32(start),lane,delta);
                    const auto d4=vdupq_n_u32(4*delta);
                    for(; j+16<=J; j+=16) {
                        uint32x4_t mask=vdupq_n_u32(0);
                        for(int a=0; a<4; ++a) {
                            auto runs=y & (y>>1) & (y>>2);
                            mask |= vceqzq_u32(runs) & (weights<<(4*a));
                            y+=d4;
                        }
                        H keep=vaddvq_u32(mask);
                        for(;keep;keep&=keep-1)
                            confirm(z,r,j+__builtin_ctz(keep),s);
                    }
                }
#endif
                for(; j<J; ++j)
                    if(!hit(H(start+H(j)*delta))) confirm(z,r,j,s);
            }
        }
        out=s;
    }
};
int main(int argc,char** argv) {
    if(argc<4 || argc>5) {
        std::fprintf(stderr,"Usage: sieve MODE BITS THREADS [L]\n"
            "  -1: m=2(i+1), -2: m=-2(i+1), v=1..512: m=2^v(2i+1)\n"
            "  513: all v>=125 in m=2^v(2i+1).\n"
            "  modes 1001..1513: same as 1..513, with exponent negated.\n"
            "  0 <= i < 2^BITS.  L >= 30, L <= BITS+3.\n");
        return 2;
    }
    int requested=std::atoi(argv[1]), bits=std::atoi(argv[2]), n=std::atoi(argv[3]);
    bool inverse=requested>1000;
    int mode=inverse ? requested-1000 : requested;
    int L=argc==5?std::atoi(argv[4]):std::max(30,std::min(bits+3,std::max(32,bits-6)));
    if(mode< -2 || mode==0 || mode>grouped || bits<27 || bits>54 || n<1 || n>32 ||
       L<30 || L>bits+3 || bits-L+3>19) return 2;
    auto before=std::chrono::steady_clock::now();
    prepare(mode==grouped?group_start:mode,inverse);
    Scan scan(bits,L,mode==grouped);
    std::vector<Result> results(n);
    std::vector<std::thread> threads;
    for(auto& s:results)threads.emplace_back(&Scan::worker,&scan,std::ref(s));
    for(auto& t:threads)t.join();
    Result all;
    for(auto& s:results)all.merge(s);
    // Small scans may resolve every candidate in the first two filters.
    // Report an exact maximum only if at least one index reaches 128 bits.
    double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-before).count();
    std::printf("mode=%d bits=%d L=%d survivors[%d,%d,128,512]=%llu,%llu,%llu,%llu "
          "max=%d index=%llu arg=%llu",
          requested,bits,L,L,L+30,1ULL*all.low,1ULL*all.middle,1ULL*all.tail,1ULL*all.open,
          all.last,1ULL*all.index,2ULL*all.index+(mode<0?2:1));
    if(mode==grouped)std::printf(" v=%d",all.at_v);
    std::printf(" seconds=%.3f\n",elapsed);
    return all.open?1:0;
}
