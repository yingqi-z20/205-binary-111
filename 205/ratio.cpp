// Enumerate low-weight signed ratios. GMP is used for exact integer residues.
// Build with c++ -std=c++17 -O3 -pthread ratio.cpp -lgmpxx -lgmp -o ratio
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <thread>
#include <vector>
#include <gmpxx.h>
using Z=mpz_class;
using U=std::uint64_t;
using D=unsigned __int128;
constexpr int K=512, depth_limit=10;
static_assert(sizeof(unsigned long)==8);
static void require(bool ok) {if(!ok) std::abort();}
static D mod128(const Z& x) {
    return D(mpz_getlimbn(x.get_mpz_t(),0)) | (D(mpz_getlimbn(x.get_mpz_t(),1))<<64);
}
static inline int pos(D x) {
    D r=x & (x>>1) & (x>>2);
    if(U(r))return __builtin_ctzll(U(r));
    if(U(r>>64))return 64+__builtin_ctzll(U(r>>64));
    return 128;
}
struct Map {D a,b;};
struct Term {int side,e,sign;}; // 0 = numerator, 1 = denominator
struct Node {
    D a,inv; // numerator and reciprocal denominator mod 2^128
    int last[2],sign[2];
    Node add(int side,int e,int s) const {
        Node t=*this;
        t.last[side]=e; t.sign[side]=s;
        if(e>=128)return t;
        if(!side) t.a+=D(s)<<e;
        else {
            D x=(D(s)*inv)<<e;
            // (1+x)^(-1)=(1-x)(1+x^2)(1+x^4)... modulo 2^128
            t.inv*=1-x;
            for(int k=e*2;k<128;k*=2) {x*=x;t.inv*=1+x;}
        }
        return t;
    }
};
struct Stats {
    U visits[depth_limit+1]{};
    int maxpos[depth_limit+1]{};
    U slow[depth_limit+1]{};
    void merge(const Stats& oth) {
        for(int h=2;h<=depth_limit;++h){
            visits[h]+=oth.visits[h]; slow[h]+=oth.slow[h];
            maxpos[h]=std::max(maxpos[h],oth.maxpos[h]);
        }
    }
};

struct Evaluator {
    Map powers[16][256];
    std::vector<Z> full;
    Z mod,mask;
    D initial;
    int v,requested;
    bool fast;
    Stats stats;
    Term terms[depth_limit+1];
    // y=(205*3^(q*2^v) mod 2^(v+K))>>v. Use all q modulo 2^K.
    // A byte added to q acts on y by an affine map modulo 2^128.
    void prepare(int val) {
        v=val;
        mod=Z(1)<<(v+K);
        mask=mod-1;
        Z s=3,low=205%(Z(1)<<v);
        for(int j=0;j<v;++j)s=s*s%mod;
        initial=v>=8?0:205>>v;
        full.resize((K/8)*256);
        for(int r=0;r<K/8;++r) {
            Z h=1;
            for(int j=0;j<256;++j) {
                full[256*r+j]=h;
                if(r<16) {
                    Z fix=(h-1)*low;
                    require(fix%(Z(1)<<v)==0);
                    powers[r][j]={mod128(h),mod128(fix>>v)};
                }
                h=(h*s)&mask;
            }
            s=h;
        }
    }
    int precise(int h) {
        ++stats.slow[h];
        Z f[2]{0,0};
        for(int k=1;k<=h;++k) {
            auto t=terms[k];
            f[t.side]+=Z(t.sign)<<t.e;
        }
        Z q,M=Z(1)<<K;
        require(mpz_invert(q.get_mpz_t(),f[1].get_mpz_t(),M.get_mpz_t()));
        q=(q*f[0])&(M-1);
        Z x=205;
        for(int r=0;r<K/8;++r) {
            unsigned id=(mpz_getlimbn(q.get_mpz_t(),r>>3)>>(8*(r%8)))&255;
            if(id)x=(x*full[r*256+id])&mask;
        }
        x>>=v;
        Z t=x&(x>>1)&(x>>2);
        if(!t) {
            gmp_fprintf(stderr,"No hit for v=%d and %Zd/%Zd\n",v,f[0].get_mpz_t(),f[1].get_mpz_t());
            std::abort();
        }
        return int(mpz_scan1(t.get_mpz_t(),0));
    }
    int evaluate(const Node& n,int h) {
        if(fast) {
            D q=n.a*n.inv,y=initial;
            for(int r=0;r<16 && q;++r,q>>=8) {
                const auto& t=powers[r][unsigned(q)&255];
                y=y*t.a+t.b;
            }
            int p=pos(y);
            if(p<128)return p;
        }
        return precise(h);
    }
    void walk(Node n,int h) {
        int p=evaluate(n,h);
        ++stats.visits[h];
        stats.maxpos[h]=std::max(stats.maxpos[h],p);
        if(h==requested)return;
        // Both signed forms are nonadjacent. At a tie add numerator first.
        for(int side=0;side<2;++side) {
            int minbit=std::max(n.last[side]+2,n.last[1-side]+(side==0));
            int sign=h+1==requested?n.sign[1-side]:-1;
            int end=h+1==requested?sign:1;
            for(int e=minbit;e<=p;++e)
                for(int s=sign;s<=end;s+=2) {
                    terms[h+1]={side,e,s};
                    walk(n.add(side,e,s),h+1);
                }
        }
    }
    void run(int val) {
        prepare(val);
        terms[1]={1,0,1};
        for(int s=requested==2?1:-1;s<=1;s+=2) {
            terms[2]={0,0,s};
            walk({D(s),1,{0,0},{s,1}},2);
        }
    }
};
int main(int argc,char** argv) {
    if(argc<3 || argc>6) {
        std::fprintf(stderr,"Usage: ratio WEIGHT THREADS [FAST=1] [MIN_V=1] [MAX_V=512]\n");
        return 2;
    }
    int w=std::atoi(argv[1]),n=std::atoi(argv[2]);
    int start=argc>4?std::atoi(argv[4]):1,stop=argc>5?std::atoi(argv[5]):K;
    if(w<2||w>depth_limit||n<1||n>32||start<1||stop>K||stop<start)return 2;
    auto t0=std::chrono::steady_clock::now();
    std::atomic<int> jobs{start};
    std::vector<Stats> parts(n);
    std::vector<std::thread> threads;
    for(auto& a:parts)threads.emplace_back([&] {
        auto ev=std::make_unique<Evaluator>();
        ev->fast=argc<=3||std::atoi(argv[3]);
        ev->requested=w;
        for(;;) {
            int v=jobs.fetch_add(1);
            if(v>stop)break;
            ev->run(v);
        }
        a=ev->stats;
    });
    for(auto& t:threads)t.join();
    Stats total;
    for(auto& a:parts)total.merge(a);
    for(int h=2;h<=w;++h)std::printf("weight=%d nodes=%llu largest-offset=%d full=%llu\n",
           h,1ULL*total.visits[h],total.maxpos[h],1ULL*total.slow[h]);
    std::printf("v=%d..%d seconds=%.3f\n",start,stop,
                 std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
}
