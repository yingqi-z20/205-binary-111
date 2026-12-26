// Finite search for sparse signed binary exponents, with unbounded bit positions.
// Requires GMP.  See README.md for the pruning and grouping proofs.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <thread>
#include <vector>
#include <gmpxx.h>
using U=std::uint64_t;
using D=unsigned __int128;
using Z=mpz_class;
#ifndef WINDOW
#define WINDOW 640
#endif
#ifndef FORM
#define FORM 0
#endif
// 0: non-adjacent signed powers, 1: ordinary binary, 2: run endpoints.
static_assert(FORM>=0 && FORM<=2);
constexpr int gap = FORM==0 ? 2 : 1;
static int minsign(int i,int depth){
    if(FORM==1) return 1;
    if(FORM==2) return i%2==0;
    return i==depth;
}
static int maxsign(int i){
    return FORM==2 ? (i%2==0) : 1;
}
constexpr int K=WINDOW, M=K/64, maxdepth=14;
static_assert(K%64==0 && K>=128);
using W=std::array<U,M>;
template<class T> inline T runs(T x) { return x&(x>>1)&(x>>2); }
static int first(const W& x) {
    for(int j=0;j<M;++j) {
        D a=x[j];
        if(j+1<M) a|=D(x[j+1])<<64;
        if(U bits=U(runs(a))) return 64*j+__builtin_ctzll(bits);
    }
    return K;
}
static D part(const W& a,int e) { // bits e..e+127
    int j=e/64,b=e%64;
    D t=a[j];
    if(j+1<M) t|=D(a[j+1])<<64;
    t >>= b;
    if(b && j+2<M) t|=D(a[j+2])<<(128-b);
    return t;
}
struct Entry { D small; W full; };
static Entry table[2][2*K+1]; // 0 negative, 1 positive
static void prepare() {
    Z h=9,mod=Z(1)<<(2*K+2);
    for(int k=1;k<=K;++k) {
        Z inverse;
        if(!mpz_invert(inverse.get_mpz_t(),h.get_mpz_t(),mod.get_mpz_t())) std::abort();
        for(int sign=0;sign<=1;++sign) {
            Z n=(sign?h:inverse)-1;
            if(n%(Z(1)<<(k+2))!=0)std::abort();
            Z t=(n>>(k+2))%(Z(1)<<K);
            Entry& p=table[sign][k];
            size_t len;
            mpz_export(p.full.data(),&len,-1,sizeof(U),0,0,t.get_mpz_t());
            p.small=part(p.full,0);
        }
        h=h*h%mod;
    }
    for(auto& row:table)
        for(int k=K+1;k<=2*K;++k)row[k]=row[K];
}
static U low(int v) { return v>=8?205:205% (U(1)<<v); }
static W start(int v) {return W{v>=8?0ULL:205ULL>>v};}
// Given Y=floor((205*3^s mod 2^(K+v))/2^v), add +/- 2^(v+e) to s.
// Update Y by 2^(e+2) X C, X=low+2^v Y, C=(3^(+/-2^(v+e))-1)/2^(v+e+2).
static W extend(int v,const W& y,int e,int sign) {
    W x{low(v)};
    int j=v/64,b=v%64;
    for(int i=j;i<M;++i) {
        x[i]|=y[i-j]<<b;
        if(b && i>j) x[i]|=y[i-j-1]>>(64-b);
    }
    const W& factor=table[sign][v+e].full;
    W z=y;
    j=(e+2)/64; b=(e+2)%64;
    for(int i=0;i+j<M;++i) {
        D c=0;
        for(int r=0;r+i+j<M;++r) {
            U w=factor[r]<<b;
            if(b && r)w|=factor[r-1]>>(64-b);
            c+=D(w)*x[i]+z[i+j+r];
            z[i+j+r]=U(c);
            c>>=64;
        }
    }
    return z;
}
struct Search {
    int depth;
    int ex[maxdepth+1]{},sig[maxdepth+1]{};
    U count[maxdepth+1]{};
    int maximum[maxdepth+1]{};
    U full_calls=0;
    bool fast;
    // For v=K this is the common limiting calculation for all v>=lo.
    // Otherwise the current computation applies to the one value v.
    void visit(int v,const W& y,int h,int lo) {
        ++full_calls;
        int p=first(y);
        if(p==K) {
            std::fprintf(stderr,"No forced 111: v=%d, lo=%d, terms:",v,lo);
            for(int r=1;r<=h;r++)std::fprintf(stderr," %c2^%d",sig[r]?'+':'-',ex[r]);
            std::fprintf(stderr,"\n");
            std::abort();
        }
        if(v==K && lo<p) {
            // The limiting answer only forces positions through v. Split the
            // smaller valuations off and evaluate them without approximation.
            for(int u=lo;u<p;++u) {
                W z=start(u);
                for(int r=1;r<=h;++r)z=extend(u,z,ex[r],sig[r]);
                visit(u,z,h,u);
            }
            lo=p;
        }
        count[h]+=v==K ? K-lo+1:1;
        maximum[h]=std::max(maximum[h],p);
        if(h==depth || p<ex[h]+gap)return;
        if(fast && depth-h<=2) {
            last_levels(v,y,h,lo,p);
            return;
        }
        for(int e=ex[h]+gap;e<=p;++e)
            for(int b=minsign(h+1,depth);b<=maxsign(h+1);++b) {
                ex[h+1]=e;sig[h+1]=b;
                visit(v,extend(v,y,e,b),h+1,lo);
            }
    }
    void last_levels(int v,const W& y,int h,int lo,int p) {
        D x=low(v);
        if(v<128)x|=part(y,0)<<v;
        const int limit=v==K ? lo : K-3;
        const int mult=v==K ? K-lo+1:1;
        for(int e=ex[h]+gap;e<=p;++e) {
            D a=part(y,e);
            for(int b=minsign(h+1,depth);b<=maxsign(h+1);++b) {
                ex[h+1]=e;sig[h+1]=b;
                D inc=4*x*table[b][v+e].small;
                D z=a+inc;
                U hit=U(runs(z));
                if(!hit || e+__builtin_ctzll(hit)>limit || e>K-128) {
                    visit(v,extend(v,y,e,b),h+1,lo);
                    continue;
                }
                int q=__builtin_ctzll(hit);
                maximum[h+1]=std::max(maximum[h+1],e+q);
                count[h+1]+=mult;
                if(h+1==depth || q<gap)continue;
                U next=U(x);
                if(v+e<64)next+=U(inc)<<(v+e);
                for(int f=gap;f<=q;++f) {
                    // The most significant signed digit of a positive m is +1.
                    U r=U(z>>f)+4*next*U(table[1][v+e+f].small);
                    U t=runs(r);
                    if(t && e+f+__builtin_ctzll(t)<=limit) {
                        maximum[h+2]=std::max(maximum[h+2],e+f+__builtin_ctzll(t));
                        count[h+2]+=mult;
                    } else {
                        ex[h+2]=e+f;sig[h+2]=1;
                        visit(v,extend(v,extend(v,y,e,b),e+f,1),h+2,lo);
                    }
                }
            }
        }
    }
    void root(int v,int group) {
        ex[1]=0;
        for(int b=minsign(1,depth);b<=maxsign(1);++b) {
            sig[1]=b;
            visit(v,extend(v,start(v),0,b),1,v==K?group:v);
        }
    }
};
int main(int argc,char** argv) {
    if(argc<3 || argc>5) {
        std::fprintf(stderr,"Usage: signed DEPTH THREADS [GROUP=128] [FAST=1]\n");
        return 2;
    }
    int depth=std::atoi(argv[1]), threads=std::atoi(argv[2]);
    int group=argc>3?std::atoi(argv[3]):128;
    if(depth<1 || depth>maxdepth || threads<1 || threads>32 || group<8 || group>K) return 2;
    if(FORM==2 && depth%2) return 2;
    auto t0=std::chrono::steady_clock::now();
    prepare();
    std::atomic<int> job{0};
    std::vector<Search> searches(threads);
    std::vector<std::thread> pool;
    for(auto& search:searches) {
        search.depth=depth; search.fast=argc<=4 || std::atoi(argv[4])!=0;
        pool.emplace_back([&]{
            for(;;) {
                int i=job.fetch_add(1);
                if(i>=group)return;
                search.root(i==0?K:i,group);
            }
        });
    }
    for(auto& t:pool)t.join();
    for(int h=1;h<=depth;++h) {
        U n=0; int mx=0;
        for(auto& search:searches) {
            n+=search.count[h]; mx=std::max(mx,search.maximum[h]);
        }
        std::printf("depth=%d nodes=%llu largest-offset=%d\n",h,1ULL*n,mx);
    }
    U cost=0;
    for(auto& s:searches)cost+=s.full_calls;
    double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    const char* label=FORM==1?"ones":(FORM==2?"runs":"weight");
    std::printf("excluded-%s=%d group=%d full=%llu seconds=%.3f\n",label,
                FORM==2?depth/2:depth,group,1ULL*cost,seconds);
}
