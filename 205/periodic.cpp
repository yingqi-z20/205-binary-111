// Exclude odd parts q whose digits, starting at bit 0, are eventually
// periodic through the most significant bit. See periodic.md.
// c++ -O3 -std=c++17 -pthread periodic.cpp -lgmpxx -lgmp -o periodic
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
using U=std::uint64_t;
using D=unsigned __int128;
using Z=mpz_class;
constexpr int K=512, group=125, small=42;
static_assert(sizeof(unsigned long)==8 && GMP_NUMB_BITS==64);
static void require(bool v){ if(!v) std::abort(); }
static D low128(const Z& z) {
    return D(mpz_getlimbn(z.get_mpz_t(),0))|(D(mpz_getlimbn(z.get_mpz_t(),1))<<64);
}
template<class T> static inline T runs(T z) { return z & (z>>1) & (z>>2); }
static D shl(D z,int p) {return p>=128 ? 0 : z<<p;}
static Z inv(const Z& x,const Z& modulus) {
    Z a;
    require(mpz_invert(a.get_mpz_t(),x.get_mpz_t(),modulus.get_mpz_t()));
    return a;
}
struct Record {
    int p=-1,v=0,d=0,len=0;
    U t=0;
    void add(int s,int u,U a,int j,int l) {
        if(s>p) {p=s;v=u;t=a;d=j;len=l;}
    }
    void show(const char* name) const{
        std::printf("%s p=%d v=%d t=%llu d=%d length=%d\n",
                    name,p,v,1ULL*t,d,len);
    }
};
struct Stats {
    U seeds=0,periods=0,finite=0,full=0;
    Record infinite,word;
    void include(const Stats& other){
        seeds+=other.seeds;periods+=other.periods;
        finite+=other.finite;full+=other.full;
        if(infinite.p<other.infinite.p)infinite=other.infinite;
        if(word.p<other.word.p)word=other.word;
    }
};
struct Check {
    int h,v;
    bool fast;
    Z mod=Z(1)<<K,mask=mod-1,inv205=inv(205,mod),bigmask;
    Z invs[43];
    D rec[43];
    D thirds=low128(inv(3,mod));
    D start,step,fix,c,low;
    Z powtab[K/8][256];
    Stats a;
    U t;
    int d;
    // Precompute affine advancement by 2 of the odd exponent and the
    // constant C=(3^(2^(v+h))-1)/2^(v+h+2). Also prepare a separate
    // byte-by-byte exponentiation table for checking the full 512 bits.
    void setup(){
        Z big=mod<<v;
        bigmask=big-1;
        Z g=3;
        for(int k=0;k<v;++k)g=g*g&bigmask;
        Z l=205%(Z(1)<<v);
        low=low128(l);
        Z w=g*g&bigmask;
        start=low128(((205*g)&bigmask)>>v);
        step=low128(w);
        fix=low128((w-1)*l>>v);
        Z x=g;
        for(int k=0;k<h;++k)x=x*x&bigmask;
        c=low128((x-1)>>(v+h+2));
        require(c&1);
        for(int j=1;j<=h;++j) {
            invs[j]=inv(1-(Z(1)<<j),mod);
            rec[j]=low128(invs[j]);
        }
        for(auto& row:powtab){
            Z y=1;
            for(Z& z:row) { z=y; y=y*g&bigmask; }
            g=y;
        }
    }
    // Length=0 denotes an infinite repetition, truncated only modulo 2^K.
    int exact(int length){
        ++a.full;
        unsigned long seed=t;
        Z q=seed+((invs[d]*(seed>>(h-d)))<<h);
        if(length)q&=(Z(1)<<length)-1;
        else q&=mask;
        Z y=205;
        for(int i=0;i<K/8;++i){
            unsigned digit=unsigned(mpz_getlimbn(q.get_mpz_t(),i/8)>>(8*(i%8)))&255;
            if(digit)y=(y*powtab[i][digit])&bigmask;
        }
        y>>=v;
        int result=-1;
        for(int j=v;;++j) {
            Z b=y&(y>>1)&(y>>2);
            if(b==0) {
                std::fprintf(stderr,"Unresolved h=%d v=%d t=%llu d=%d len=%d\n",
                             h,j,1ULL*t,d,length);
                std::abort();
            }
            int p=int(mpz_scan1(b.get_mpz_t(),0));
            result=std::max(result,p);
            if(v<group || p<=j)break;
            y=(y+((y*y*inv205)<<(j-1)))&mask;
        }
        return result;
    }
    // If q=t+2^h R, the 128-h bits starting at h come from a cubic in R.
    // A surviving t has no run starting before h. Use 64 bits first.
    D base,lin,sq,cu;
    inline int position(D r, int length) {
        if(!fast)return exact(length);
        U z=U(base)+U(r)*(U(lin)+U(sq)*(U(r)-1));
        U b=runs(z);
        if(b)return h+__builtin_ctzll(b);
        D wide=base+r*(lin+(r-1)*(sq+cu*(r-2)));
        require(U(wide)==z);
        D hits=runs(wide<<h);
        if(U(hits))return __builtin_ctzll(U(hits));
        if(U(hits>>64))return 64+__builtin_ctzll(U(hits>>64));
        return exact(length);
    }
    void run(int v0,int h0,U limit,bool usefast){
        h=h0;v=v0;fast=usefast;
        setup();
        D y=start;
        U end=std::min(U(1)<<h,limit);
        U firstmask=(U(1)<<h)-1;
        for(t=1;t<end;t+=2,y=step*y+fix){
            if(runs(U(y))&firstmask)continue;
            ++a.seeds;
            base=y>>h;
            lin=4*(low+(y<<v))*c;
            sq=shl(lin*c,v+h+1);
            cu=shl(lin*c*c*thirds,2*(v+h)+3);
            for(d=1;d<=h;++d) {
                D r=rec[d]*(t>>(h-d));
                ++a.periods;
                int p=position(r,0);
                a.infinite.add(p,v,t,d,0);
                // The n-bit truncation and infinite word agree mod 2^n.
                // n>p is forced to fail. n<=42 was checked independently.
                // A genuine n-bit word must have bit n-1 set.
                for(int n=small+1;n<=p;++n) {
                    int m=n-h;
                    if(m<=128 && ((r>>(m-1))&1)==0)continue;
                    D short_r=(m>=128?r:r&((D(1)<<m)-1));
                    ++a.finite;
                    int z=position(short_r,n);
                    a.word.add(z,v,t,d,n);
                }
            }
        }
    }
};
int main(int argc,char**argv){
    if(argc<3 || argc>7){
        std::fprintf(stderr,"Usage: periodic H THREADS [MIN_V=1] [MAX_V=125] [LIMIT=2^H] [FAST=1]\n");
        return 2;
    }
    int h=std::atoi(argv[1]),threads=std::atoi(argv[2]);
    int vmin=argc>3?std::atoi(argv[3]):1,vmax=argc>4?std::atoi(argv[4]):group;
    if(h<30||h>42||threads<1||threads>32||vmin<1||vmax>group||vmin>vmax)return 2;
    U limit=argc>5?std::strtoull(argv[5],nullptr,10):U(1)<<h;
    bool fast=argc>6?std::atoi(argv[6])!=0:true;
    std::atomic<int> next{vmin};
    std::vector<std::thread> jobs;
    std::array<Stats,group+1> reports;
    auto start=std::chrono::steady_clock::now();
    for(int i=0;i<threads;++i)jobs.emplace_back([&]{
        for(;;) {
            int v=next.fetch_add(1);
            if(v>vmax)break;
            auto worker=std::make_unique<Check>();
            worker->run(v,h,limit,fast);
            reports[v]=worker->a;
        }
    });
    for(auto& t:jobs)t.join();
    Stats all;
    for(int v=vmin;v<=vmax;++v)all.include(reports[v]);
    std::printf("h=%d range=%d..%d limit=%llu seeds=%llu periodic=%llu truncated=%llu\n",
        h,vmin,vmax,1ULL*limit,1ULL*all.seeds,1ULL*all.periods,1ULL*all.finite);
    all.infinite.show("infinite");
    all.word.show("finite");
    std::printf("full=%llu seconds=%.3f\n",1ULL*all.full,
               std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());
}
