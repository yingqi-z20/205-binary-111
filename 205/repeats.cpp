// Repeated long factors of the odd part of an exponent. See repeats.md.
// Build with -O3 -std=c++17 -lgmpxx -lgmp. Requires 64-bit GMP.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <gmpxx.h>
using U=std::uint64_t;
using D=unsigned __int128;
using Z=mpz_class;
constexpr int K=512, lastv=125, small=42;
static_assert(sizeof(unsigned long)==8 && GMP_NUMB_BITS==64);
static void check(bool ok){ if(!ok)std::abort(); }
static U lo(const Z& x){return mpz_getlimbn(x.get_mpz_t(),0);}
static D wide(const Z& x){return D(lo(x))|(D(mpz_getlimbn(x.get_mpz_t(),1))<<64);}
static U shift(U x,int i){return i>=64?0:x<<i;}
static D mask128(int i){return i>=128?~D(0):(D(1)<<i)-1;}
static U hits(U x){return x&(x>>1)&(x>>2);}
static Z inv(const Z& x,const Z& mod){
    Z z;
    check(mpz_invert(z.get_mpz_t(),x.get_mpz_t(),mod.get_mpz_t()));
    return z;
}
struct Peak{
    int p=-1,h=0,d=0,j=0;
    U s=0,w=0;
    void add(int at,int len,int per,U seed,int cut=0,U top=0){
        if(at>p){ p=at;h=len;d=per;s=seed;j=cut;w=top; }
    }
    void print(const char* label) const {
        std::printf(" %s=%d,%d,%d,%llu,%d,%llu",label,p,h,d,1ULL*s,j,1ULL*w);
    }
};
struct Trial {
    int k,v,h,d;
    bool flip;
    U seed,cap;
    bool fast;
    Z mod=Z(1)<<K,mask=mod-1,bigmask,inv205=inv(205,mod);
    Z powers[64][256],rec[32];
    D table[16][256],rec128[32];
    Z qs,ys;
    D q128,y128;
    U scale[K], residue,lowX;
    U seeds=0,periods=0,cuts=0,words=0,full=0;
    Peak inf,finite;
    void init(){
        bigmask=(mod<<v)-1;
        Z g=3;
        for(int i=0;i<v;++i)g=g*g&bigmask;
        residue=lo(205%(Z(1)<<v));
        // scale[j] = (3^(2^(v+j))-1)/2^(v+j), modulo 2^64.
        // Squaring gives the next scale without division at precision K.
        scale[0]=lo((g-1)>>v);
        for(int j=0;j+1<K;++j){
            U c=scale[j];
            scale[j+1]=c+shift(c*c,v+j-1);
        }
        for(int i=0;i<K/8;++i){
            Z x=1;
            for(int u=0;u<256;++u){
                powers[i][u]=x;
                if(i<16)table[i][u]=wide((x-1)>>v);
                x=x*g&bigmask;
            }
            g=x;
        }
        for(int i=1;i<=k;++i){
            rec[i]=flip ? inv(-1-(Z(1)<<i),mod) : inv(1-(Z(1)<<i),mod);
            rec128[i]=wide(rec[i]);
        }
    }
    D value(D q,int n)const {
        // G(a+b)=G(a)+G(b)+2^v G(a)G(b), G(q)=(3^(q2^v)-1)/2^v.
        D x=0;
        for(int i=0;i<n;++i) {
            D y=table[i][unsigned(q)&255];
            x+=y+((x*y)<<v);
            q>>=8;
        }
        return (v>=8?0U:(205U>>v))+205*x;
    }
    Z series()const {
        return (Z((unsigned long)seed)+
                ((rec[d]*(unsigned long)((seed>>(h-d))+U(flip)))<<h))&mask;
    }
    Z exact(const Z& q)const {
        Z y=205;
        for(int i=0;i<K/8;++i){
            unsigned a=unsigned(mpz_getlimbn(q.get_mpz_t(),i/8)>>(8*(i%8)))&255;
            if(a)y=y*powers[i][a]&bigmask;
        }
        return y>>v;
    }
    int peak(Z y,int j,U w){
        ++full;
        int p=-1;
        for(int a=v;;++a){
            Z r=y&(y>>1)&(y>>2);
            if(r==0){
                std::fprintf(stderr,"unresolved k=%d v=%d h=%d d=%d s=%llu j=%d w=%llu\n",
                             k,a,h,d,1ULL*seed,j,1ULL*w);
                std::abort();
            }
            int b=int(mpz_scan1(r.get_mpz_t(),0));
            p=std::max(p,b);
            if(v<lastv || b<=a)return p;
            y=(y+((y*y*inv205)<<(a-1)))&mask;
        }
    }
    int initial(){
        q128=D(seed)+((rec128[d]*((seed>>(h-d))+U(flip)))<<h);
        if(fast){
            U y=U(value(q128,8));
            if(U r=hits(y)){
                int p=__builtin_ctzll(r);
                if(p>=small+1-(k-h)){
                    y128=value(q128,16);
                    check(U(y128)==y);
                }
                return p;
            }
        }
        qs=series();
        ys=exact(qs);
        y128=wide(ys);
        check(q128==wide(qs));
        return peak(ys,0,0);
    }
    void fallback(int j,U w){
        Z q=(series()&((Z(1)<<j)-1))+(Z((unsigned long)w)<<j);
        int p=peak(exact(q&mask),j,w);
        check(p>=j);
        finite.add(p,h,d,seed,j,w);
    }
    void inspect(int j){
        const int t=k-h;
        U first=0,end=1,stride=1;
        if(t==0){
            if(j<=128 ? ((q128>>(j-1))&1)==0 : !mpz_tstbit(qs.get_mpz_t(),j-1))return;
        }else{
            // The low bit of this top word has to break the periodic continuation.
            bool previous=j<128?bool((q128>>j)&1):bool(mpz_tstbit(qs.get_mpz_t(),j));
            first=U(1)<<(t-1); end=U(1)<<t;stride=2;
            if((first&1)==previous)++first;
            if(first>=end)return;
        }
        ++cuts;
        if(!fast || j+64>K || (v==lastv && j>v)){
            for(U w=first;w<end;w+=stride){++words;fallback(j,w);}
            return;
        }
        // Y(w) = floor(X(q_low + 2^j w)/2^(v+j)), mod 2^64.
        U c=scale[j];
        U z,step=1,add=0;
        if(v+j>=64){
            U qtail=j<=64?U(q128>>j):lo(qs>>j);
            U block=j<=64?U(y128>>j):lo(ys>>j);
            add=c*lowX;
            z=block+(first-qtail)*add;
        }else{
            D q=(q128&mask128(j))+(D(first)<<j);
            z=U(value(q,16)>>j);
            step=1+shift(c,v+j);
            add=c*(residue+shift(U(y128)&((U(1)<<j)-1),v));
        }
        if(stride==2){add*=step+1;step*=step;}
        for(U w=first;w<end;w+=stride,z=z*step+add){
            ++words;
            U b=hits(z);
            if(b && (v<lastv || j+__builtin_ctzll(b)<=v))finite.add(j+__builtin_ctzll(b),h,d,seed,j,w);
            else fallback(j,w);
        }
    }
    void run(int K0,int V,U lim,bool optimize,bool complement){
        auto start=std::chrono::steady_clock::now();
        k=K0;v=V;cap=lim;fast=optimize;flip=complement;
        init();
        for(h=1;h<=k;++h){
            U end=std::min(cap,U(1)<<h);
            // Positions below h of a run in Y can be tested on the seed.
            for(seed=1;seed<end;seed+=2){
                U y=U(value(seed,4));
                if(hits(y)&((U(1)<<h)-1))continue;
                ++seeds;
                for(d=1;d<=h;++d){
                    ++periods;
                    int p=initial();
                    check(p>=h);
                    inf.add(p,h,d,seed);
                    int j0=small+1-(k-h);
                    if(p<j0)continue;
                    lowX=residue+shift(U(y128),v);
                    for(int j=j0;j<=p;++j)inspect(j);
                }
            }
        }
        auto dt=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::printf("k=%d v=%d flip=%d cap=%llu fast=%d seeds=%llu periods=%llu cuts=%llu words=%llu full=%llu",
            k,v,int(flip),1ULL*cap,int(fast),1ULL*seeds,1ULL*periods,1ULL*cuts,1ULL*words,1ULL*full);
        inf.print("infinite");finite.print("finite");
        std::printf(" elapsed=%.3f\n",dt);std::fflush(stdout);
    }
};
int main(int argc,char**argv){
    if(argc<4 || argc>7)return 2;
    int k=std::atoi(argv[1]),v0=std::atoi(argv[2]),v1=std::atoi(argv[3]);
    if(k<2||k>30||v0<1||v0>v1||v1>lastv)return 2;
    U cap=argc<=4?U(1)<<k:std::strtoull(argv[4],nullptr,10);
    bool fast=argc<=5||std::atoi(argv[5])!=0;
    int mode=argc<=6?2:std::atoi(argv[6]);
    if(mode<0 || mode>2)return 2;
    for(int v=v0;v<=v1;++v)for(int flip=0;flip<2;++flip)
        if(mode==2 || mode==flip)std::make_unique<Trial>()->run(k,v,cap,fast,flip);
}
