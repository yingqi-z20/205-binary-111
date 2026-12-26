// Binary words obtained from an orbit on a circle and up to two arcs.
// c++ -std=c++17 -O3 rotation.cpp -lgmpxx -lgmp -o rotation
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
constexpr int K=768, narrow=256, group=narrow-3;
static_assert(GMP_NUMB_BITS==64 && sizeof(long)==8);
using Word=std::array<U,narrow/64>;
static void require(bool x){ if(!x)std::abort(); }
static Word pack(const Z& x){
    Word a{};
    for(unsigned i=0;i<a.size();++i)a[i]=mpz_getlimbn(x.get_mpz_t(),i);
    return a;
}
struct Map{
    Word scale,bias;
    inline Word operator()(const Word& x)const{
        Word y=bias;
        for(int i=0;i<4;++i){
            D c=0;
            for(int j=0;j<4-i;++j){
                c+=D(x[i])*scale[j]+y[i+j];y[i+j]=U(c);c>>=64;
            }
        }
        return y;
    }
};
static inline int first(const Word& y,int from){
    for(int j=from/64;j<4;++j){
        D x=y[j];
        if(j+1<4)x|=D(y[j+1])<<64;
        U h=U(x&(x>>1)&(x>>2));
        if(h)return j*64+__builtin_ctzll(h);
    }
    return narrow;
}
struct Search{
    int v,arcs,limit;
    bool fast;
    Map advance[narrow];
    Z modulo=Z(1)<<K, mask=modulo-1, maskbig, inv;
    Z table[K/8][256];
    using Index=std::array<U,K/64>;
    Index q{},bestq{},farq{};
    U nodes=0,longchecks=0,accepted_prefixes=0;
    int maxdepth=0,maxp=-1;
    inline int bit(int i)const{return int((q[i/64]>>(i%64))&1);}
    void showword(const Index& i)const{
        int k=K/64-1;
        while(k&&i[k]==0)--k;
        std::printf("%llx",1ULL*i[k]);
        for(--k;k>=0;--k)std::printf("%016llx",1ULL*i[k]);
    }
    Word setup(){
        Z g=3, big=modulo<<v, l=205%(Z(1)<<v);
        maskbig=big-1;
        require(mpz_invert(inv.get_mpz_t(),Z(205).get_mpz_t(),modulo.get_mpz_t()));
        for(int k=0;k<v;++k)g=g*g&maskbig;
        Word initial=pack(((205*g)&maskbig)>>v);
        Z h=g;
        for(auto& f:advance){
            f={pack(h),pack(((h-1)*l)>>v)};
            h=h*h&maskbig;
        }
        for(auto& row:table){
            Z x=1;
            for(auto& z:row){z=x;x=x*g&maskbig;}
            g=x;
        }
        return initial;
    }
    int exact(){
        ++longchecks;
        Z x=205;
        for(int i=0;i<K/8;++i){
            U b=(q[i/8]>>(8*(i%8)))&255;
            if(b)x=x*table[i][b]&maskbig;
        }
        x>>=v;
        int best=-1;
        for(int w=v;;++w){
            Z r=x&(x>>1)&(x>>2);
            if(!r){
                std::printf("Unresolved v=%d q=0x",w);
                showword(q);std::printf("\n");std::fflush(stdout);std::abort();
            }
            int p=int(mpz_scan1(r.get_mpz_t(),0));
            best=std::max(best,p);
            if(v<group||p<=w)return best;
            x=(x+((x*x*inv)<<(w-1)))&mask;
        }
    }
    inline int position(const Word& y,int from){
        int p=fast && from<=group?first(y,from):narrow;
        return p==narrow ? exact() : p;
    }
    // The open Farey interval has endpoint denominators b,d.
    // r counts cyclic changes divided by two.  n bits have been read.
    void visit(int n,int b,int d,int r,int p,const Word& y){
        if(p<n)return;
        ++nodes;
        if(n>maxdepth){maxdepth=n;farq=q;}
        if(n==limit)return;
        // If b+d=n the next digit refines this interval into two cells.
        bool split=b+d==n;
        const int prev=bit(n-b), next=bit(n-d);
        int r0=r+int(prev&&next), r1=r+int(!prev&&!next);
        // In a split cell one neighbour is index zero, whose bit is 1.
        int s0=split?r+prev:r0;
        if(p>n){
            if(!split){
                if(r0<=arcs)visit(n+1,b,d,r0,p,y);
            }else{
                if(s0<=arcs)visit(n+1,b,n,s0,p,y);
                if(r+next<=arcs)visit(n+1,n,d,r+next,p,y);
            }
        }
        if(!split && r1>arcs)return;
        U m=U(1)<<(n%64);
        q[n/64]|=m;
        Word y1{};
        if(n<=group&&fast)y1=advance[n](y);
        int p1=position(y1,n);
        ++accepted_prefixes;
        if(p1>maxp){maxp=p1;bestq=q;}
        if(p1>n){
            if(!split){
                visit(n+1,b,d,r1,p1,y1);
            }else{
                visit(n+1,b,n,r,p1,y1);
                visit(n+1,n,d,r,p1,y1);
            }
        }
        q[n/64]^=m;
    }
    void run(int z,int lim,bool quick,int len){
        auto start=std::chrono::steady_clock::now();
        v=z;arcs=lim;fast=quick;limit=len;
        q[0]=1;
        Word x=setup();
        int p=position(x,0);
        maxp=p;bestq=q;
        accepted_prefixes=1;
        visit(1,1,1,0,p,x);
        double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::printf("arcs=%d v=%d fast=%d limit=%d nodes=%llu tested=%llu full=%llu n=%d prefix=",
                    arcs,v,int(fast),limit,1ULL*nodes,1ULL*accepted_prefixes,1ULL*longchecks,maxdepth);
        showword(farq);
        std::printf(" p=%d q=",maxp);
        showword(bestq);
        std::printf(" seconds=%.3f\n",elapsed);
        std::fflush(stdout);
    }
};
int main(int argc,char**argv){
    if(argc<4||argc>6){
        std::fprintf(stderr,"Usage: rotation ARCS MIN_V MAX_V [FAST=1] [LIMIT=768]\n");
        return 2;
    }
    int arcs=std::atoi(argv[1]),lo=std::atoi(argv[2]),hi=std::atoi(argv[3]);
    int n=argc==6?std::atoi(argv[5]):K;
    if(arcs<1||arcs>2||lo<1||hi>group||lo>hi||n<1||n>K)return 2;
    for(int v=lo;v<=hi;++v){
        auto x=std::make_unique<Search>();
        x->run(v,arcs,argc==4||std::atoi(argv[4])!=0,n);
    }
}
