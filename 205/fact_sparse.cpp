// Sparse signed positions of j, with exponents j!, binom(2j,j), Catalan(j).
// c++ -O3 -std=c++17 fact_sparse.cpp -lgmpxx -lgmp -o fact_sparse
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <gmpxx.h>
using U=std::uint64_t;
using Z=mpz_class;
using D=unsigned __int128;
using Poly=std::vector<Z>;
constexpr int K=512,N=8;
static_assert(sizeof(unsigned long)==8 && GMP_NUMB_BITS==64);
static void check(bool x){ if(!x) std::abort(); }
static Z mod=Z(1)<<K,mask=mod-1;
static U bottom(const Z& x){return mpz_getlimbn(x.get_mpz_t(),0);}
static Z inv(const Z& x) {
    Z t;
    check(mpz_invert(t.get_mpz_t(),x.get_mpz_t(),mod.get_mpz_t()));
    return t;
}
static U inv64(U x){
    U y=1;
    for(int i=0;i<6;++i)y*=2-x*y;
    return y;
}
static U sh(U x,int a){return a>=64?0:(x<<a);}
static Poly product(const Poly& p,const Poly& q){
    Poly r(std::min<size_t>(K,p.size()+q.size()-1));
    for(size_t i=0;i<p.size();++i)
        for(size_t j=0;j<q.size() && j+i<r.size();++j) r[i+j]+=p[i]*q[j];
    for(Z& x:r)x&=mask;
    while(r.size()>1 && r.back()==0)r.pop_back();
    return r;
}
static Poly pol[K];
static U poly64[64][22];
static D poly128[128][43],step128[129][16][256];
static Z stable;
static D low128(const Z& x){return D(bottom(x))|(D(mpz_getlimbn(x.get_mpz_t(),1))<<64);}
static D sh(D x,int a){return a>=128?0:(x<<a);}
static D inv128(D x){D y=inv64(U(x));return y*(2-x*y);}
static std::uint16_t tab[16][16384];
static Z eval(int e,Z z){
    const auto& w=pol[std::min(e,K-1)];
    z&=mask;
    Z y=0;
    for(int i=int(w.size())-1;i>=0;--i)y=(y*z+w[i])&mask;
    return y;
}
static U eval64(int e,U z){
    U* p=poly64[std::min(e,63)];
    if(!z)return p[0];
    int d=std::min(21,63/(1+__builtin_ctzll(z)));
    U y=p[d];
    for(int i=d;i>0;--i)y=y*z+p[i-1];
    return y;
}
static D eval128(int e,D z){
    D* p=poly128[std::min(e,127)];
    if(!z)return p[0];
    int t=U(z)?__builtin_ctzll(U(z)):64+__builtin_ctzll(U(z>>64));
    int d=std::min(42,127/(1+t));
    D y=p[d];
    for(int i=d;i>0;--i)y=y*z+p[i-1];
    return y;
}
static void prepare(){
    // G_1(z)=1+2z;  G_(a+1)(z)=G_a(2z)G_a(2z+1).
    Poly g{1,2};
    pol[0]=Poly{1};
    for(int a=1;a<K;++a){
        pol[a]=product(pol[a-1],g);
        Poly x=g,y(g.size());
        for(int j=0;j<int(g.size());++j){
            Z u=1;
            for(int i=0;i<=j;++i){
                y[i]+=u*g[j];
                u=u*(j-i)/(i+1);
            }
            x[j]=(g[j]<<j)&mask;
        }
        for(int j=0;j<int(g.size());++j)y[j]=(y[j]<<j)&mask;
        g=product(x,y);
    }
    check(g==Poly{1});
    for(int e=0;e<64;++e)
        for(int j=0;j<22 && j<int(pol[e].size());++j)
            poly64[e][j]=bottom(pol[e][j]);
    for(int e=0;e<16;++e)
        for(int i=0;i<16384;++i)tab[e][i]=std::uint16_t(eval64(e,4*i));
    for(int e=0;e<128;++e)
        for(int j=0;j<43 && j<int(pol[e].size());++j)
            poly128[e][j]=low128(pol[e][j]);
    Z t=9,big=(Z(1)<<256)-1;
    for(int v=1;v<=128;++v){
        Z b=t;
        for(int j=0;j<16;++j){
            Z z=1;
            for(int i=0;i<256;++i){
                step128[v][j][i]=low128((z-1)>>v);
                z=(z*b)&big;
            }
            b=z;
        }
        t=(t*t)&big;
    }
    t=9;
    for(int i=1;i<K;++i)t=(t*t)&((mod<<K)-1);
    stable=(t-1)>>K;
}

struct Search{
    int r=0,sg[N]{},gap[N]{},e[N]{};
    int v=0, minusOne=0;
    char mode='F';
    bool fast=true;
    U count[N+1]{},wide=0;
    int mx[N+1]{},best=-1,signRec[N]{},gapRec[N]{};
    void parameters(){
        // d_i=K+2 means that no upper bound has yet been imposed.
        e[0]=gap[0];
        int bits=0;
        for(int i=0;i<r;++i){
            if(i)e[i]=e[i-1]+gap[i];
            bits+=sg[i]>0?1:gap[i+1]-1;
        }
        minusOne=e[0]?0:(sg[0]>0?1:e[1]); // valuation of j+1
        if(mode=='F'){
            v=K;
            if(e[r-1]<12){
                int n=0;
                for(int i=0;i<r;++i)n+=sg[i]*(1<<e[i]);
                check(n>0 && __builtin_popcount(unsigned(n))==bits);
                v=std::min(K,n-bits);
            }
        }else v=std::min(K,bits-(mode=='C'?minusOne:0));
        check(v>=0);
    }
    template<int W,class Word> Word val(int j,Word z) const {
        static_assert(W==16 || W==64 || W==128);
        if constexpr(W==16)return tab[std::min(15,j)][(z>>2)&16383];
        if constexpr(W==128)return eval128(j,z);
        return eval64(j,U(z));
    }
    // Calculate either Q(n) or Q(2n)/Q(n)^2, dividing by the odd
    // part of n+1 as well in mode C. All division is by odd factors.
    template<int W,class Word=U> int quick() const {
        Word a=1,b=1,c=0,next=1,factor=1;
        for(int i=r-1;i>=0;--i){
            const bool neg=sg[i]<0;
            if(!i && mode=='C'){
                if(e[0])factor=1+sh(c+sg[i],gap[i]);
                else if(neg)factor=next;
                else factor=r==1?1:1+sh(next,gap[1]-1);
            }
            Word z=neg?-c:c;
            Word lin=neg?next:c+1;
            Word d=val<W>(e[i],z)*lin;
            if(neg&&e[i])d=-d;
            Word h=1;
            if(mode!='F'){
                h=val<W>(e[i]+1,z)*lin;
                if(neg)h=-h;
                d=d*d;
            }
            if(neg^(mode!='F')){ a*=h;b*=d; }
            else{ a*=d;b*=h; }
            next=c+sg[i];
            c=sh(next,gap[i]);
        }
        Word q=0,x=0;
        if constexpr(W==128)q=a*inv128(b*factor);
        else q=a*inv64(b*factor);
        int w=std::min(v,W);
        if(w>=W)x=q*Word(step128[w][0][1]);
        else{
            for(int j=0;j<W/8;++j){
                Word h=Word(step128[w][j][q&255]);
                x+=h+((h*x)<<w);
                q>>=8;
            }
        }
        Word y=205*x+(v>=8?0U:205U>>v);
        if constexpr(W==16)y&=65535;
        Word z=y&(y>>1)&(y>>2);
        if constexpr(W==128)if(z && !U(z)) return 64+__builtin_ctzll(U(z>>64));
        return z?__builtin_ctzll(U(z)):-1;
    }
    // Independent positive-argument evaluation including negative terms:
    // G_a(c-1) is evaluated directly, not by reflecting its argument.
    int exact(){
        ++wide;
        Z c=0,num=1,den=1,num2=1,den2=1;
        for(int i=r-1;i>=0;--i){
            if(sg[i]>0){
                num=(num*eval(e[i],c)*(c+1))&mask;
                if(mode!='F')num2=(num2*eval(e[i]+1,c)*(c+1))&mask;
            }else{
                check(c>0);
                Z h=c>>mpz_scan1(c.get_mpz_t(),0);
                den=(den*eval(e[i],c-1)*h)&mask;
                if(mode!='F')den2=(den2*eval(e[i]+1,c-1)*h)&mask;
            }
            c=(c+sg[i])<<gap[i];
        }
        Z q=(num*inv(den))&mask;
        if(mode!='F')q=(num2*inv(den2*q*q))&mask;
        if(mode=='C')q=(q*inv((c+1)>>minusOne))&mask;
        check((q&1)==1);
        Z b=3,x,t=q<<v,u=mod<<v;
        if(fast && v==K)x=(205*stable*q)&mask;
        else {
            mpz_powm(x.get_mpz_t(),b.get_mpz_t(),t.get_mpz_t(),u.get_mpz_t());
            x=((205*x)>>v)&mask;
        }
        Z z=x&(x>>1)&(x>>2);
        if(z==0){
            std::fprintf(stderr,"unresolved %c v=%d",mode,v);
            for(int i=0;i<r;++i)std::fprintf(stderr," (%d,%d)",sg[i],gap[i]);
            std::fprintf(stderr,"\n");std::abort();
        }
        return int(mpz_scan1(z.get_mpz_t(),0));
    }
    int test(){
        parameters();
        if(v==0)return 0;
        if(fast){
            int a=quick<16>();
            if(a>=0)return a;
            a=quick<64>();
            if(a>=0)return a;
            a=quick<128,D>();
            if(a>=0)return a;
        }
        return exact();
    }
    void walk(int depth,int lo,int last){
        int p=test();
        ++count[depth];mx[depth]=std::max(mx[depth],p);
        if(p>best){
            best=p;
            for(int i=0;i<r;++i){gapRec[i]=gap[i];signRec[i]=sg[i];}
        }
        if(depth==r)return;
        for(int i=0;i<r;++i)if(gap[i]==K+2){
            int first=std::max(i?2:0,lo+int(i<=last));
            for(int d=first;d<std::max(12,p+3);++d){
                gap[i]=d;walk(depth+1,d,i);
            }
            gap[i]=K+2;
        }
    }
    void run(){
        for(int a=0;a<(1<<(r-1));++a){
            for(int i=0;i<r;++i){
                sg[i]=(i==r-1 || ((a>>i)&1))?1:-1;
                gap[i]=K+2;
            }
            walk(0,0,-1);
        }
    }
};
int main(int argc,char**argv){
    if(argc<3||argc>4)return 2;
    int max=std::atoi(argv[1]);
    if(max<1 ||max>=N)return 2;
    prepare();
    for(int r=1;r<=max;++r){
        for(const char* ch=argv[2];*ch;++ch){
            check(*ch=='F'||*ch=='B'||*ch=='C');
            Search t;
            t.r=r;t.mode=*ch;t.fast=argc<4 ||std::atoi(argv[3])!=0;
            auto start=std::chrono::steady_clock::now();
            t.run();
            std::printf("mode=%c terms=%d fast=%d",*ch,r,int(t.fast));
            for(int i=0;i<=r;++i)
                std::printf(" level%d=%llu,%d",i,1ULL*t.count[i],t.mx[i]);
            std::printf(" best=%d gaps=",t.best);
            for(int i=0;i<r;++i)std::printf("%s%d:%d",i?",":"",t.signRec[i],t.gapRec[i]);
            std::printf(" exact=%llu seconds=%.3f\n",1ULL*t.wide,
                std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());
            std::fflush(stdout);
        }
    }
}
