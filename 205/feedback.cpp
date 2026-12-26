// Binary linear recurrences for the odd part q of a putative exponent.
// c++ -std=c++17 -O3 feedback.cpp -lgmpxx -lgmp -o feedback
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>
#include <gmpxx.h>

using U=std::uint64_t;
using D=unsigned __int128;
using Z=mpz_class;
constexpr int W=512, min_n=43, last_v=125;
static_assert(sizeof(unsigned long)==8 && GMP_NUMB_BITS==64);
static void check(bool b){if(!b)std::abort();}
static D low(const Z& x){
    return D(mpz_getlimbn(x.get_mpz_t(),0)) | D(mpz_getlimbn(x.get_mpz_t(),1))<<64;
}
static D mask(int n){return n>=128?~D(0):(D(1)<<n)-1;}
static D shift(D x,int n){return n>=128?D(0):x<<n;}
template<typename T> static T hits(T x){return x&(x>>1)&(x>>2);}
static int first(D r){
    return U(r)?__builtin_ctzll(U(r)):64+__builtin_ctzll(U(r>>64));
}
struct Record {
    int at=-1, at_v=-1, cut=0;
    U taps=0,seed=0,top=0;
    void add(int p,int v,U r,U t,int n=0,U w=0){
        if(p>at){at=p;at_v=v;taps=r;seed=t;cut=n;top=w;}
    }
    void show(const char* name)const {
        std::printf(" %s=%d,%d,%llu,%llu,%d,%llu",name,at,at_v,1ULL*taps,1ULL*seed,cut,1ULL*top);
    }
};
struct Wide { // modulo 2^192
    U a=0,b=0,c=0;
    static Wide from(const Z& x){
        return {U(mpz_getlimbn(x.get_mpz_t(),0)),U(mpz_getlimbn(x.get_mpz_t(),1)),
                U(mpz_getlimbn(x.get_mpz_t(),2))};
    }
    Wide apply(Wide m,Wide z) const {
        D r=D(a)*m.a+z.a;
        D s=D(b)*m.a+z.b+(r>>64);
        D w=D(a)*m.b+U(s);
        return {U(r),U(w),c*m.a+a*m.c+b*m.b+z.c+U(s>>64)+U(w>>64)};
    }
};
struct Seed { unsigned q; std::uint32_t base,linear,quadratic; };
struct Trial {
    // k is the highest coefficient index in the relation. The last
    // 'extra' digits need not obey it, and 'minimum' is the shortest cut.
    int k,v,extra,minimum;
    U cap;
    bool fast;
    Z M=Z(1)<<W, Q,inv205, generator;
    D tab[16][256],theta;
    Wide coeff_a[24][256],coeff_b[24][256];
    U residue;
    Record infinite,finite;
    U tested=0, words=0, full=0, wide=0;
    std::vector<Seed> seeds;

    // tab[i][j] = (3^(2^v * j * 256^i)-1)/2^v mod 2^128
    D value(D q,int blocks=16)const{
        D g=0;
        for(int i=0;i<blocks;++i){
            D w=tab[i][U(q)&255];
            g+=w+((g*w)<<v);
            q>>=8;
        }
        return (205ULL>>std::min(v,8))+205*g;
    }
    void prepare(){
        Q=M<<v;
        Z c=205;
        check(mpz_invert(inv205.get_mpz_t(),c.get_mpz_t(),M.get_mpz_t()));
        residue=205UL%(1UL<<std::min(v,8));
        generator=3;
        for(int i=0;i<v;++i)generator=generator*generator%Q;
        Z a=generator;
        for(int i=0;i<24;++i){
            Z b=1;
            for(int j=0;j<256;++j){
                if(i<16)tab[i][j]=low((b-1)>>v);
                coeff_a[i][j]=Wide::from(b);
                coeff_b[i][j]=Wide::from(((b-1)>>v)*205);
                b=b*a%Q;
            }
            a=b;
        }
        // theta = log(-3) (2-adically), mod 2^128. Squaring from s=1.
        theta=4;
        for(int s=1;s<128;++s)theta+=(theta*theta)<<(s-1);
        D scale=tab[k/8][1u<<(k%8)];
        // Keep v+k+32 bits before dividing by 2^(v+k).
        U c1=U(scale>>k);
        for(unsigned t=1;t<(1u<<k);t+=2){
            U y=U(value(t,3));
            if(hits(y)&((U(1)<<k)-1))continue;
            U x=residue+U(shift(y,v));
            U c2=U(shift(c1*c1,v+k-1));
            seeds.push_back({t,std::uint32_t(y>>k),std::uint32_t(x*c1),std::uint32_t(x*c2)});
        }
    }
    // taps bit i multiplies the digit k-i positions back.
    D sequence(U taps,U t)const {
        D z=t;
        for(int j=k;j<128;++j)
            z|=D(__builtin_parityll(U(z>>(j-k))&taps))<<j;
        return z;
    }
    Z stream(U taps,U t)const{
        Z a((unsigned long)t);
        U state=t;
        for(int j=k;j<W;++j){
            U bit=__builtin_parityll(state&taps);
            if(bit)mpz_setbit(a.get_mpz_t(),j);
            state=(state>>1)|(bit<<(k-1));
        }
        return a;
    }
    int exact(U r,U t,int n,D q128=0,D y128=0,U w=0) {
        ++full;
        Z q=stream(r,t),y;
        if(n>0){mpz_fdiv_r_2exp(q.get_mpz_t(),q.get_mpz_t(),n);q+=Z((unsigned long)w)<<n;}
        mpz_powm(y.get_mpz_t(),generator.get_mpz_t(),q.get_mpz_t(),Q.get_mpz_t());
        y=(y*205%Q)>>v;
        if(fast){check(low(q)==q128);check(low(y)==y128);}
        int p=-1;
        for(int u=v;;++u){
            Z bits=y&(y>>1)&(y>>2);
            if(bits==0){
                std::fprintf(stderr,"unresolved k=%d v=%d taps=%llu seed=%llu cut=%d\n",
                    k,u,1ULL*r,1ULL*t,n);
                std::abort();
            }
            int b=int(mpz_scan1(bits.get_mpz_t(),0));
            if(n)finite.add(b,u,r,t,n,w);
            else if(b>=minimum)infinite.add(b,u,r,t);
            p=std::max(p,b);
            if(v<last_v||b<=u)break;
            y=(y+((y*y*inv205)<<(u-1)))&(M-1);
        }
        return p;
    }
    int medium(U r,U t,int n,D q,D y,U w=0){
        ++wide;
        // Recover bits 128..191 only when the lower 128 bits did not decide.
        U h=0;
        if(!n||n>128){
            U state=U(q>>(128-k));
            for(int i=0;i<64;++i){
                U bit=__builtin_parityll(r&state);
                h|=bit<<i;
                state=(state>>1)|(bit<<(k-1));
            }
            if(n>128&&n<192)h&=(U(1)<<(n-128))-1;
        }
        if(n&&w){
            if(n<=128)h=n<=64 ? 0 : (w>>(128-n));
            else if(n<192)h|=w<<(n-128);
        }
        Wide a{};
        D x=q;
        for(int i=0;i<16;++i,x>>=8){
            U d=U(x)&255;
            a=a.apply(coeff_a[i][d],coeff_b[i][d]);
        }
        for(int i=16;h;++i,h>>=8){
            U d=h&255;
            a=a.apply(coeff_a[i][d],coeff_b[i][d]);
        }
        a=a.apply({1,0,0},{205UL>>std::min(v,8),0,0});
        check((D(a.a)|(D(a.b)<<64))==y);
        int p=-1;
        U increment=U((y>>2)*(y>>2))*U(low(inv205));
        for(int u=v;;++u){
            D bits=hits((D(a.c)<<2)|(a.b>>62));
            if(!bits)return exact(r,t,n,q,y,w);
            int b=126+first(bits);
            if(n)finite.add(b,u,r,t,n,w);
            else if(b>=minimum)infinite.add(b,u,r,t);
            p=std::max(p,b);
            if(v<last_v||b<=u)break;
            a.c+=increment<<(u-last_v);
        }
        return p;
    }
    void slow(U r,U t){
        int p=exact(r,t,0);
        check(p>=k);
        if(p<minimum)return;
        ++tested;
        Z s=stream(r,t);
        for(int n=minimum;n<=p;++n){
            for(U w=(U(1)<<extra)/2;w<(U(1)<<extra);++w){
                if(extra ? ((w&1)==mpz_tstbit(s.get_mpz_t(),n))
                         : !mpz_tstbit(s.get_mpz_t(),n-1))continue;
                ++words;
                check(exact(r,t,n,0,0,w)>=n || v==last_v);
            }
        }
    }
    void extended(U r,U t,D q,D y,int p,D coeff,D coeff2){
        Z s;
        if(p>=128)s=stream(r,t);
        for(int n=minimum;n<=p;++n){
            U bit=n>=128?U(mpz_tstbit(s.get_mpz_t(),n)):U(q>>n)&1;
            U begin=U(1)<<(extra-1),end=U(1)<<extra;
            if((begin&1)==bit)++begin;
            D l=q&mask(n);
            for(U w=begin;w<end;w+=2){
                ++words;
                D u=l+shift(w,n),d=u-q;
                D yy=n>=41?y+coeff*d+coeff2*(d*d):value(u);
                D bits=hits(yy);
                if(bits)finite.add(first(bits),v,r,t,n,w);
                else medium(r,t,n,u,yy,w);
            }
        }
    }
    void finish(U r,U t,D q){
        ++tested;
        D y=value(q);
        D run=hits(y);
        int p=run?first(run):medium(r,t,0,q,y);
        check(p>=minimum);
        if(run)infinite.add(p,v,r,t);
        D coeff=(residue+(y<<v))*theta;
        D coeff2=(coeff*theta)<<(v-1);
        if(extra){extended(r,t,q,y,p,coeff,coeff2);return;}
        D scan=q & mask(p) & ~mask(min_n-1);
        while(scan){
            int n=first(scan)+1;
            scan&=scan-1;
            ++words;
            D d=q & ~mask(n);
            D yy=y-coeff*d+coeff2*(d*d);
            D bits=hits(yy);
            if(bits)finite.add(first(bits),v,r,t,n);
            else medium(r,t,n,q&mask(n),yy);
        }
        if(p>=129){
            Z s=stream(r,t);
            for(int n=129;n<=p;++n)if(mpz_tstbit(s.get_mpz_t(),n-1)){
                ++words;
                medium(r,t,n,q,y);
            }
        }
    }
    void run(int order,int total,int vv,U limit,bool use_fast){
        auto start=std::chrono::steady_clock::now();
        k=order;v=vv;cap=limit;fast=use_fast;extra=total-k;minimum=min_n-extra;
        prepare();
        int w=k/2;
        std::vector<D> left(U(1)<<w),right(U(1)<<(k-w));
        for(U r=0;r<cap&&!seeds.empty();++r){
            if(!fast){
                for(const auto& e:seeds)slow(r,e.q);
                continue;
            }
            int s=0;
            for(auto& list:{&left,&right}){
                for(std::size_t i=1;i<list->size();i*=2){
                    auto z=sequence(r,U(1)<<s++);
                    for(std::size_t j=0;j<i;++j)(*list)[i+j]=(*list)[j]^z;
                }
            }
            for(const auto& e:seeds){
                D q=left[e.q&((1u<<w)-1)]^right[e.q>>w];
                if(k>=14){
                    std::uint32_t u=std::uint32_t(q>>k);
                    std::uint32_t b=e.base+u*(e.linear+e.quadratic*(u-1));
                    if(hits(b)&((1u<<(minimum-k))-1))continue;
                }else if(hits(U(value(q,6)))&((U(1)<<minimum)-1))continue;
                finish(r,e.q,q);
            }
        }
        auto secs=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::printf("k=%d h=%d v=%d cap=%llu fast=%d seeds=%llu pairs=%llu reach=%llu words=%llu wide=%llu full=%llu",
            total,k,v,1ULL*cap,int(fast),1ULL*seeds.size(),1ULL*cap*seeds.size(),
            1ULL*tested,1ULL*words,1ULL*wide,1ULL*full);
        infinite.show("infinite");finite.show("finite");
        std::printf(" seconds=%.3f\n",secs);std::fflush(stdout);
    }
};
int main(int argc,char**argv){
    if(argc<4||argc>7)return 2;
    int k=std::atoi(argv[1]),lo=std::atoi(argv[2]),hi=std::atoi(argv[3]);
    if(k<14||k>20||lo<1||hi<lo||hi>last_v)return 2;
    U limit=argc>=5?std::strtoull(argv[4],nullptr,10):U(1)<<k;
    if(limit==0||limit>(U(1)<<k))return 2;
    bool fast=argc<6||std::atoi(argv[5])!=0;
    int start=argc==7?std::atoi(argv[6]):1;
    if(start<1||start>k)return 2;
    for(int v=lo;v<=hi;++v)for(int h=k;h>=start;--h)
        std::make_unique<Trial>()->run(h,k,v,std::min(U(1)<<h,limit),fast);
}
