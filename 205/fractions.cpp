// Ruling out short rational descriptions of the binary digits of the exponent.
// See fractions.md.  c++ -std=c++17 -O3 fractions.cpp -lgmpxx -lgmp -o fractions
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>
#include <gmpxx.h>

using S = std::int64_t;
using U = std::uint64_t;
using D = unsigned __int128;
using Z = mpz_class;
constexpr int K=512, threshold=125;
static_assert(sizeof(long)==8 && GMP_NUMB_BITS==64);
static void require(bool b){ if(!b)std::abort(); }
static D low(const Z& a){
    return D(mpz_getlimbn(a.get_mpz_t(),0)) | (D(mpz_getlimbn(a.get_mpz_t(),1))<<64);
}
static Z invz(const Z& a,const Z& m){
    Z b;
    require(mpz_invert(b.get_mpz_t(),a.get_mpz_t(),m.get_mpz_t()));
    return b;
}
static D inv(U a){
    // (3*a) XOR 2 gives five correct low bits of the inverse for odd a.
    D x=(3*a)^2;
    for(int j=0;j<5;++j) x*=2-x*a;
    return x;
}
static int bits(U x){return 64-__builtin_clzll(x);}
template<class T> static T hits(T x){return x&(x>>1)&(x>>2);}
static D shift(D x,int r){return r>=128?D(0):x<<r;}
static D mask(int n){return n>=128?~D(0):(D(1)<<n)-1;}
struct Max {
    S a=0;
    U d=0,w=0;
    int p=-1,e=0;
    void add(int at,S aa,U dd,int ee=0,U ww=0){
        if(at>p){a=aa;d=dd;p=at;e=ee;w=ww;}
    }
    void show(const char* label) const{
        std::printf(" %s=%d,%lld,%llu,%d,%llu",label,p,(long long)a,1ULL*d,e,1ULL*w);
    }
};
struct Trial{
    int H,h,v;
    bool fast;
    U cap;
    Z mod=Z(1)<<K,maskK=mod-1,maskBig,inv205=invz(205,mod);
    Z powtab[64][256],g;
    D start,step,add,lowpart;
    std::array<D,8> coeff{}, row{};
    std::vector<D> small_inv;
    U seeds=0,pairs=0,ends=0,full=0;
    Max infinite,finite;
    double elapsed=0;
    // For a fixed v, Y_v(t+2) = step*Y_v(t) + add.
    void init(){
        Z big=mod<<v;
        maskBig=big-1;
        g=3;
        for(int i=0;i<v;++i)g=(g*g)&maskBig;
        Z a=(g*g)&maskBig, l=205%(Z(1)<<v);
        lowpart=low(l);
        start=low(((205*g)&maskBig)>>v);
        step=low(a);
        add=low(((a-1)*l)>>v);
        Z pow=g;
        for(auto& chunk:powtab){
            Z x=1;
            for(auto& value:chunk){
                value=x; x=x*pow&maskBig;
            }
            pow=x;
        }
        small_inv.resize(U(1)<<(H/2));
        for(U i=1;i<small_inv.size();i+=2){
            small_inv[i]=inv(i);require(i*small_inv[i]==1);
        }
    }
    // Coefficients for the first 7 binomial terms in the exponent increment.
    void binomial(){
        int j=h+v;
        Z x=g;
        for(int i=0;i<h;++i)x=x*x&maskBig;
        D c=low((x-1)>>(j+2)), power=1;
        require(c&1);
        for(int i=1,factorial=1;i<=7;++i){
            factorial*=i;
            const int order=__builtin_ctz(factorial);
            power*=c;
            coeff[i]=shift(power*inv(factorial>>order),2+(j+2)*(i-1)-order);
        }
    }
    int exact(S a,U d,int e,U w){
        ++full;
        Z q=(invz(Z((unsigned long)d),mod)*(long)a)&maskK;
        if(e)q=(q&((Z(1)<<e)-1))+(Z((unsigned long)w)<<e);
        Z y=205;
        for(int i=0;i<K/8;++i){
            U val=mpz_getlimbn(q.get_mpz_t(),i/8);
            unsigned digit=(val>>(8*(i%8)))&255;
            if(digit)y=y*powtab[i][digit]&maskBig;
        }
        y>>=v;
        int hi=-1;
        for(int k=v;;++k){
            Z r=y&(y>>1)&(y>>2);
            if(r==0){
                std::fprintf(stderr,"unresolved v=%d a=%lld d=%llu e=%d w=%llu\n",
                             k,(long long)a,1ULL*d,e,1ULL*w);
                std::abort();
            }
            int p=int(mpz_scan1(r.get_mpz_t(),0));
            hi=std::max(hi,p);
            if(v<threshold || p<=k)return hi;
            y=(y+((y*y*inv205)<<(k-1)))&maskK;
        }
    }
    inline int position(D u,S a,U d,int e,U w){
        if(!fast)return exact(a,d,e,w);
        U x=U(u);
        U y=U(row[0])+x*(U(row[1])+(x-1)*(U(row[2])+(x-2)*U(row[3])));
        // Since h>=15, v>=1, the fourth term is zero modulo 2^56.
        U r=hits(y&((U(1)<<56)-1));
        if(r)return h+__builtin_ctzll(r);
        D f=row[7];
        for(int j=6;j>=0;--j)f=row[j]+(u-j)*f;
        require(((U(f)^y)&((U(1)<<56)-1))==0);
        D all=hits(f<<h);
        if(U(all))return __builtin_ctzll(U(all));
        if(U(all>>64))return 64+__builtin_ctzll(U(all>>64));
        return exact(a,d,e,w);
    }
    inline void inspect(S a,U d,D u){
        ++pairs;
        int p=position(u,a,d,0,0);
        infinite.add(p,a,d);
        if(p<43-(H-2)/2)return;
        const int L=(H-bits(a>0?U(a):U(-a))-bits(d))/2;
        // A possible n-bit odd part has form (s mod 2^e)+2^e*w,
        // e=n-l, 0<=l<=L; skip known short q and leading zeroes.
        for(int e=43-L;e<=p;++e){
            const int len=e-h;
            require(len>0);
            U from=e<=42?(U(1)<<(42-e)):U(len<=128 && ((u>>(len-1))&1)==0);
            D prefix=u&mask(len);
            for(U w=from;w<(U(1)<<L);++w){
                ++ends;
                int b=position(prefix+shift(D(w),len),a,d,e,w);
                finite.add(b,a,d,e,w);
            }
        }
    }
    void scan(int height,int vv,U bound,bool usefast){
        auto before=std::chrono::steady_clock::now();
        H=height;v=vv;cap=bound;fast=usefast;
        init();
        for(h=H/2;h<H;++h){
            const S top=S(1)<<h, mid=top/2;
            if(h>H/2 && cap<U(mid))break;
            binomial();
            const U mask_h=U(top-1);
            const U limit=std::min(cap+1,U(1)<<std::min(h,H-h));
            D y=start;
            for(S t=1;t<top;t+=2,y=step*y+add){
                if(hits(U(y))&mask_h)continue;
                ++seeds;
                row[0]=y>>h;
                D x=lowpart+(y<<v);
                for(int j=1;j<=7;++j)row[j]=x*coeff[j];
                U tinv=U(inv(t));
                for(U i=1;i<limit;i+=2){
                    // The denominator is i, a=t*i modulo 2^h.
                    S a=S((t*i)&mask_h);
                    S r=-S((t*i)>>h);
                    if((h==H/2 || a>=mid) && U(a)<=cap)
                        inspect(a,i,D(r)*small_inv[i]);
                    if((h==H/2 || a<mid) && U(top-a)<=cap)
                        inspect(a-top,i,D(r-1)*small_inv[i]);
                    if(h==H/2)continue;
                    // The numerator has magnitude i, d has exactly h bits.
                    U d=(tinv*i)&mask_h;
                    S z=S(i);
                    if(d<U(mid)){z=-z;d=U(top)-d;}
                    if(d>cap)continue;
                    S r2=(z-t*S(d))/top;
                    inspect(z,d,D(r2)*inv(d));
                }
            }
        }
        elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-before).count();
    }
    void show(){
        std::printf("H=%d v=%d cap=%llu fast=%d seeds=%llu pairs=%llu ends=%llu full=%llu",
                    H,v,1ULL*cap,int(fast),1ULL*seeds,1ULL*pairs,1ULL*ends,1ULL*full);
        infinite.show("infinite");
        finite.show("finite");
        std::printf(" seconds=%.3f\n",elapsed);
        std::fflush(stdout);
    }
};
int main(int argc,char**argv){
    if(argc<4||argc>6){
        std::fprintf(stderr,"Usage: fractions H V_MIN V_MAX [CAP=2^H-1] [FAST=1]\n");
        return 2;
    }
    int H=std::atoi(argv[1]),lo=std::atoi(argv[2]),hi=std::atoi(argv[3]);
    if(H<30||H>32||lo<1||hi>threshold||lo>hi)return 2;
    U cap=argc>=5?std::strtoull(argv[4],nullptr,10):(U(1)<<H)-1;
    if(!cap||cap>=(U(1)<<H))return 2;
    for(int v=lo;v<=hi;++v){
        auto t=std::make_unique<Trial>();
        t->scan(H,v,cap,argc==5 || argc==4 || std::atoi(argv[5])!=0);
        t->show();
    }
}
