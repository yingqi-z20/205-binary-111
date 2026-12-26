// Restricted base-2^b digits of the odd part of m. Last digit may be truncated.
// c++ -std=c++17 -O3 alphabet.cpp -lgmpxx -lgmp -o alphabet
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <utility>
#include <vector>
#include <gmpxx.h>
using Z=mpz_class;
using U=std::uint64_t;
using Clock=std::chrono::steady_clock;
static_assert(GMP_NUMB_BITS==64 && sizeof(unsigned long)==8);
constexpr int K=4096, W=512, H=120;
static void require(bool test){if(!test)std::abort();}
static U low(const Z& z){return mpz_getlimbn(z.get_mpz_t(),0);}
static U chunk(const Z& x,int i){
    U a=mpz_getlimbn(x.get_mpz_t(),i/64),b=mpz_getlimbn(x.get_mpz_t(),i/64+1);
    return (a>>(i%64))|((b<<(63-i%64))<<1);
}
static U hit(U x){return x&(x>>1)&(x>>2);}
static void truncate_bits(Z& x,int k){mpz_fdiv_r_2exp(x.get_mpz_t(),x.get_mpz_t(),k);}
static int first(const Z& x,int off){
    Z r=x>>off;
    r&=r>>1; // r now has the start bits of all 11s
    r&=r>>1;
    return r==0 ? -1 : int(mpz_scan1(r.get_mpz_t(),0));
}
struct Result{
    U roots=0,alive=0,edges=0,ends=0,extra=0,wide=0,restart=0;
    int last=-1,maxlen=0,where=-1,far=-1;
    Z best=0,deep=0;
    void test(int p,int v,const Z& q){
        if(p<0){
            gmp_fprintf(stderr,"no triple v=%d q=%Zx\n",v,q.get_mpz_t());std::abort();
        }
        if(p>last){last=p;best=q;where=v;}
    }
    void retain(int n,int v,const Z& q){
        ++alive;
        if(n>maxlen){maxlen=n;deep=q;far=v;}
    }
    void show(const char *name) const{
        std::printf("%s roots=%llu alive=%llu edges=%llu ends=%llu extra=%llu wide=%llu restart=%llu ",
            name,1ULL*roots,1ULL*alive,1ULL*edges,1ULL*ends,1ULL*extra,1ULL*wide,1ULL*restart);
        gmp_printf("n=%d w=%d prefix=%Zx p=%d v=%d q=%Zx\n",maxlen,far,deep.get_mpz_t(),last,where,best.get_mpz_t());
        std::fflush(stdout);
    }
};
struct Step {Z full;U shortval;};
struct Search{
    int B,D,shift=0;
    bool split=false;
    std::vector<Z> c;
    std::vector<std::vector<Step>> tab;
    std::vector<Step> limit;
    Z unit;
    Result inf,finite;
    void setup(int b){
        B=b;D=1<<b;
        c.resize(K+1);c[1]=1;
        for(int i=1;i<K;++i){
            c[i+1]=c[i]+((c[i]*c[i])<<(i+1));truncate_bits(c[i+1],K);
        }
        unit=820*c[K];truncate_bits(unit,K);
        tab.resize(W+1);
        for(int t=1;t<=W;++t){
            auto& row=tab[t];row.resize(D);
            Z p=c[t],s=0;truncate_bits(p,W);
            for(int d=0;d<D;++d){
                row[d]={s,low(s)};
                s=s+p+((s*p)<<(t+2));truncate_bits(s,W);
            }
        }
        limit.resize(D);
        for(int d=0;d<D;++d){
            Z z=205*d*c[K];truncate_bits(z,W);limit[d]={z,low(z)};
        }
    }
    // v=0 denotes the limit Y_infinity(q); other v store 205*3^(2^v q).
    Z power(int v,const Z& q,int k) const{
        Z x=205;
        if(!v)x=unit*q;
        else{
            Z exponent=q<<v,mod=Z(1)<<(v+k);
            mpz_powm(x.get_mpz_t(),Z(3).get_mpz_t(),exponent.get_mpz_t(),mod.get_mpz_t());
            x*=205;
        }
        truncate_bits(x,v+k);return x;
    }
    Z seed(int v,const Z& q,int k) const{
        // v >= n+H-1, k=n+W. Only a few binomial terms are needed.
        int t=std::min(v,K);
        Z x=205,coeff=205;
        for(int j=1;j*(v+2)<v+k;++j){
            Z bin;
            mpz_bin_ui(bin.get_mpz_t(),q.get_mpz_t(),j);
            coeff*=c[t];truncate_bits(coeff,k);
            x+=(coeff*bin)<<(j*(v+2));
        }
        truncate_bits(x,v+k);return x;
    }
    static Z extend(const Z& x,int t,int left,const Step& d,bool inf){
        Z a;
        if(!inf){
            mpz_fdiv_r_2exp(a.get_mpz_t(),x.get_mpz_t(),left);
            a*=d.full;
        }else a=d.full;
        truncate_bits(a,left-2);
        Z y=x+(a<<(t+2));truncate_bits(y,t+left);return y;
    }
    void terminal(int v,int n,int k,const Z& q,int d,const Z& x,const Step& step,U hits,Result& res){
        ++res.ends;
        int p=-1;
        if(hits)p=n+int(__builtin_ctzll(hits));
        else{
            ++res.wide;
            Z y=extend(x,v+n,k-n,step,v==0);
            int r=first(y,n+v);
            if(r!=-1)p=n+r;
            else{
                ++res.restart;
                p=first(power(v,q+(Z(d)<<n),K),v);
            }
        }
        int v0=n+(n?B:B-shift)+H-1;
        if(p>res.last||p<0||(!v&&split&&p>v0)){
            Z u=q+(Z(d)<<n);
            res.test(p,v,u);
            if(!v&&split)for(int w=v0;w<p;++w){
                ++finite.extra;
                finite.test(first(power(w,u,K),w),w,u);
            }
        }
    }
    void walk(int v,int n,const Z& q,int a,int b,const Z& x,int k,Result& res){
        require(0<=n&&n+64<=k&&k<=K&&k-n<=W);
        int span=n?B:B-shift;
        U mask=(U(1)<<span)-1;
        if(v==0&&split){
            int lo=n==0?1:n+H-1;
            for(int w=lo;w<n+span+H-1;++w){
                ++finite.roots;
                int top=std::min(K,n+W);
                Z z=n==0?Z(205):seed(w,q,top);
                walk(w,n,q,a,b,z,top,finite);
            }
        }
        const int t=v+n;
        const auto& table=v?tab[std::min(W,t)]:limit;
        const U base=chunk(x,t),delta=v?4*low(x):4;
        auto digit=[&](int d){
            ++res.edges;
            U r=hit(base+delta*table[d].shortval);
            // If b is still free, all truncated digits already occur as
            // complete d's in this loop. Once both digits are fixed, test
            // every nonzero truncation that ends in a 1.
            if(d){
                terminal(v,n,k,q,d,x,table[d],r,res);
                if(b>=0){
                    int h=d;
                    while((h^=1<<(31-__builtin_clz(h)))!=0){
                        U u=hit(base+delta*table[h].shortval);
                        terminal(v,n,k,q,h,x,table[h],u,res);
                    }
                }
            }
            if(r&mask)return;
            int a1=n==0?(d<<shift):a,b1=(n && b<0 && d!=a1)?d:b;
            Z q1=q+(Z(d)<<n);
            res.retain(n+span,v,q1);
            int next=k;
            Z y;
            if(n+span+64>k){
                ++res.restart;next=std::min(K,n+span+W);
                if(n+span+64>next){
                    gmp_fprintf(stderr,"precision exhausted v=%d n=%d q=%Zx\n",v,n+span,q1.get_mpz_t());
                    std::abort();
                }
                y=power(v,q1,next);
            }else y=d?extend(x,t,k-n,table[d],v==0):x;
            walk(v,n+span,q1,a1,b1,y,next,res);
        };
        if(b<0){
            for(int d=n?0:1;d<(1<<span);d+=(n?1:2))digit(d);
        }else{
            digit(a);digit(b);
        }
    }
    void single(int v){
        Result& r=v?finite:inf;
        ++r.roots;
        walk(v,0,Z(0),-1,-1,v?Z(205):Z(0),W,r);
    }
};
int main(int argc,char**argv){
    if(argc<2||argc>5){
        std::fprintf(stderr,"Usage: alphabet B [SHIFT] [v_lo v_hi] (omit range for full grouped run)\n");
        return 2;
    }
    int b=std::atoi(argv[1]),lo=0,hi=0;
    if(argc>=4){lo=std::atoi(argv[argc-2]);hi=std::atoi(argv[argc-1]);}
    int shift=argc%2?std::atoi(argv[2]):0;
    if(b<9||b>13||lo<0||hi<lo||hi>K||shift<0||shift>=b)return 2;
    Search s;s.split=argc<4;s.shift=shift;
    auto start=Clock::now();s.setup(b);
    for(int v=lo;v<=hi;++v)s.single(v);
    std::printf("B=%d K=%d W=%d H=%d split=%d lo=%d hi=%d",b,K,W,H,int(s.split),lo,hi);
    if(shift)std::printf(" shift=%d",shift);
    std::printf("\n");
    if(!lo)s.inf.show("limit");
    if(hi||s.split)s.finite.show("finite");
    std::printf("seconds=%.3f\n",std::chrono::duration<double>(Clock::now()-start).count());
}
