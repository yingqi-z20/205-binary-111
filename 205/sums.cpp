// Sums of independent finite geometric series in powers of 2.
// Build with c++ -std=c++17 -O3 sums.cpp -lgmpxx -lgmp -o sums
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <gmpxx.h>
using Z=mpz_class;
using U=std::uint64_t;
using D=unsigned __int128;
constexpr int K=512, group=125, max_parts=3, depth_limit=4*max_parts;
static_assert(GMP_NUMB_BITS==64 && sizeof(unsigned long)==8);
static void require(bool ok){if(!ok) std::abort();}
constexpr int L=256;
using Word=std::array<U,L/64>;
static Word limbs(const Z& z){
    Word x{};
    for(unsigned r=0;r<x.size();++r)x[r]=mpz_getlimbn(z.get_mpz_t(),r);
    return x;
}
struct Map {
    Word scale,delta;
    Word apply(const Word& x) const {
        Word y=delta;
        for(int i=0;i<4;++i){
            D carry=0;
            for(int j=0;j<4-i;++j){
                carry+=D(x[i])*scale[j]+y[i+j];
                y[i+j]=U(carry); carry>>=64;
            }
        }
        return y;
    }
};
static int find_hit(const Word& y) {
    for(unsigned j=0;j<y.size();++j){
        D x=y[j];
        if(j+1<y.size())x|=D(y[j+1])<<64;
        U t=U(x&(x>>1)&(x>>2));
        if(t)return int(j*64)+__builtin_ctzll(t);
    }
    return L;
}
static Z inverse(const Z& x){
    Z a, M=Z(1)<<K;
    require(mpz_invert(a.get_mpz_t(),x.get_mpz_t(),M.get_mpz_t()));
    return a;
}

// sign * 2^b * (2^a-1) * (1 + 2^d + ... + 2^((r-1)d))
// a=0: width not chosen yet, use -1.  d=0: one copy for now.
// d>0 and r=0: use infinite series 1/(1-2^d) modulo 2^K.
struct Part {
    int sign,b,a,d,r;
    Z value(const Z* inv) const {
        Z out=a?(Z(1)<<a)-1:Z(-1);
        if(d)out*=inv[d];
        if(r)out*=1-(Z(1)<<(d*r));
        return (out*sign)<<b;
    }
    void show() const{
        std::fprintf(stderr," (%d, %d, %d, %d, %d)",sign,b,a,d,r);
    }
};
struct Stats {U nodes=0,exact=0; int maximum=-1;};
struct Test {
    const Z mask=(Z(1)<<K)-1,inv205=inverse(205);
    const Word inv_word=limbs(inv205);
    Z inv[K],big_mask,base;
    Map table[2][L][L];
    int v=0,limit=2;
    bool wide=true,negative=false,fast=true;
    Stats stats[depth_limit+1];
    Part terms[max_parts];
    Test(){
        for(int d=1;d<K;++d){
            inv[d]=inverse(1-(Z(1)<<d));
        }
    }
    void prepare(int val){
        v=val;
        big_mask=(Z(1)<<(v+K))-1;
        Z s=3, low=205%(Z(1)<<v);
        for(int i=0;i<v;++i)s=s*s&big_mask;
        base=s;
        if(!fast)return;
        Z modulus=Z(1)<<(v+L),mod=Z(1)<<L;
        // For d=0, use an integer increment. For d>0 its denominator is 1-2^d.
        // If d+e>=L the denominator has no effect on the retained digits.
        for(int d=0;d<L;++d){
            for(int neg=0;neg<=1;++neg){
                Z exponent=d?inv[d]:Z(1);
                if(neg)exponent=-exponent;
                exponent&=mod-1;
                Z h;
                mpz_powm(h.get_mpz_t(),s.get_mpz_t(),exponent.get_mpz_t(),modulus.get_mpz_t());
                for(int e=0;e<L-d;++e){
                    table[neg][d][e]={limbs(h),limbs(((h-1)*low)>>v)};
                    h=h*h%modulus;
                }
            }
        }
    }
    Word change(Word y,int sign,int e,int d=0) const{
        if(!fast||e>=L)return y;
        if(d+e>=L)d=0;
        return table[sign<0][d][e].apply(y);
    }
    // Add sign * 2^e * (2^a-1) / (1-2^d).
    Word part(Word y,int sign,int e,int a,int d) const{
        return change(change(y,-sign,e,d),sign,e+a,d);
    }
    int exact(const Word& low,int n,int depth){
        ++stats[depth].exact;
        Z q=0;
        for(int i=0;i<n;++i)q+=terms[i].value(inv);
        q&=mask;
        require(mpz_odd_p(q.get_mpz_t()));
        Z modulus=big_mask+1, value;
        mpz_powm(value.get_mpz_t(),base.get_mpz_t(),q.get_mpz_t(),modulus.get_mpz_t());
        Z x=(205*value)&big_mask;
        x>>=v;
        if(fast)require(limbs(x)==low);
        int ret=-1;
        for(int w=v;;++w){
            Z t=x&(x>>1)&(x>>2);
            if(!t){
                std::fprintf(stderr,"No hit at v=%d",w);
                for(int i=0;i<n;++i)terms[i].show();
                std::fprintf(stderr,"\n");
                std::abort();
            }
            int p=int(mpz_scan1(t.get_mpz_t(),0));
            ret=std::max(ret,p);
            if(v<group || p<=w)return ret;
            x=(x+((x*x*inv205)<<(w-1)))&mask;
        }
    }
    int position(const Word& y,int n,int depth){
        if(fast){
            int p=find_hit(y);
            if(p<L && (v<group || p<=v))return p;
            if(p<L){
                // Y_(j+1)-Y_j = 2^(j-1) Y_j^2 / 205.  For j>=125, Y_j
                // can be replaced by Y_125 on the right modulo 2^256.
                static_assert(group==125 && L==256);
                auto square=Map{y,{}}.apply(y);
                Word a=Map{inv_word,{}}.apply(square);
                Word step={0,a[0]<<60,(a[0]>>4)|(a[1]<<60),(a[1]>>4)|(a[2]<<60)};
                Word z=y;
                int best=p;
                for(int j=group;p<L;++j){
                    if(p<=j)return best;
                    D carry=0;
                    U bit=0;
                    for(int i=1;i<4;++i){
                        carry+=D(step[i])+z[i];
                        z[i]=U(carry);carry>>=64;
                        U next=step[i]>>63;
                        step[i]=(step[i]<<1)|bit;bit=next;
                    }
                    p=find_hit(z);
                    best=std::max(best,p);
                }
            }
        }
        return exact(y,n,depth);
    }
    // Choose events in order of (first affected bit, part index).
    // Undo each change after recursion. The first part starts at 0; all
    // other parts must start strictly above bit 0.
    void visit(int last,int who,const Word& y,int n,int depth){
        int p=position(y,n,depth);
        auto& s=stats[depth];
        ++s.nodes;
        s.maximum=std::max(s.maximum,p);
        for(int i=0;i<n;++i){
            const Part x=terms[i];
            const int begin=last+(i<who);
            if(!x.a){
                // -1 -> 2^a-1
                for(int e=std::max(x.b+1,begin);e<=p;++e){
                    terms[i].a=e-x.b;
                    visit(e,i,change(y,x.sign,e),n,depth+1);
                }
            }else if(!x.d){
                // 1 -> 1/(1-2^d); the change has order b+d.
                for(int e=std::max(x.b+x.a+int(wide),begin);e<=p;++e){
                    int d=e-x.b;
                    terms[i].d=d;
                    visit(e,i,part(y,x.sign,e,x.a,d),n,depth+1);
                }
            }else if(!x.r){
                // Remove all copies numbered r and higher.
                for(int r=std::max(2,(begin-x.b+x.d-1)/x.d);x.b+r*x.d<=p;++r){
                    int e=x.b+r*x.d;
                    terms[i].r=r;
                    visit(e,i,part(y,-x.sign,e,x.a,x.d),n,depth+1);
                }
            }
            terms[i]=x;
        }
        if(n<limit)for(int e=std::max(1,last);e<=p;++e){
            for(int sign=negative?-1:1;sign<=1;sign+=2){
                terms[n]={sign,e,wide?0:1,0,0};
                visit(e,n,change(y,wide?-sign:sign,e),n+1,depth+1);
            }
        }
    }
    void run(int w){
        prepare(w);
        for(int sign=negative?-1:1;sign<=1;sign+=2){
            terms[0]={sign,0,wide?0:1,0,0};
            visit(0,0,change(limbs(Z(205)>>v),wide?-sign:sign,0),1,1);
        }
    }
};
int main(int argc,char**argv){
    if(argc<4 || argc>7){
        std::fprintf(stderr,"Usage: sums PARTS WIDE SIGNED [V_MIN=1] [V_MAX=125] [FAST=1]\n");
        return 2;
    }
    auto x=std::make_unique<Test>();
    x->limit=std::atoi(argv[1]); x->wide=std::atoi(argv[2]); x->negative=std::atoi(argv[3]);
    int lo=argc>4?std::atoi(argv[4]):1,hi=argc>5?std::atoi(argv[5]):group;
    x->fast=argc<7 || std::atoi(argv[6])!=0;
    if(lo<1||hi<lo||hi>group||x->limit<1||x->limit>max_parts)return 2;
    auto start=std::chrono::steady_clock::now();
    for(int v=lo;v<=hi;++v)x->run(v);
    std::printf("parts=%d width=%s signed=%d v=%d..%d\n",x->limit,x->wide?"any":"one",
                int(x->negative),lo,hi);
    for(int i=1;i<=x->limit*(x->wide?4:3);++i){
        const auto& s=x->stats[i];
        std::printf("depth=%d nodes=%llu max=%d exact=%llu\n",i,1ULL*s.nodes,s.maximum,1ULL*s.exact);
    }
    std::printf("seconds=%.3f\n",
                std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());
}
