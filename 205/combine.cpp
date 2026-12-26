// Joint restrictions modulo 2^P-1. See seed156.md.
// c++ -std=c++17 -O3 combine.cpp -lgmpxx -lgmp -o combine
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
#include <gmpxx.h>
#ifdef NDEBUG
#error Leave assertions enabled.
#endif
using namespace std;
using u64=unsigned long long;
using I=__uint128_t;
using Z=mpz_class;
constexpr u64 T72=581040, T108=33488640, T120=250925650800, T156=2157778612080, T180=143738356261500;
constexpr u64 anchor=34560, g156=65520, g120=4263600;
static_assert(sizeof(unsigned long)==8);
static_assert(lcm(gcd(T108,T180),gcd(T108,T156))==2160);
static_assert(anchor==lcm(2160,256) && T108%anchor==0);
static_assert(lcm(gcd(T156,T180),gcd(T156,T108))==g156);
static_assert(lcm(gcd(T72,T108),gcd(T72,T180))==2160);
static_assert(lcm(gcd(T120,T180),gcd(T120,T108))==g120);
int weight(I x){return __builtin_popcountll(x)+__builtin_popcountll(x>>64);}
int pop(u64 a){return __builtin_popcountll(a);}
// Arithmetic modulo 2^K-1, with digits of K/2 bits each.
template<int K> struct Minus {
    static_assert(K%2==0 && K>=72 && K<=120);
    static constexpr int h=K/2;
    static constexpr I D=(I(1)<<K)-1, mask=(I(1)<<h)-1;
    static I mul(I x,I y) {
        const I a=x&mask,b=x>>h,c=y&mask,d=y>>h;
        const I f=a*d+b*c;
        I z=a*c+b*d+(f>>h)+((f&mask)<<h);
        z=(z&D)+(z>>K);
        return z>=D ? z-D : z;
    }
    static I init(u64 k,I z=205) {
        I y=3;
        while(k) {
            if(k&1) z=mul(z,y);
            y=mul(y,y);
            k>>=1;
        }
        return z;
    }
    static I trim(I x,u64 b) {return x>=b ? x-b : x+D-b;}
};


// For residues above 128 bits.
struct Bits {
    I lo;
    u64 hi;
    explicit Bits(I x=0):lo(x),hi(0){}
    Bits(I x,u64 h):lo(x),hi(h){}
    Bits(int L,u64 m) {
        assert(128<L && L<192);
        Z d=(Z(1)<<L)-1,x=3;
        mpz_powm_ui(x.get_mpz_t(),x.get_mpz_t(),m,d.get_mpz_t());
        x=x*205%d;
        lo=x.get_ui();x>>=64;lo|=I(x.get_ui())<<64;x>>=64;hi=x.get_ui();
    }
    Bits trim(int L,u64 b) const{
        if(lo>=b)return Bits(lo-b,hi);
        if(hi)return Bits(lo-b,hi-1);
        return Bits(lo-b-1,(1ULL<<(L-128))-1);
    }
    int bits()const{return weight(lo)+pop(hi);}
    template<int d> u64 get(int i)const{
        constexpr u64 mask=(1ULL<<d)-1;
        if(i>=128)return (hi>>(i-128))&mask;
        u64 v=lo>>i;
        if(i>128-d)v|=hi<<(128-i);
        return v&mask;
    }
};
template<int d> struct Carry {
    array<unsigned char,d> c;
    Carry()=default;
    template<int L> static Carry make(Bits y){
        static_assert(L%d==0 && d<=60 && L/d<=16);
        constexpr u64 mask=(1ULL<<d)-1;
        u64 parts[L/d];
        u64 s=0;
        for(int j=0;j<L/d;++j){parts[j]=y.get<d>(d*j);s+=parts[j];}
        int h=int(s/mask);
        Carry t;
        for(int i=0;i<d;++i){
            t.c[i]=h; // incoming carries
            for(int j=0;j<L/d;++j) h+=int((parts[j]>>i)&1);
            h/=2;
        }
        assert(h==t.c[0]);
        return t;
    }
    // Threshold for a single incoming carry
    u64 mask(int k=1)const{
        u64 v=0;
        for(int i=0;i<d;++i)v|=u64(c[i]>=k)<<i;
        return v;
    }
    int cost(const Carry& r) const{
        int s=0;
        for(int i=0;i<d;++i)s+=max(0,int(r.c[i])-c[i]);
        return s;
    }
    void add(u64 w){
        while(w){
            int i=__builtin_ctzll(w);
            ++c[i%d];w&=w-1;
        }
    }
};
using C=Carry<12>;
template<int d> u64 carry2(I y,u64 target){
    // y spans 2d bits. XOR gives all the incoming carries, each at most 1.
    constexpr u64 mask=(1ULL<<d)-1;
    return (u64(y)^u64(y>>d)^target)&mask;
}
u64 crt(u64 a,u64 s,u64 b,u64 t){
    a%=s;b%=t;
    u64 g=gcd(s,t);
    assert(a%g==b%g);
    for(u64 i=0;i<t/g;++i)if((a+i*s)%t==b)return a+i*s;
    abort();
}
struct Rec{
    u64 e,one,two;
};
struct Candidate72{u64 e;C bound;I y;};
vector<Rec> opt[anchor];
vector<Bits> initial[g156];
u64 btab[256];
int H;
u64 read156=0,read180=0,n180=0,blocks=0,n108=0,n156=0,n72=0,n120=0,outputs=0;
void prepare(const char* path){
    u64 b=205;
    for(int i=0;i<256;++i){btab[i]=b;b=b*3%1024;}
    assert(b==205);
    ifstream file(path);assert(file);
    u64 m;
    while(file>>m){
        assert(6<=m && m<T156+6 && m%2==0);
        ++read156;
        Bits x(156,m);
        int b=btab[m%256]%64;
        assert(!(b&(b>>1)&(b>>2)));
        int w=pop(b)+x.trim(156,b).bits();
        assert(w<=52);
        if(w<=H)initial[m%g156].push_back(x);
    }
    assert(file.eof());
    using M=Minus<108>;
    I x=M::init(6);
    for(u64 i=6;i<T108+6;i+=2){
        int b=btab[i%256];
        if(!(b&(b>>1)&(b>>2))){
            I y=M::trim(x,b);
            if(weight(y)+pop(b)<=H){
                Carry<36> a=Carry<36>::make<108>(Bits(y));
                assert(a.mask(3)==0);
                opt[i%anchor].push_back({i,a.mask(),a.mask(2)});
            }
        }
        x=M::mul(x,9);
    }
    assert(x==M::init(6));
}
bool possible(const vector<C>& v,const C& bound,int left){
    for(const C& a:v)if(bound.cost(a)<=left)return true;
    return false;
}

template<int d>u64 reduction(Bits y){
    constexpr u64 mask=(1ULL<<d)-1;
    u64 s=0;
    for(int j=0;j<180;j+=d)s+=y.get<d>(j);
    return s%mask;
}
// If e is small the ordinary (noncyclic) sum in 180-bit blocks is known.
// Test the sum A over odd-numbered blocks. See seed156.md.
constexpr u64 F1=(1ULL<<36)+1,F2=(1ULL<<60)+1,J=4097,P2=F2/J;
constexpr I F=I(F1)*P2;
constexpr u64 inv=281337554530306ULL;
static_assert(F1%J==0&&F2%J==0&&I(F1/J)*inv%P2==1);
u64 mult2(u64 n,int j,u64 d){
    if(j>=0)return (I(n)<<j)%d;
    for(;j<0;++j)n=(n+(n&1)*d)>>1;
    return n;
}
u64 modpow(u64 a,u64 b,u64 p){
    u64 z=1;
    while(b){
        if(b&1)z=I(z)*a%p;
        a=I(a)*a%p;b>>=1;
    }
    return z;
}
bool coset(u64 p,I c,int j,I A){
    u64 t=(p-1)/gcd(p-1,T180);
    u64 x=c%p;
    return modpow(x,t,p)==modpow(x+p-mult2(A%p,j,p),t,p);
}
u64 countA=0,weightA=0,firstA=0,surviveA=0;
struct Lift {
    bool small;
    I c=0, total=0;
    int k=0,h=0,R=0;
    Lift(u64 e,u64 a,u64 b){
        small=(e<=70);
        if(!small)return;
        c=205;
        for(u64 i=0;i<e;++i)c*=3;
        k=4;
        while(k<10 && ((a-e)&((1ULL<<(k-1))-1))==0)++k;
        h=H-weight(c);
        R=H-pop(b);
        assert(h>=0 && !((c-b)&((1ULL<<k)-1)));
        total=((c-b)>>k)<<h; // excludes known low bits of X
    }
    u64 residue(I y,u64 f)const{
        // 2 A = total - 2^(h-k)*(X-b) modulo f
        u64 w=mult2(y%f,h-k,f);
        u64 g=(u64(total%f)+f-w)%f;
        return (g+(g&1)*f)>>1;
    }
    bool accept(I y72,I y120){
        if(!small)return true;
        u64 s=residue(y72,F1), t=residue(y120,F2);
        assert(s%J==t%J);
        u64 q=I((t+F2-s)/J)*inv%P2;
        I a=s+I(q)*F1;
        assert(a<F && a%F1==s && a%F2==t);
        for(I x=a?a:F;x<=total;x+=F){
            ++countA;
            if(weight(x)+weight(total-x)>R)continue;
            ++weightA;
            if(!coset(168692292721ULL,c,k+1-h,x))continue;
            ++firstA;
            if(!coset(469775495062434961ULL,c,k+1-h,x))continue;
            ++surviveA;
            return true;
        }
        return !a;
    }
};

void extend(u64 e,u64 b,int slack,Bits y,const vector<C>& options,const vector<Rec>& group){
    const C c= C::make<180>(y);
    const auto a36=Carry<36>::make<180>(y);
    const u64 a1=a36.mask(),a2=a36.mask(2),z36=reduction<36>(y);
    const u64 a60=Carry<60>::make<180>(y).mask(),z60=reduction<60>(y);
    using M=Minus<72>;using N=Minus<120>;
    static const I d72=M::init(2160,1),d120=N::init(g120,1);
    vector<Candidate72> v;
    for(Rec r:group){
        const u64 u1=r.one&~a1,u2=r.two&~a2;
        const int left=slack-pop(u1)-pop(u2);
        if(left<0)continue;
        ++n108;
        C h=c;
        h.add(u1);h.add(u2);
        if(!possible(options,h,left))continue;
        ++n156;
        v.clear();
        u64 first=r.e%2160;
        if(first<6)first+=2160;
        I x=M::init(first);
        for(u64 i=first;i<T72+6;i+=2160){
            const I w=M::trim(x,b);
            const u64 u=carry2<36>(w,z36)&~(a1|r.one);
            if(pop(u)<=left){
                C f=h;f.add(u);
                if(possible(options,f,left-pop(u)))v.push_back({i,f,w});
            }
            x=M::mul(x,d72);
        }
        if(v.empty()) continue;
        ++n72;
        Lift lift(e,r.e,b);
        u64 t=crt(r.e,gcd(T120,T108),e,gcd(T120,T180));
        if(t<6)t+=g120;
        x=N::init(t);
        for(u64 i=t;i<T120+6;i+=g120){
            const I w=N::trim(x,b);
            const u64 u=carry2<60>(w,z60)&~a60;
            if(__builtin_expect(pop(u)<=slack,0)){
                ++n120;
                C g=c;g.add(u);
                auto d=Carry<24>::make<120>(Bits(w));
                const int extra=H-pop(b)-weight(w);assert(extra>=0);
                for(const auto& j:v){
                    C f=g;
                    for(int k=0;k<12;++k)f.c[k]=max(g.c[k],j.bound.c[k]);
                    int rest=slack-c.cost(f);
                    if(rest<0||!possible(options,f,rest))continue;
                    if(d.cost(Carry<24>::make<72>(Bits(j.y)))>extra)continue;
                    if(!lift.accept(j.y,w))continue;
                    ++outputs;
                    cout<<"match "<<e<<" "<<r.e<<" "<<j.e<<" "<<i<<"\n";
                }
            }
            x=N::mul(x,d120);
        }
    }
}
void filter(u64 e){
    assert(6<=e && e<T180+6 && e%2==0);
    ++read180;
    const Bits x(180,e);
    const int low=btab[e%256]&15;
    const int score=pop(low)+x.trim(180,low).bits();
    assert(score<=54);
    if(score>H)return;
    ++n180;
    for(u64 k=e%540;k<anchor;k+=540){
        if(opt[k].empty())continue;
        u64 b=btab[k%256];
        const Bits y=x.trim(180,b);
        int slack=H-pop(b)-y.bits();
        if(slack<0)continue;
        const u64 t=crt(e,16380,k,720);
        assert(t<g156);
        const C c=C::make<180>(y);
        vector<C> options;
        for(Bits a:initial[t]){
            Bits z=a.trim(156,b);
            if(pop(b)+z.bits()<=H){
                auto g=C::make<156>(z);
                if(c.cost(g)<=slack)options.push_back(g);
            }
        }
        if(options.empty())continue;
        ++blocks;
        extend(e,b,slack,y,options,opt[k]);
    }
}
int main(int argc,char**argv){
    for(u64 p:{168692292721ULL,469775495062434961ULL})assert(modpow(2,180,p)==p-1 && modpow(3,p-1,p)==1);
    if(argc<4){cerr<<"Usage: combine H input156 input180...\n";return 1;}
    H=atoi(argv[1]);assert(H>=1 && H<=52);
    prepare(argv[2]);
    for(int f=3;f<argc;++f){
        ifstream file(argv[f]);assert(file);
        u64 e;
        while(file>>e)filter(e);
        assert(file.eof());
    }
    cout<<"H "<<H<<" read "<<read156<<" "<<read180<<" stages "<<n180<<" "<<blocks<<" "<<n108<<" "<<n156<<" "<<n72<<" "<<n120<<" A "<<countA<<" "<<weightA<<" "<<firstA<<" "<<surviveA<<" output "<<outputs<<"\n";
}

