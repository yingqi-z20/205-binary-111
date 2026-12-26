// Sparse products in base 2.  See fold.md and fold.py.
// Build with c++ -O3 -std=c++17 fold.cpp -o fold
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#ifdef NDEBUG
#error "Use assertions for this check"
#endif
using namespace std;
using u64 = uint64_t;
using I = __uint128_t;
constexpr u64 T=33488640, q72=269, q84=301, q100=4475;
constexpr u64 q120=3236915, q90=21296275, q180=266182141225ULL;
constexpr u64 base=1925;
static_assert(q90%base==0 && q180==q90*12499);
int weight(I x) {
    return __builtin_popcountll(x)+__builtin_popcountll(x>>64);
}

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

// The last test uses the two coprime factors (2^90-1)(2^90+1).
struct Plus {
    static constexpr I C=I(1)<<90, D=C+1, mask=(I(1)<<45)-1;
    static I mul(I x,I y) {
        const I a=x&mask,b=x>>45,c=y&mask,d=y>>45;
        const I f=a*d+b*c;
        const I z=a*c+((f&mask)<<45)+2*D-b*d-(f>>45);
        // 0 <= z < 4 D, and 2^90 = -1 (mod D).
        const I w=(z&(C-1))+D-(z>>90);
        return w>=D ? w-D : w;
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
    // u = (X-b) mod (C-1), v = X mod (C+1).
    static int last_weight(I u,I v,u64 b) {
        I w=u+b+D-v;
        if(w>=D) w-=D;
        if(w>=D) w-=D;
        const I d=(w+(w&1)*D)>>1;
        // The required residue is u+d(C-1).
        return d<=u ? weight(d)+weight(u-d) : weight(d-1)+weight(C+u-d);
    }
};

// Carry counts when the L-bit integer is reduced modulo 2^d-1.
template<int L,int d> struct Carry {
    static_assert(L%d==0 && d<=36 && L/d<255);
    array<int,d> c;
    explicit Carry(I z) {
        constexpr u64 mask=(1ULL<<d)-1;
        u64 g=0;
        for(int i=0;i<L;i+=d) g+=u64(z>>i)&mask;
        int h=int(g/mask);
        for(int i=0;i<d;++i) {
            int a=0;
            for(int j=i;j<L;j+=d) a+=int((z>>j)&1);
            h=(a+h)/2;
            c[i]=h;
        }
    }
    template<int J> bool compatible(const Carry<J,d>& other,int extra) const {
        int diff=0;
        for(int i=0;i<d;++i) diff+=max(other.c[i]-c[i],0);
        return diff<=extra;
    }
};

#ifndef FOLD_ARITHMETIC_ONLY
struct Search {
    int H;
    u64 finished=0, count90=0;
    array<u64,6> stages{};
    vector<Carry<120,30>> detail[55];

    void last(u64 e,u64 b,int R,u64 i,I u) {
        ++count90;
        const static I step=Plus::init(T*q90,1);
        I v=Plus::init(e+T*i);
        for(u64 j=i;j<q180;j+=q90) {
            if(Plus::last_weight(u,v,b)<=R) {
                ++finished;
                cout<<"class "<<e<<" "<<j<<'\n';
            }
            v=Plus::mul(v,step);
        }
    }

    template<int L,int d>
    u64 project(u64 e,I y,int extra,int R,u64 b,u64 len,int q) {
        using A=Minus<L>;
        const static I step=A::init(T,1);
        I x=A::init(e);
        const Carry<108,d> u(y);
        u64 found=0;
        for(u64 i=0;i<len;++i) {
            const I z=A::trim(x,b);
            if(weight(z)<=R && u.compatible(Carry<L,d>(z),extra)) {
                if constexpr(L==120) detail[i%q].emplace_back(z);
                found|=1ULL<<(i%q);
                if(L!=120 && found==(1ULL<<q)-1) break;
            }
            x=A::mul(x,step);
        }
        return found;
    }

    void solve(u64 e,I y,u64 b,int R) {
        const int extra=R-weight(y);
        ++stages[0];
        if(!project<72,36>(e,y,extra,R,b,q72,1)) return;
        ++stages[1];
        const u64 r7=project<84,12>(e,y,extra,R,b,q84,7);
        if(!r7) return;
        ++stages[2];
        const u64 r25=project<100,4>(e,y,extra,R,b,q100,25);
        if(!r25) return;
        ++stages[3];
        for(auto& a:detail) a.clear();
        const u64 r55=project<120,12>(e,y,extra,R,b,q120,55);
        using A=Minus<90>;
        const static I step=A::init(T*base,1);
        const Carry<108,18> u(y);
        bool some=false;
        const u64 before=count90;
        for(u64 v=0;v<base;++v) {
            if(!(r7>>(v%7)&1) || !(r25>>(v%25)&1) || !(r55>>(v%55)&1)) continue;
            some=true;
            I x=A::init(e+v*T);
            for(u64 i=v;i<q90;i+=base) {
                const I z=A::trim(x,b);
                if(weight(z)<=R && u.compatible(Carry<90,18>(z),extra)) {
                    const Carry<90,30> a(z);
                    for(const auto& c:detail[v%55]) {
                        if(a.compatible(c,R-weight(z))) {
                            last(e,b,R,i,z);
                            break;
                        }
                    }
                }
                x=A::mul(x,step);
            }
        }
        stages[4]+=some;
        stages[5]+=(before!=count90);
    }

    void run(u64 only) {
        using A=Minus<108>;
        I z=16605;
        u64 b=16605%1024;
        for(u64 e=4;e<T+4;e+=2) {
            if((!only || e==only) && !(b&(b>>1)&(b>>2))) {
                const I y=A::trim(z,b);
                const int R=H-weight(b);
                if(weight(y)<=R) solve(e,y,b,R);
            }
            z=A::mul(z,9);
            b=9*b%1024;
        }
        cout<<"limit "<<H<<" only "<<only<<" stages";
        for(auto n:stages) cout<<" "<<n;
        cout<<" pairs "<<count90<<" trials "<<count90*12499<<" result "<<finished<<endl;
    }
};

int main(int argc,char** argv) {
    Search a{};
    a.H=argc>1?stoi(argv[1]):40;
    assert(0<a.H && a.H<=80);
    a.run(argc>2?stoull(argv[2]):0);
}
#endif
