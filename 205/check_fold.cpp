// Independent replay of fold.cpp using direct GMP residues up to 180 bits.
// Build with c++ -std=c++17 -O3 check_fold.cpp -lgmpxx -lgmp -o check_fold
#include <gmpxx.h>
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using N=unsigned long;
using Z=mpz_class;
using namespace std;
static_assert(sizeof(N)>=8);
constexpr N T=33488640;
constexpr int cap=40;

Z pow3(N e,const Z& m) {
    Z x=3;
    mpz_powm_ui(x.get_mpz_t(),x.get_mpz_t(),e,m.get_mpz_t());
    return x;
}
int wt(const Z& z) {return int(mpz_popcount(z.get_mpz_t()));}

struct Orbit {
    Z mod,f,g,y,tmp;
    N count;
    Orbit(int L,N period,N e,N b,N stride=T):mod((Z(1)<<L)-1),
        f(pow3(stride,mod)),g((f-1)*b%mod),y((205*pow3(e,mod)+mod-b)%mod),
        count(period/gcd(stride,period)) {
        if(g<0)g+=mod;
    }
    void step() {
        mpz_mul(tmp.get_mpz_t(),y.get_mpz_t(),f.get_mpz_t());
        mpz_add(tmp.get_mpz_t(),tmp.get_mpz_t(),g.get_mpz_t());
        mpz_mod(y.get_mpz_t(),tmp.get_mpz_t(),mod.get_mpz_t());
    }
};

// Use sums of truncated d-bit pieces, independently for every bit.
using List=vector<int>;
List counts(Z z,int d) {
    const N mask=(1UL<<d)-1;
    vector<N> parts;
    N full=0;
    while(z>0) {
        N part=z.get_ui()&mask;
        parts.push_back(part);
        full+=part;
        z>>=d;
    }
    List h;
    for(int i=1;i<=d;i++) {
        N v=full/mask;
        for(N u:parts) v+=u&((1UL<<i)-1);
        h.push_back(int(v>>i));
    }
    return h;
}
bool possible(const List& a,const List& b,int available) {
    assert(a.size()==b.size());
    for(N i=0;i<a.size();++i) if(a[i]<b[i]) available-=b[i]-a[i];
    return available>=0;
}

N finals=0, num=0;
array<N,6> hist{};
void test(N e,N b,const Z& value) {
    const int R=cap-wt(b);
    const int extra=R-wt(value);
    array<vector<List>,55> data;
    auto examine=[&](int L,N period,N n) {
        int d=gcd(108,L);
        List ref=counts(value,d);
        vector<bool> ok(n,false);
        Orbit w(L,period,e,b);
        for(N j=0;j<w.count;j++,w.step()) {
            if(wt(w.y)>R)continue;
            if(!possible(ref,counts(w.y,d),extra))continue;
            ok[j%n]=true;
            if(L==120)data[j%n].push_back(counts(w.y,30));
        }
        return ok;
    };
    ++hist[0];
    if(!examine(72,581040,1)[0])return;
    ++hist[1];
    auto s=examine(84,736848,7);
    if(find(s.begin(),s.end(),true)==s.end())return;
    ++hist[2];
    auto t=examine(100,7249500,25);
    if(find(t.begin(),t.end(),true)==t.end())return;
    ++hist[3];
    auto u=examine(120,250925650800UL,55);
    bool any=false;
    const N old=num;
    auto ref=counts(value,18);
    constexpr N step90=lcm(T,3833329500UL);
    for(N x=0;x<1925;++x) {
        if(!s[x%7] || !t[x%25] || !u[x%55])continue;
        any=true;
        Orbit a(90,3833329500UL,e+T*x,b,T*1925);
        for(N j=0;j<a.count;++j,a.step()) {
            if(wt(a.y)>R || !possible(ref,counts(a.y,18),extra))continue;
            auto h=counts(a.y,30);
            bool match=false;
            for(auto& l:data[x%55])
                if(possible(h,l,R-wt(a.y))){match=true;break;}
            if(!match)continue;
            ++num;
            const N start=e+T*(x+1925*j);
            Orbit last(180,143738356261500UL,start,b,step90);
            for(N v=0;v<last.count;v++,last.step())if(wt(last.y)<=R) {
                cout<<"class "<<e<<" "<<(start+step90*v-e)/T<<endl;
                ++finals;
            }
        }
    }
    hist[4]+=any;
    hist[5]+=(num!=old);
}
int main() {
    const Z M=(Z(1)<<108)-1;
    Z z=205*81;
    N b=z.get_ui()%1024;
    for(N e=4;e<T+4;e+=2) {
        if(!(b&(b>>1)&(b>>2))) {
            Z y=z-b;
            if(y<0)y+=M;
            if(wt(y)+wt(b)<=cap)test(e,b,y);
        }
        z=z*9%M;
        b=(b*9)&1023;
    }
    cout<<"limit 40 only 0 stages";
    for(auto v:hist)cout<<" "<<v;
    cout<<" pairs "<<num<<" trials "<<num*12499<<" result "<<finals<<endl;
}
