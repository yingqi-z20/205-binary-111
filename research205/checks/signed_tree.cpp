// Exact certificate for sparse, arbitrarily long binary exponents.
// Build   c++ -std=c++17 -O3 signed_tree.cpp -o signed_tree
// Run     ./signed_tree 5 signed     or   ./signed_tree 6 ordinary
// No external packages. Unsigned arithmetic modulo 2^1024.
// A failed bound stops the run. All counts ignore irrelevant extensions.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace {
using U = std::uint64_t;
using D = __uint128_t;
constexpr int L=16, P=64*L, max_dep=12;
void insist(bool ok, const char *msg) {
    if(!ok){ std::fprintf(stderr,"CHECK FAILED   %s\n",msg); std::abort(); }
}
struct Bits {
    U a[L]{};
    // The caller checks 0 <= j < P. High partial words padded by zeros.
    U window(int j) const {
        int k=j/64, r=j%64;
        return a[k]>>r | (r && k+1<L ? a[k+1]<<(64-r):0);
    }
};
Bits mul(Bits x, const Bits& y) {
    Bits z;
    for (int i=0;i<L;++i) {
        U c=0;
        for (int j=0;j<L-i;++j){
            D a=D(x.a[i])*y.a[j]+z.a[i+j]+c;
            z.a[i+j]=U(a); c=U(a>>64);
        }
    }
    return z;
}
Bits shift(const Bits& x,int d) {
    Bits z; const int k=d/64,r=d%64;
    for(int i=k;i<L;++i)
        z.a[i]= (x.a[i-k]<<r) | (i>k && r ? x.a[i-k-1]>>(64-r):0);
    return z;
}
Bits add(Bits x, const Bits& y){
    U c=0;
    for(int i=0;i<L;++i){
        D z=D(x.a[i])+y.a[i]+c;
        x.a[i]=U(z); c=U(z>>64);
    }
    return x;
}
Bits neg(Bits x){
    for(U &a:x.a)a=~a;
    return add(x,Bits{{1}});
}
bool eq(const Bits& x,const Bits& y){
    return std::equal(x.a,x.a+L,y.a);
}

// R[sign][d] = (9^(+/-2^d)-1)/2^(d+3).
// Insertions have the form w + (w * R) * 2^s or w + C * 2^s.
// Store the factor already shifted by s mod 64, and the limb offset.
// Index 0 means '+', index 1 means '-'.
Bits R[2][P+1], C[2], actual[2][P], tangent[2][P];
void prepare(){
    R[0][0]=Bits{{1}};
    Bits inv{{1}};
    for(int i=0;i<10;++i) inv=mul(inv,add(Bits{{2}},neg(mul(Bits{{9}},inv))));
    insist(eq(mul(Bits{{9}},inv),Bits{{1}}),"inverse");
    R[1][0]=neg(inv);
    for (int a=0;a<2;++a){
        for(int i=0;i<P;++i) {
            const Bits &v=R[a][i];
            R[a][i+1]=add(v,shift(mul(v,v),i+2));
        }
        C[a]=mul(Bits{{205}},R[a][P]);
        for(int d=0;d<P;++d){
            actual[a][d]=shift(R[a][d],(d+3)%64);
            tangent[a][d]=shift(C[a],(d+2)%64);
        }
    }
    insist(eq(C[0],neg(C[1])),"opposite limits");
    insist(C[0].a[0]==0xb06f59f8abe922d9ULL,"initial check");
}

// Multiply w by 1+factor*2^(64*k), or, in the limit case, add factor*2^(64*k).
template<bool lim> Bits extend(const Bits& w,const Bits& factor,int k){
    Bits z=w;
    if constexpr(lim){
        U c=0;
        for(int j=k;j<L;++j) {
            D a=D(z.a[j])+factor.a[j-k]+c;
            z.a[j]=U(a); c=U(a>>64);
        }
    } else {
        for(int i=0;i<L-k;++i) {
            U c=0;
            for(int j=0;j<L-k-i;++j){
                D a=D(w.a[i])*factor.a[j]+z.a[k+i+j]+c;
                z.a[k+i+j]=U(a); c=U(a>>64);
            }
        }
    }
    return z;
}

int gap,nsigns,depth;
int path[max_dep+1];
struct Level {
    U nodes=0, sum=0;
    int peak=-1, rel=-100000;
    int witness[max_dep+1]{};
};
Level levels[max_dep+1];
void print_path(const int *p,int i){
    for(int h=1;h<=i;++h)std::printf(" %c%d",p[h]<0?'-':'+',std::abs(p[h])-1);
}
void report(int i,int d,int a,int j){
    auto& t=levels[i];
    t.nodes++;
    t.sum+=U(j);
    if(j>t.peak){
        t.peak=j;
        std::copy(path+1,path+i,t.witness+1);
        t.witness[i]=a?-d-1:d+1;
    }
    t.rel=std::max(t.rel,j-std::abs(path[1])+1);
}

template<bool lim> void visit(const Bits& w, int d, int i){
    // d is the newly added binary digit. In the tangent tree, w is 4*C*v.
    const int s=d+(lim?2:3);
    insist(s+2<P,"insufficient precision before insertion");
    const int p=s-2;
    const U old=w.window(p);
    for(int a=0;a<nsigns;++a){
        if (i==1) path[i]=a?-d-1:d+1;
        const U change=lim ? C[a].a[0] : R[a][d].a[0]*w.a[0];
        const U lo=old+(change<<2);
        const U hits=lo&(lo>>1)&(lo>>2);
        int j;
        if (hits && i==depth){
            j=p+__builtin_ctzll(hits);
            insist(j+2<P,"truncated fast window");
            report(i,d,a,j);
            continue;
        }
        Bits y=extend<lim>(w,lim?tangent[a][d]:actual[a][d],s/64);
        if(hits)j=p+__builtin_ctzll(hits);
        else {
            j=-1;
            for(int h=p+62;h+2<P;h+=62){
                U v=y.window(h);
                U z=v&(v>>1)&(v>>2);
                if(z) { j=h+__builtin_ctzll(z); break; }
            }
        }
        if(j<0 || j+2>=P){
            path[i]=a?-d-1:d+1;
            print_path(path,i);std::printf("\n");std::fflush(stdout);
            insist(false,"no 111 in computed precision");
        }
        report(i,d,a,j);
        if(i<depth){
            path[i]=a?-d-1:d+1;
            // New digits above this cutoff leave the observed triple intact.
            for(int f=d+gap;f<=j-(lim?0:1);++f)visit<lim>(y,f,i+1);
        }
    }
}
void output(const char *description){
    std::printf("%s   depth nodes max relativeMax sum witness\n",description);
    for(int i=1;i<=depth;++i){
        auto& t=levels[i];
        std::printf("%d %llu %d %d %llu  ",i,
            (unsigned long long)t.nodes,t.peak,t.rel,(unsigned long long)t.sum);
        print_path(t.witness,i);std::printf("\n");
    }
    std::fflush(stdout);
}
}
int main(int argc,char**argv){
    depth=argc>1?std::atoi(argv[1]):5;
    bool ordinary=argc>2 && std::strcmp(argv[2],"ordinary")==0;
    insist(depth>=1 && depth<=max_dep,"depth");
    gap=ordinary?1:2;
    nsigns=ordinary?1:2;
    prepare();
    visit<true>(Bits{},0,1);
    output("limit (with 2 padding zeros)");
    int h=5;
    for(int i=1;i<=depth;++i) h=std::max(h,levels[i].peak-1);
    // If b>=h, C*v and (205*9^(2^b*v)-205)/2^(b+3)
    // agree on at least h+2 bits, covering all the triples in the limit.
    std::printf("Finite initial positions 0 <= b < %d\n",h);std::fflush(stdout);
    std::fill(levels,levels+max_dep+1,Level{});
    for(int b=0;b<h;++b)visit<false>(Bits{{205}},b,1);
    output("finite");
}

