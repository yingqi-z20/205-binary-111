// Refine non-small classes in combine.cpp by exact binary carries.
// c++ -std=c++17 -O3 resolve.cpp -lgmpxx -lgmp -o resolve
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <vector>
#include <gmpxx.h>
#ifdef NDEBUG
#error Leave assertions enabled.
#endif
using namespace std;
using Z=mpz_class;
using U=unsigned long;
using I=__uint128_t;
static_assert(sizeof(U)==8);
constexpr U P=(1UL<<36)+1,Q=(1UL<<60)+1,T180=143738356261500;
constexpr U p1=168692292721,p2=469775495062434961;
int H;
U small=0,large=0,paths=0,hit=0,pass=0,leave=0;
Z reduced(int L,U m,U b=0){
    Z d=(Z(1)<<L)-1,x=3;
    mpz_powm_ui(x.get_mpz_t(),x.get_mpz_t(),m,d.get_mpz_t());
    return (205*x+d-b)%d;
}
U residue(const Z& a,U p){return mpz_fdiv_ui(a.get_mpz_t(),p);}
U power(U a,U b,U p){
    U z=1;
    while(b){
        if(b&1)z=I(z)*a%p;
        a=I(a)*a%p;b>>=1;
    }
    return z;
}
template<U p> bool coset(const Z& y,U e,U low,U g,U l,U m,U h){
    U b=(I(h)*(1UL<<60)+m)%p;
    b=(I(b)*(1UL<<60)+l)%p;
    U x=(residue(y,p)+low+4*p-2*(g+b))%p;
    U t=(p-1)/gcd(p-1,T180);
    return power(x,t,p)==power(I(205)*power(3,e,p)%p,t,p);
}
int state(int c,int h){
    assert(c>=0&&c<8&&h>=-2&&h<=2);
    return 8*(h+2)+c;
}
struct Choice{
    unsigned char b,next,cost;
};
struct Reach {
    int n=0;
    Choice q[4];
    void fill(int s,int yi,int wi){
        int c=s%8,h=s/8-2;
        for(int b=0;b<8;++b){
            const int v=(b&1)-((b>>1)&1)+(b>>2)+h-wi;
            if(v%2)continue;
            const int t=(b&c)|((b|c)&~yi);
            q[n++]={static_cast<unsigned char>(b),static_cast<unsigned char>(state(t,v/2)),
                    static_cast<unsigned char>(__builtin_popcount(t))};
        }
        assert(n==4);
    }
};
Reach edges[8][2][40];
struct Job {
    U e,t,j,low;
    Z y;
    array<int,60> yi,wi;
    int least[61][40];
    U g;
    int slack;
    set<U> targets;
    array<bool,65536> filter{};
    Job(U a,U r,U u,const vector<U>& v):e(a),t(r),j(u){
        low=205*power(3,t,1024)%1024;
        y=reduced(180,e,low);
        for(U k:v){
            U x=(residue(y,P)+P-residue(reduced(72,k,low),P))%P;
            U wanted=(x+(x&1)*P)>>1;
            targets.insert(wanted);filter[wanted&65535]=true;
        }
        slack=H-__builtin_popcountl(low)-int(mpz_popcount(y.get_mpz_t()));
        assert(slack>=0 && slack<=52);
        for(int i=0;i<60;++i){
            yi[i]=0;
            for(int k=0;k<3;++k)yi[i]|=int(mpz_tstbit(y.get_mpz_t(),i+60*k))<<k;
        }
    }
    void end(U l,U m,U h){
        ++paths;
        // 2^60 == -2^24 and 2^120 == -2^12 modulo 2^36+1.
        const U z=(l+g+P*U((1UL<<25)) - ((m%P)<<24)-((h%P)<<12))%P;
        if(!filter[z&65535] || !targets.count(z))return;
        ++hit;
        if(!coset<p1>(y,e,low,g,l,m,h))return;
        ++pass;
        if(!coset<p2>(y,e,low,g,l,m,h))return;
        ++leave;
        Z b=((Z(h)<<60)+m);b<<=60;b+=l;
        cout<<"unresolved "<<e<<" "<<t<<" "<<j<<" "<<g<<" "<<b<<"\n";
    }
    void visit(int i,int s,int left,U l,U m,U h){
        if(i==60){assert(!least[i][s]);end(l,m,h);return;}
        for(Choice r:edges[yi[i]][wi[i]][s].q){
            if(r.cost+least[i+1][r.next]>left)continue;
            int b=r.b;
            visit(i+1,r.next,left-r.cost,l|(U(b&1)<<i),m|(U((b>>1)&1)<<i),h|(U(b>>2)<<i));
        }
    }
    void run(){
        Z y120=reduced(120,j,low);
        for(g=0;g<2;++g){
            const U x=(residue(y,Q)+Q-residue(y120,Q))%Q;
            U w=((x+(x&1)*Q)/2+Q-g)%Q;
            for(int i=0;i<60;++i)wi[i]=(w>>i)&1;
            for(int mid=0;mid<4;++mid)for(int k=-1;k<=1;++k){
                const int start=state(g+2*mid,-k);
                const int finish=state(4*g+mid,k+int(w>>60));
                fill_n(least[60],40,100);
                least[60][finish]=0;
                for(int i=59;i>=0;--i)for(int s=0;s<40;++s){
                    int v=100;
                    for(auto r:edges[yi[i]][wi[i]][s].q)v=min(v,least[i+1][r.next]+r.cost);
                    least[i][s]=v;
                }
                if(least[0][start]<=slack)visit(0,start,slack,0,0,0);
            }
        }
    }
};
int main(int argc,char**argv){
    if(argc!=2){cerr<<"Usage: resolve matches\n";return 1;}
    for(U p:{p1,p2})assert(power(3,p-1,p)==1 && power(2,180,p)==p-1);
    for(int y=0;y<8;++y)for(int w=0;w<2;++w)for(int s=0;s<40;++s)edges[y][w][s].fill(s,y,w);
    ifstream file(argv[1]);assert(file);
    string line;
    map<array<U,3>,vector<U>> jobs;
    while(getline(file,line)){
        istringstream r(line);
        string name;r>>name;
        if(name=="match"){
            U e,t,a,j;
            assert(r>>e>>t>>a>>j);
            if(e<=70)++small;
            else{
                ++large;
                jobs[{e,t,j}].push_back(a);
            }
        }else{
            assert(name=="H" && (r>>H) && H>=1 && H<=52);
            auto i=line.rfind(" output ");
            assert(i!=string::npos && stoul(line.substr(i+8))==small+large);
        }
    }
    assert(H && file.eof());
    for(const auto& [r,v]:jobs){
        Job job(r[0],r[1],r[2],v);
        job.run();
    }
    cout<<"H "<<H<<" small "<<small<<" large "<<large<<" jobs "<<jobs.size()<<" paths "<<paths
        <<" hit "<<hit<<" pass "<<pass<<" remain "<<leave<<"\n";
}

