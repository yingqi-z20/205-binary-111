// Certificate of the six-bit inequality. The floating-point iteration merely
// proposes positive integers. All upper bounds are checked with integers.
// c++ -O3 -std=c++17 young6.cpp -lgmpxx -lgmp -o young6
#ifdef NDEBUG
#error Assertions must be enabled.
#endif
#include <gmpxx.h>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <array>
#include <vector>
#include <map>
#include <algorithm>
#include <cstring>
#include <chrono>
#include <cassert>
using namespace std;
using V=vector<double>;

static int C[49][6];
int rankOf(vector<int> a){
 sort(a.begin(),a.end());
 int p=0;
 assert(a.size()<=5 && a.front()>=0 && a.back()<44);
 for(int i=0;i<int(a.size());i++)p+=C[i+a[i]][i+1];
 return p;
}
template<class Function> void tuples(int n,int k,Function fun){
 vector<int> a(k,0);
 for(int u=0;;u++){
  int coeff=1,r=1;
  for(int i=1;i<k;i++){
   if (a[i]==a[i-1])r++;else r=1;
   coeff=coeff*(i+1)/r;
  }
  assert(u==rankOf(a));
  fun(u,a,coeff);
  int p=0;
  while(p<k-1&&a[p]==a[p+1])p++;
  if(p==k-1&&a[p]==n-1)break;
  ++a[p];
  for(int j=0;j<p;++j)a[j]=0;
 }
}
struct Edge{
 int p[6],q[4],mult,w1,w2;
 double weight;
};
struct Program{
 int bits=0,s=0,d=0,n=0,nt=0,nv=0,ne=0,n2=0,n3=0;
 vector<int> xt,xv,c3;
 vector<Edge> E;
 V T,V1,G,H,TT,VV,coeff,exco;
 void setup(int b,int u,int dg){
  bits=b;s=u;d=dg;
  assert(bits==6 && 0<=s && s<=2 && d==5);
  vector<int> vals,lookup(1<<bits,-1);
  for(int x=0;x<(1<<bits);++x){
   int y=(x<<s)+(1<<s)-1;
   if((y & (y>>1)&(y>>2))!=0)continue;
   lookup[x]=int(vals.size());vals.push_back(x);
  }
  n=int(vals.size());
  int cards[6];
  for(int j=0;j<=d;j++)cards[j]=C[n+j-1][j];
  nt=cards[d];nv=cards[d-1];n2=cards[2];n3=cards[3];ne=cards[d-3];
  T.assign(nt,1.);V1.resize(nv);G.resize(nt);H.resize(nv);
  TT.resize(nt);VV.resize(nv);coeff.resize(nt);exco.resize(ne);
  tuples(n,d,[&](int i,auto&,int c){coeff[i]=c;});
  xt.resize(size_t(ne)*n3);xv.resize(size_t(ne)*n2);
  tuples(n,d-3,[&](int i,const auto& p,int c){
   exco[i]=c;
   for(int j=2;j<=3;j++)tuples(n,j,[&](int q,const auto& e,int){
    auto a=p;
    a.insert(a.end(),e.begin(),e.end());
    if(j==2)xv[i*n2+q]=rankOf(a);
    else xt[i*n3+q]=rankOf(a);
   });
  });
  if(d==5){
   c3.resize(size_t(n)*nv);
   tuples(n,d-1,[&](int i,const auto& p,int){
    auto a=p;
    a.push_back(0);
    for(int j=0;j<n;j++){
     a.back()=j;c3[j*nv+i]=rankOf(a);
    }
   });
  }
  map<array<int,4>,int> cnt;
  for(int x:vals)for(int y:vals)for(int z:vals){
   int w=lookup[(x+y-z+(1<<b))% (1<<b)];if(w<0)continue;
   array<int,4> e{lookup[x],lookup[y],lookup[z],w};
   sort(e.begin(),e.end());++cnt[e];
  }
  for(auto &it:cnt){
   Edge e{};
   auto a=it.first;e.mult=it.second;
   int l=0;
   for(int i=0;i<4;i++){
    int z=vals[a[i]];
    int state=(z>>(b-1))*(1+((z>>(b-2))&1));
    e.w1+=int(state==1);e.w2+=int(state==2);
    vector<int> t;
    for(int j=0;j<4;j++)if(i!=j)t.push_back(a[j]);
    e.q[i]=rankOf(t);
    for(int j=0;j<i;j++)e.p[l++]=rankOf({a[i],a[j]});
   }
   E.push_back(e);
  }
  printf("bits=%d d=%d state=%d letters=%d edges=%zu extra=%d terms=%lld T=%d\n",bits,d,s,n,E.size(),ne,1LL*ne*E.size(),nt);
  fflush(stdout);
 }
 pair<double,double> step(double theta,const array<double,3>& weights){
  for(auto &e:E)e.weight=e.mult*pow(weights[1],e.w1*.25)*pow(weights[2],e.w2*.25);
  double a=(3-4*theta)/6,b=theta-.5;
  auto& W=c3;
  fill(V1.begin(),V1.end(),0.);
  for(int j=0;j<n;j++){
   const int *ids=W.data()+j*nv;
   for(int i=0;i<nv;i++)V1[i]+=T[ids[i]];
  }
  for(int i=0;i<nv;i++)VV[i]=pow(V1[i],a);
  for(int i=0;i<nt;i++)TT[i]=pow(T[i],b);
  fill(G.begin(),G.end(),0.);fill(H.begin(),H.end(),0.);
  V f2(n2),f3(n3),g2(n2),g3(n3);
  for(int i=0;i<ne;i++){
   const int *id2=xv.data()+i*n2,*id3=xt.data()+i*n3;
   for(int j=0;j<n2;++j)f2[j]=VV[id2[j]];
   for(int j=0;j<n3;++j)f3[j]=TT[id3[j]];
   fill(g2.begin(),g2.end(),0.);fill(g3.begin(),g3.end(),0.);
   for(auto &e:E){
    auto p=e.p,q=e.q;
    double t=e.weight*f2[p[0]]*f2[p[1]]*(f2[p[2]]*f2[p[3]])*(f2[p[4]]*f2[p[5]]*f3[q[0]]*f3[q[1]])*(f3[q[2]]*f3[q[3]]);
    for(int k=0;k<6;k++)g2[p[k]]+=t;
    for(int k=0;k<4;k++)g3[q[k]]+=t;
   }
   for(int j=0;j<n2;j++)H[id2[j]]+=exco[i]*g2[j];
   for(int j=0;j<n3;j++)G[id3[j]]+=exco[i]*g3[j];
  }
  for(int i=0;i<nv;i++)H[i]*=a/V1[i];
  for(int i=0;i<nt;i++)G[i]*=b/T[i];
  for(int j=0;j<n;j++){
   int *ids=W.data()+j*nv;
   for(int i=0;i<nv;i++)G[ids[i]]+=H[i];
  }
  double v=0,den=0,hi=0;
  for(int i=0;i<nt;i++){
   v+=T[i]*G[i];den+=T[i]*coeff[i];
   G[i]/=coeff[i];hi=max(hi,G[i]);
  }
  double r=v/den;
  for(int i=0;i<nt;i++)T[i]=max(1.e-32,T[i]*G[i]/r);
  return {r,hi};
 }
};

using U=unsigned long;
using Wide=unsigned __int128;
static_assert(sizeof(U)==8);
constexpr int frac=40, aux=46, precision=26;
constexpr U one=1UL<<frac, wt=1UL<<32, scale=1UL<<precision;

// v/2^40 >= (x/2^d)^(a/b). Only the checked inequality is used.
U rootupper(U x,int d,int a,int b){
    assert(x && b*frac>=d*a);
    double t=pow(ldexp(double(x),-d),double(a)/b)*one;
    assert(isfinite(t) && t>=0 && t<0x1p60);
    U v=U(t)+2;
    mpz_class l,r;
    mpz_ui_pow_ui(l.get_mpz_t(),v,b);
    mpz_ui_pow_ui(r.get_mpz_t(),x,a);
    assert(l>=(r<<(b*frac-d*a)));
    return v;
}
U product(U a,U b){
    Wide x=Wide(a)*b;
    Wide y=(x>>frac)+((x&(one-1))!=0);
    assert(y < (Wide(1)<<64));
    return U(y);
}
U quotient(Wide g,U factor,U den){
    // g represents g/2^40 and den represents den/2^46.
    // Return an upper estimate, multiplied by 2^26.
    constexpr int shift=precision+aux-frac;
    assert(g<(Wide(1)<<(128-shift-6)) && factor<64 && den);
    Wide num=(factor*g)<<shift;
    Wide y=num/den+(num%den!=0);
    assert(y<(Wide(1)<<64));
    return U(y);
}
void check(Program& p,const array<U,3>& weights){
    int n=p.n,nt=p.nt,nv=p.nv;
    vector<U> T(nt),V4(nv),troot(nt),vroot(nv);
    for(int i=0;i<nt;i++){
        double t=ldexp(p.T[i],aux);
        assert(isfinite(t) && t>0 && t<0x1p62);
        T[i]=max(U(1),U(t+.5));
        troot[i]=rootupper(T[i],aux,21,100);
    }
    for(int j=0;j<n;j++)for(int i=0;i<nv;i++){
        const U v=T[p.c3[j*nv+i]];
        assert(V4[i]+v>=v);
        V4[i]+=v;
    }
    for(int i=0;i<nv;i++)vroot[i]=rootupper(V4[i],aux,2,75);
    U wr[3];
    for(int i=0;i<3;i++){
        assert(weights[i]>0 && weights[i]<=wt);
        wr[i]=rootupper(weights[i],32,1,4);
    }
    vector<U> start;
    U edges=0;
    for(auto& e:p.E){
        assert(e.mult>0 && e.mult<=24);
        edges+=e.mult;
        U v=one;
        for(int i=0;i<4;i++)
            v=product(v,wr[i<e.w1?1:i<e.w1+e.w2?2:0]);
        start.push_back(v);
    }
    assert(edges<=U(n*n*n));
    vector<Wide> sum2(nv),sum3(nt);
    vector<U> f2(p.n2),f3(p.n3);
    // At most 6*44^5 positive contributions per entry, each < 2^64
    // when repetitions are counted separately.
    for(int i=0;i<p.ne;i++){
        const int *id2=p.xv.data()+i*p.n2,*id3=p.xt.data()+i*p.n3;
        for(int j=0;j<p.n2;j++) f2[j]=vroot[id2[j]];
        for(int j=0;j<p.n3;j++) f3[j]=troot[id3[j]];
        int extra=int(p.exco[i]);
        assert(extra==1 || extra==2);
        for(size_t l=0;l<p.E.size();l++){
            auto& e=p.E[l];
            U v=start[l];
            for(int k:e.p)v=product(v,f2[k]);
            for(int k:e.q)v=product(v,f3[k]);
            Wide a=Wide(v)*e.mult*extra;
            for(int k:e.p)sum2[id2[k]]+=a;
            for(int k:e.q)sum3[id3[k]]+=a;
        }
    }
    for(int i=0;i<nt;i++)sum3[i]=quotient(sum3[i],63,T[i]);
    for(int i=0;i<nv;i++)sum2[i]=quotient(sum2[i],8,V4[i]);
    for(int j=0;j<n;j++)for(int i=0;i<nv;i++)
        sum3[p.c3[j*nv+i]]+=sum2[i];
    U largest=0;
    tuples(n,5,[&](int i,const auto&,int coeff){
        Wide numerator=sum3[i]*wt*1000000;
        Wide denominator=Wide(300)*scale*weights[p.s]*coeff;
        Wide q=numerator/denominator+(numerator%denominator!=0);
        assert(q<100000000);
        largest=max(largest,U(q));
    });
    printf("state=%d ordered=%lu ratios=%d max<=%lu/10^6\n",
          p.s,edges,p.nt,largest);
    fflush(stdout);
    assert(largest<=1322000);
}
int main(){
    C[0][0]=1;
    for(int i=1;i<=48;i++){
        C[i][0]=1;
        for(int j=1;j<=5;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];
    }
    array<Program,3> pr;
    for(int j=0;j<3;j++)pr[j].setup(6,j,5);
    array<double,3> w{1,.955,.955};
    for(int i=0;i<248;++i){
        array<double,3> r;
        for(int j=0;j<3;j++)r[j]=pr[j].step(.71,w).first;
        w[1]=r[1]/r[0];w[2]=r[2]/r[0];
    }
    const array<U,3> weights{wt,4166372075,4166372075};
    for(int j=0;j<3;j++)check(pr[j],weights);
    puts("Six-bit inequality verified.");
}
