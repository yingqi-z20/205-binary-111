// Integer part of the matrix certificates. Invoke via filter_bounds.py.
// c++ -O3 -std=c++17 filter_matrix.cpp -lgmpxx -lgmp -o filter_matrix
#ifdef NDEBUG
#error Assertions must be enabled.
#endif
#include <gmpxx.h>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using Z=mpz_class;
using I=int64_t;
using U=uint64_t;
using Big=__int128;
using Poly=vector<I>;
constexpr I S=I(1)<<26, W=I(1)<<44, unit=I(1)<<52;
constexpr I cap=I(1)<<60;
constexpr int block=256;
struct Tile{int d,x;I w;};

Big magnitude(Big x) {return x<0?-x:x;}
Z pack(const Poly& a) { // evaluate a at X=2^256
    vector<U> pos(4*a.size()),neg(4*a.size());
    for(size_t j=0;j<a.size();++j){
        assert(magnitude(a[j])<=cap);
        (a[j]<0?neg:pos)[4*j]=U(magnitude(a[j]));
    }
    Z b,c;
    mpz_import(b.get_mpz_t(),pos.size(),-1,8,0,0,pos.data());
    mpz_import(c.get_mpz_t(),neg.size(),-1,8,0,0,neg.data());
    return b-c;
}

struct Certificate{
    int h,P,m;
    vector<Z> plus,minus;
    Z bias;
    Certificate(int dim,int deg,const vector<Tile>&tiles):
        h(dim),P(1<<(h-1)),m(P+deg),plus(h),minus(h){
        assert(1<=h && h<=10 && deg==508);
        assert(tiles.size()<=422);
        for(auto [d,x,w]:tiles){
            assert(0<=x && x<P && 0<w && w<=S && 1<=d && d<=h);
            plus[d-1]+=Z(long(w))<<(block*x);
            minus[d-1]+=Z(long(w))<<(block*(P-x));
        }
        // add X/2 to every coefficient, to allow signed extraction
        bias=(((Z(1)<<(block*(4*m+1)))-1)/((Z(1)<<block)-1))<<(block-1);
    }
    void unpack(const Z& value,Poly& out){
        assert(value>=0 && mpz_sizeinbase(value.get_mpz_t(),2)<=size_t(block*(4*m+1)));
        vector<U> words(4*(4*m+1));
        mpz_export(words.data(),nullptr,-1,8,0,0,value.get_mpz_t());
        // Center of product is 2m. Keep even powers, shift right 128.
        for(int k=0;k<=2*m;++k){
            U hi=words[8*k+3],lo=words[8*k+2];
            if(hi==(U(1)<<63)){
                assert(lo<=U(cap));
                out[k]=I(lo);
            }else{
                assert(hi==(U(1)<<63)-1 && ~lo<U(cap));
                out[k]=-1-I(~lo);
            }
        }
    }

    void run(int p, int code,I reciprocal, const Poly& a){
        assert(0<reciprocal && reciprocal<(I(1)<<32));
        Big l1=0;
        for(I w:a) l1+=magnitude(w);
        assert(l1<64*W && int(a.size())==2*(m-P)+1);
        Z weight=pack(a)*long(reciprocal);
        using Mat=vector<vector<Poly>>;
        Mat J(h,vector<Poly>(h,Poly(2*m+1))),next=J;
        vector<vector<Z>> A(h+1,vector<Z>(h+1)); // out-of-bounds entries zero
        for(int i=0;i<h;++i) J[i][i][m]=unit;
        for(int iteration=0;iteration<90;++iteration){
            for(int i=0;i<h;++i)for(int j=0;j<h;++j) A[i][j]=pack(J[i][j]);
            // M* J M, first row P_j and subdiagonal 1. Each column has
            // coefficient l1 < 2^35 including scale S. Thus each product
            // coefficient before the bias is < 2^(60+70+50+32) < 2^255.
            // R^-1 contributes 32 bits, a contributes 44, M twice 26.
            for(int i=0;i<h;++i){
                Z left=minus[i]*A[0][0]+(A[i+1][0]<<(block*P+26));
                for(int j=i;j<h;++j){
                    Z c=left*plus[j]+((minus[i]*A[0][j+1])<<26)
                                      +(A[i+1][j+1]<<(block*P+52));
                    Z packed=c*weight+bias;
                    unpack(packed,next[i][j]);
                    if(i==j){
                        next[i][j][m]+=h*(2*m+1); // Loewner upper bound
                        assert(next[i][j][m]<=cap);
                        assert(equal(next[i][j].begin(),next[i][j].end(),
                                     next[i][j].rbegin()));
                    }else{
                        reverse_copy(next[i][j].begin(),next[i][j].end(),
                                     next[j][i].begin());
                    }
                }
            }
            // All products below use <= 98 bits and row sums <=114.
            constexpr I D=I(1)<<36;
            assert(J[0][0][m]>0 && next[0][0][m]>0);
            Big num=Big(D)*next[0][0][m];
            Big sigma=(num+J[0][0][m]/2)/J[0][0][m];
            if(0<sigma && sigma<D){
                Big error=0;
                for(int i=0;i<h;++i){
                    Big row=0;
                    for(int j=0;j<h;++j)for(int k=0;k<=2*m;++k)
                        row+=magnitude(Big(D)*next[i][j][k]-sigma*J[i][j][k]);
                    error=max(row,error);
                }
                if(error<=(D-sigma)*unit){
                    cout<<"matrix h="<<h<<" p15="<<p<<" case="<<code
                        <<" inv="<<reciprocal<<" i="<<iteration
                        <<" gap="<<I(D-sigma)<<" error<="<<I((error+unit-1)/unit)
                        <<" scale=2^36"<<endl;
                    return;
                }
            }
            J.swap(next);
        }
        cerr<<"No certificate after 90 steps, p15="<<p<<" code="<<code<<endl;
        exit(1);
    }
};
int main(){
    int n,cases,deg,h=0;
    cin>>n>>cases>>deg;
    assert(cin && n>=3 && n<=422 && deg==508 && 1<=cases && cases<=7);
    vector<Tile> tiles(n);
    for(auto& t:tiles){
        cin>>t.d>>t.x>>t.w;
        h=max(h,t.d);
    }
    assert(cin && (h==3 || h==10));
    Certificate cert(h,deg,tiles);
    while(cases--){
        int p,c;
        I reciprocal;
        cin>>p>>c>>reciprocal;
        Poly a(2*deg+1);
        for(int k=0;k<=deg;++k){
            cin>>a[deg+k];
            a[deg-k]=a[deg+k];
        }
        assert(cin);
        cert.run(p,c,reciprocal,a);
    }
}
