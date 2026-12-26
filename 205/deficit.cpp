// Restrict the density of 1's in a product without 111.
// See deficit.md.  c++ -O3 -std=c++17 deficit.cpp -o deficit
#define FOLD_ARITHMETIC_ONLY
#include "fold.cpp"
#include <chrono>
#include <map>

// Z = 2^N - 1435*3^m - b, b includes the constant 2.
template<int L> I adjust(I x,int k,u64 b){
    using A=Minus<L>;
    I y=x+(I(1)<<k);
    if(y>=A::D)y-=A::D;
    return A::trim(y,b);
}
template<int L> I negative(u64 e){
    using A=Minus<L>;
    return A::init(e,A::D-1435);
}
struct Item {
    int a,k;
    I y;
    int slack;
    u64 r7=0,r25=0,r55=0;
    map<int,vector<Carry<120,30>>> detail;
};
struct Search {
    int H;
    u64 rows=0,parts=0,early=0,mid=0,partners=0,finals=0;
    void last(u64 e,u64 b,int R,u64 i,I u,const Item& key){
        ++partners;
        const static I step=Plus::init(T*q90,1);
        I x=Plus::init(e+T*i,Plus::D-1435);
        I shift=I(1)<<(key.k%90);
        if(key.k>=90)shift=Plus::D-shift;
        shift=(shift+Plus::D-b)%Plus::D;
        for(u64 j=i;j<q180;j+=q90){
            I v=x+shift;
            if(v>=Plus::D)v-=Plus::D;
            if(Plus::last_weight(u,v,0)<=R){
                ++finals;
                cout<<"class "<<e<<" "<<j<<" "<<key.a<<" "<<key.k<<"\n";
            }
            x=Plus::mul(x,step);
        }
    }
    template<int L,int d,int p>
    u64 project(u64 e,u64 b,int R,const Item& key,u64 len,int q){
        using A=Minus<L>;
        static const I step=A::init(T,1);
        I x=negative<L>(e);
        const Carry<108,d> u(key.y);
        u64 found=0;
        for(u64 i=0;i<len;++i){
            if(!(found>>(i%q)&1)){
                for(int k=key.k%p;k<L;k+=p){
                    const I z=adjust<L>(x,k,b);
                    if(weight(z)<=R && u.compatible(Carry<L,d>(z),key.slack)){
                        found|=u64(1)<<(i%q);
                        break;
                    }
                }
                if(found==(u64(1)<<q)-1)break;
            }
            x=A::mul(x,step);
        }
        return found;
    }
    // Simultaneously handle every feasible phase of the same e.
    void restrict120(u64 e,u64 b,int R,vector<Item>& keys){
        using A=Minus<120>;
        const static I step=A::init(T,1);
        I x=negative<120>(e);
        for(u64 i=0;i<q120;++i){
            const I a=A::trim(x,b);
            // Except when the result is the all-ones word (also 0),
            // adding 2^k changes the weight by 1 minus the length
            // of the cyclic run of ones starting at k.
            bool skip=false;
            const int w=weight(a);
            if(w>=R+7 && w!=119){
                I t=a|(a<<120);
                t&=t>>1;t&=t>>2;t&=t>>4;
                skip=t==0;
            }
            if(!skip){
                for(auto& key:keys)for(int k=key.k%60;k<120;k+=60){
                    const I z=adjust<120>(a,k,0);
                    if(weight(z)>R)continue;
                    Carry<108,12> u(key.y);
                    if(!u.compatible(Carry<120,12>(z),key.slack))continue;
                    key.r55|=u64(1)<<(i%55);
                    key.detail[i%55].emplace_back(z);
                }
            }
            x=A::mul(x,step);
        }
    }
    void process(u64 e,u64 b,int R,Item& key){
        using A=Minus<90>;
        const static I step=A::init(T*base,1);
        const Carry<108,18> u(key.y);
        bool some=false;
        for(u64 v=0;v<base;++v){
            if(!(key.r7>>(v%7)&1)||!(key.r25>>(v%25)&1)||!(key.r55>>(v%55)&1))continue;
            some=true;
            const auto& detail=key.detail.at(v%55);
            I x=negative<90>(e+v*T);
            for(u64 i=v;i<q90;i+=base){
                const I z=adjust<90>(x,key.k%90,b);
                const int cost=weight(z);
                if(cost<=R && u.compatible(Carry<90,18>(z),key.slack)){
                    const Carry<90,30> a(z);
                    for(const auto& c:detail)if(a.compatible(c,R-cost)){
                        last(e,b,R,i,z,key);
                        break;
                    }
                }
                x=A::mul(x,step);
            }
        }
        mid+=some;
    }
    void filter(u64 e,u64 b,int R,I x){
        vector<Item> keys;
        for(int j=0;j<108;++j){
            I y=adjust<108>(x,j,b);
            int t=weight(y);
            if(t>R)continue;
            ++parts;
            for(int k=j%36;k<180;k+=36){
                Item key{j,k,y,R-t,0,0,0,{}};
                if(!project<72,36,36>(e,b,R,key,q72,1))continue;
                key.r7=project<84,12,12>(e,b,R,key,q84,7);
                if(!key.r7)continue;
                key.r25=project<100,4,20>(e,b,R,key,q100,25);
                if(!key.r25)continue;
                keys.push_back(key);
            }
        }
        if(keys.empty())return;
        ++rows;early+=keys.size();
        restrict120(e,b,R,keys);
        for(auto& key:keys)if(key.r55)process(e,b,R,key);
    }
    void run(u64 only){
        using A=Minus<108>;
        I x=negative<108>(6);
        int z=205*729%1024;
        for(u64 e=6;e<T+6;e+=2){
            if((!only||e==only)&&!(z&(z>>1)&(z>>2))){
                int b=2,w=0;
                for(int i=0;i<10;++i){
                    int c=2-__builtin_popcount((z*4>>i)&7);
                    assert(c>=0);b+=c<<i;w+=c;
                }
                assert((7*z+b)%1024==0);
                filter(e,b,H-w,x);
            }
            x=A::mul(x,9);z=z*9%1024;
        }
        cout<<"H "<<H<<" only "<<only<<" parts "<<parts<<" rows "<<rows
            <<" early "<<early<<" middle "<<mid<<" partners "<<partners
            <<" trials "<<partners*12499<<" classes "<<finals<<"\n";
    }
};
int main(int argc,char**argv){
    Search s{};
    s.H=argc>1?stoi(argv[1]):35;
    assert(15<=s.H && s.H<=50);
    s.run(argc>2?stoull(argv[2]):0);
}

