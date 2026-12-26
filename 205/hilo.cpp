// Leading and trailing filters for X = 205 * 9^(i+1), 0 <= i < 2^B.
// All bounds, including the leading-digit filter, use integer arithmetic.
// c++ -std=c++17 -O3 -pthread hilo.cpp -lgmpxx -lgmp -o hilo
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <thread>
#include <vector>
#include <gmpxx.h>
using Z=mpz_class;
using Q=mpq_class;
using U=std::uint64_t;
using D=unsigned __int128;
using Clock=std::chrono::steady_clock;
using Wide=std::array<U,8>;
static_assert(sizeof(unsigned long)==8 && GMP_NUMB_BITS==64);
static void require(bool ok){if(!ok)std::abort();}
static double elapsed(Clock::time_point t){
    return std::chrono::duration<double>(Clock::now()-t).count();
}
static D low(const Z& x){
    return D(mpz_getlimbn(x.get_mpz_t(),0))|(D(mpz_getlimbn(x.get_mpz_t(),1))<<64);
}
static U high(D x){return U(x>>64);}
template<typename T> static T hit(T x){return x&(x>>1)&(x>>2);}
static U mask(int k){return (U(1)<<k)-1;}

// Rational bounds for log((1+t)/(1-t)), 0<t<=1/3.
struct Bounds {Q lower,upper;};
static Bounds logarithm(int numerator,int denominator){
    Q z(numerator,denominator);
    z.canonicalize();
    require(z>0 && 3*z<=1);
    Q w=2*z,s=0;
    for(int j=1;j<=255;j+=2){s+=w/j;w*=z*z;}
    return {s,s+w/(257*(1-z*z))};
}
static Z floor_pos(const Q& x){return x.get_num()/x.get_den();}
static D fixed128(const Bounds& a,const Bounds& b){
    Z unit=Z(1)<<128;
    Z u=floor_pos(a.lower*unit/b.upper),v=floor_pos(a.upper*unit/b.lower);
    require(u==v && u>=0 && u<unit);
    return low(u);
}
struct Bits {
    std::vector<U> data;
    void make(U n,U wrap){data.assign((n+wrap+63)/64+2,0);}
    void mark(U j){data[j/64]|=U(1)<<(j%64);}
    bool get(U j) const{return (data[j/64]>>(j%64))&1;}
    void extend(U n,U wrap){for(U j=0;j<wrap;++j)if(get(j%n))mark(n+j);}
    U word(U j) const{
        U a=j/64,b=j%64;
        return (data[a]>>b)|((data[a+1]<<(63-b))<<1);
    }
};
struct Leading {
    D beta,gamma;
    U q=0,a=0,recip=0,allowed=0,H=0,step=0;
    int exponent_bits=0;
    Bits sieve;
    void build(int r,U J,int h){
        exponent_bits=h;
        H=U(1)<<h;
        const Bounds log2=logarithm(1,3);
        beta=fixed128(logarithm(1,17),log2); // log_2(9/8)
        gamma=fixed128(logarithm(821,2869),log2); // log_2(1845/1024)
        const U rot=high(beta<<r);
        for(q=H-1;q>=3*H/4;--q){
            const D x=D(rot)*q;
            U f=U(x);
            if(std::min(f,U(0)-f)>(U(1)<<61)/J)continue;
            a=high(x+(D(1)<<63));
            if(std::gcd(a,q)==1)break;
        }
        require(q>=3*H/4 && q<H);
        Z inv,aa=(unsigned long)a,qq=(unsigned long)q;
        require(mpz_invert(inv.get_mpz_t(),aa.get_mpz_t(),qq.get_mpz_t()));
        recip=inv.get_ui();
        require((recip*a)%q==1);
        Q t=log2.lower/qq,sum=0,term=1;
        for(int i=1;i<=5;++i){term*=t/i;sum+=term;}
        Z S=Z(1)<<63;
        step=floor_pos(sum*S).get_ui();
        // Certify the upper error of the exponential approximation too.
        Q u=log2.upper/qq,total=0;
        term=1;
        for(int i=1;i<=5;++i){term*=u/i;total+=term;}
        require((total+term*u/(6*(1-u)))*S<Z((unsigned long)step)+2);
        U val=U(1)<<63, index=0;
        sieve.make(q,J);
        for(U z=0;z<q;++z){
            U y=val>>(63-h);
            for(U m=y-2;m<=y+4;++m){
                if(!hit(m)){
                    sieve.mark(index);
                    ++allowed;
                    break;
                }
            }
            if(z+1<q){
                U add=U((D(val)*step)>>63);
                require(val+add>=val);
                val+=add;
            }
            index+=recip;
            if(index>=q)index-=q;
        }
        require(index==0);
        sieve.extend(q,J);
    }
    U shift(U r) const {
        U phase=high(gamma+beta*r);
        U b=high(D(q)*phase+(D(1)<<63));
        return (b*recip)%q;
    }
};

struct Powers {
    std::vector<D> bottom;
    std::vector<Wide> all;
    void build(int shift,int length,int start){
        const Z mod=Z(1)<<512,window=mod-1;
        Z step=9,x=start;
        for(int i=0;i<shift;++i)step=step*step&window;
        U n=U(1)<<length;
        bottom.resize(n);
        all.resize(n);
        for(U a=0;a<n;++a){
            bottom[a]=low(x);
            for(int j=0;j<8;++j)all[a][j]=mpz_getlimbn(x.get_mpz_t(),j);
            x=x*step&window;
        }
    }
};
template<int limbs> static inline Wide multiply(const Wide& x,const Wide& y){
    Wide v{};
    for(int a=0;a<limbs;++a){
        D t=0;
        for(int b=0;b<limbs-a;++b){
            t+=D(x[a])*y[b]+v[a+b];
            v[a+b]=U(t);t>>=64;
        }
    }
    return v;
}
template<int limbs> static inline int first(const Wide& x){
    for(int j=0;j<limbs;++j){
        D w=x[j];
        if(j+1<limbs)w|=D(x[j+1])<<64;
        U z=U(hit(w));
        if(z)return 64*j+__builtin_ctzll(z);
    }
    return 64*limbs;
}
struct Counts {
    U seeds=0,rows=0,join=0,medium=0,tail=0,wide=0,open=0,first_m=0;
    int maxpos=-1;
    void update(int p,U m){
        if(p>maxpos||(p==maxpos && m<first_m)){maxpos=p;first_m=m;}
    }
    void merge(const Counts& s){
        seeds+=s.seeds;rows+=s.rows;join+=s.join;medium+=s.medium;
        tail+=s.tail;wide+=s.wide;open+=s.open;
        update(s.maxpos,s.first_m);
    }
};
struct Scan {
    int B,L,A,h,na,nb,nc,r;
    U J,C,end,begin;
    Leading highbits;
    Powers p0,p1,p2,p3;
    std::vector<U> good;
    std::atomic<U> next{0};
    bool setup(int bits,int lowbits,int secondary,int lead,U start,U stop){
        B=bits;L=lowbits;A=secondary;h=lead;
        r=L-3;
        na=A-3;nb=(r-na)/2;nc=r-na-nb;
        if(B<18||B>60||L<16||L>52||A<10||A>24||A>=L-1||
           h<16||h>30||B-r<6||B-r>18||std::max(nb,nc)>20)return false;
        J=U(1)<<(B-r);
        begin=start;end=std::min(stop,U(1)<<na);
        if(begin>=end)return false;
        next.store(begin);
        highbits.build(r,J,h);
        p0.build(0,na,1845);
        p1.build(na,nb,1);
        p2.build(na+nb,nc,1);
        p3.build(r,B-r,1);
        C=U((p3.bottom[1]-1)>>L);
        require((C&1) && !(U(p3.bottom[1]-1)&mask(L)));
        for(U i=0;i<(U(1)<<A);++i)if(!hit(i))good.push_back(i);
        return true;
    }
    template<int limbs> Wide recompute(U a,U b,U c,U d) const {
        return multiply<limbs>(multiply<limbs>(p0.all[a],p1.all[b]),
                               multiply<limbs>(p2.all[c],p3.all[d]));
    }
    void verify(U a,U b,U c,U j,U row,D bottom,Counts& s) const{
        ++s.tail;
        auto z=recompute<3>(a,b,c,j);
        require((D(z[0])|(D(z[1])<<64))==bottom);
        U m=2*(1+row+(j<<r));
        int p=first<3>(z);
        if(p==192){
            ++s.wide;
            auto t=recompute<8>(a,b,c,j);
            require(t[0]==z[0] && t[1]==z[1] && t[2]==z[2]);
            p=first<8>(t);
            if(p==512){
                ++s.open;
                std::fprintf(stderr,"Unresolved m=%llu\n",1ULL*m);
            }
        }
        require(p>=126);
        s.update(p,m);
    }
    void worker(Counts& out){
        Counts s;
        Bits second;
        const U lowmask=mask(L),othermask=mask(A);
        for(;;){
            U a=next.fetch_add(1,std::memory_order_relaxed);
            if(a>=end)break;
            D x=p0.bottom[a];
            if(hit(U(x)&othermask))continue;
            ++s.seeds;
            U d=U(x)*C;
            U inv=1;
            for(int k=1;k<A;k*=2)inv*=2-d*inv;
            require(((d*inv)&othermask)==1);
            second.make(U(1)<<A,J);
            for(U y:good)second.mark((y*inv)&othermask);
            second.extend(U(1)<<A,J);
            for(U b=0;b<p1.bottom.size();++b){
                D y=x*p1.bottom[b];
                if(hit(U(y)&mask(A+nb)))continue;
                for(U c=0;c<p2.bottom.size();++c){
                    D z=y*p2.bottom[c];
                    if(hit(U(z)&lowmask))continue;
                    U row=a+(b<<na)+(c<<(na+nb));
                    ++s.rows;
                    U i0=highbits.shift(row),j0=(U(z>>L)*inv)&othermask;
                    U base=U(z>>(L-2)),delta=4*C*U(z);
                    for(U j=0;j<J;j+=64){
                        U flags=highbits.sieve.word(i0+j)&second.word(j0+j);
                        for(;flags;flags&=flags-1){
                            ++s.join;
                            U u=j+__builtin_ctzll(flags);
                            U w=base+u*delta;
                            if(hit(w)&lowmask)continue;
                            ++s.medium;
                            D live=z*p3.bottom[u];
                            if(hit(live))continue;
                            verify(a,b,c,u,row,live,s);
                        }
                    }
                }
            }
        }
        out=s;
    }
};
#ifndef HILO_NO_MAIN
int main(int argc,char** argv){
    if(argc<6||argc>8){
        std::fprintf(stderr,"Usage: hilo B L A HIGH_BITS THREADS [START=0] [STOP=2^(A-3)]\n");
        return 2;
    }
    auto start=Clock::now();
    Scan task;
    int nt=std::atoi(argv[5]);
    if(nt<1||nt>16||!task.setup(std::atoi(argv[1]),std::atoi(argv[2]),std::atoi(argv[3]),
         std::atoi(argv[4]),argc>6?std::strtoull(argv[6],nullptr,10):0,
         argc>7?std::strtoull(argv[7],nullptr,10):U(1)<<24))return 2;
    auto& f=task.highbits;
    std::printf("bits=%d L=%d A=%d lead=%d begin=%llu end=%llu J=%llu\n",
        task.B,task.L,task.A,task.h,1ULL*task.begin,1ULL*task.end,1ULL*task.J);
    std::printf("q=%llu numerator=%llu inverse=%llu step=%llu allowed=%llu setup=%.3f\n",
        1ULL*f.q,1ULL*f.a,1ULL*f.recip,1ULL*f.step,1ULL*f.allowed,elapsed(start));
    std::fflush(stdout);
    auto t=Clock::now();
    std::vector<std::thread> jobs;
    std::vector<Counts> parts(nt);
    for(auto& p:parts)jobs.emplace_back(&Scan::worker,&task,std::ref(p));
    for(auto& j:jobs)j.join();
    Counts all;
    for(auto& p:parts)all.merge(p);
    std::printf("seeds=%llu rows=%llu both=%llu medium=%llu no128=%llu no192=%llu "
          "no512=%llu max=%d first_m=%llu scan=%.3f\n",
          1ULL*all.seeds,1ULL*all.rows,1ULL*all.join,1ULL*all.medium,1ULL*all.tail,
          1ULL*all.wide,1ULL*all.open,all.maxpos,1ULL*all.first_m,elapsed(t));
    return all.open?1:0;
}
#endif
