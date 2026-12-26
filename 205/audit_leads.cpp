// Audit both large Leading tables in hilo.cpp with independent interval bounds.
#define HILO_NO_MAIN
#include "hilo.cpp"

// For 0<x<1, bound -log(1-x) using consecutive powers of x.
struct Interval { Q lo,hi; };
static Interval neg_log(Q x,int count) {
    x.canonicalize();
    require(0<x && x<1);
    Q p=x,s=0;
    for(int j=1;j<=count;++j) {s+=p/j;p*=x;}
    return {s,s+p/((count+1)*(1-x))};
}
static Z as_z(D n) {
    Z hi=static_cast<unsigned long>(n>>64),lo=static_cast<unsigned long>(n);
    return (hi<<64)+lo;
}
static void confirm_log(D w,const Interval& x,const Interval& l){
    Z scale=Z(1)<<128;
    require(x.lo*scale>=as_z(w)*l.hi);
    require(x.hi*scale<(as_z(w)+1)*l.lo);
}
static U root_step(U q,const Interval& l){
    const Z scale=Z(1)<<92;
    U a=0,b=U(1)<<63;
    auto cmp=[&](U d){
        Z t=static_cast<unsigned long>(d);
        Interval y=neg_log(Q(t,scale+t),4);
        if((unsigned long)q*y.hi<l.lo) return -1;
        require((unsigned long)q*y.lo>l.hi);
        return 1;
    };
    require(cmp(b)==1);
    while(a+1<b){
        U c=(a+b)/2;
        if(cmp(c)<0) a=c;
        else b=c;
    }
    require(cmp(a)<0 && cmp(a+1)>0);
    return a;
}
static void audit(U J){
    Leading f;
    f.build(41,J,30);
    const Interval l=neg_log(Q(1,2),210);
    const Interval x=neg_log(Q(1,9),100),y=neg_log(Q(821,1845),210);
    confirm_log(f.beta,x,l);
    confirm_log(f.gamma,y,l);
    require(l.hi<Q(7,10));
    U q=f.q,H=U(1)<<30;
    const Z P=Z(1)<<41,scale=Z(1)<<128;
    const Z whole=as_z(f.beta)*P/scale;
    Q e=Q(63,500)/(unsigned long)J;
    require((x.lo*P/l.hi-whole)*(unsigned long)q-(unsigned long)f.a > -e);
    require((x.hi*P/l.lo-whole)*(unsigned long)q-(unsigned long)f.a <  e);
    require((unsigned long)q*(P+(Z(1)<<64))*1000<scale);
    // 2 H (exp(0.63 log(2) / q)-1)<1 by exp(u)<=1/(1-u).
    require(441*(2*H+1)<1000*q);
    const U d=root_step(q,l);
    D w=D(1)<<92;
    U needed=0,uncertain=0,full=0,idx=0;
    for(U z=0;z<q;++z){
        // Check that the traversal actually visits every index exactly once.
        require((f.a*idx)%q==z);
        const bool flag=f.sieve.get(idx);
        full+=flag;
        U a=U(w>>62),b=U((w+6*q)>>62);
        require(H<=a && a<=b && b<=a+1);
        uncertain+=a!=b;
        // Alternative test on every possible neighboring leading integer.
        for(U i=a-1;i<=b+1;++i){
            if(((i<<2)&(i<<1)&i)==0){
                ++needed;
                require(flag);
                break;
            }
        }
        if(z+1<q) {
            const D p=(w>>64)*d+((D(U(w))*d)>>64);
            w+=p>>28;
            require((w>>93)==0);
        }
        idx+=f.recip;
        if(idx>=q)idx-=q;
    }
    require(idx==0 && f.allowed==full);
    require((J==4096&&q==1073727896&&full==127115168) ||
            (J==32768&&q==1073505192&&full==127088694));
    // All cyclic windows that wrap must use a copy of the original bits.
    for(U i=0;i<J;++i)require(f.sieve.get(q+i)==f.sieve.get(i));
    std::printf("J=%llu q=%llu step92=%llu uncertain=%llu needed=%llu full=%llu excluded_safe=0\n",
        1ULL*J,1ULL*q,1ULL*d,1ULL*uncertain,1ULL*needed,1ULL*full);
    std::fflush(stdout);
}
int main(){
    auto start=Clock::now();
    audit(4096);
    audit(32768);
    std::fprintf(stderr,"completed both tables in %.3f s\n",elapsed(start));
}
