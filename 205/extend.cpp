// A segment of the j variable in the leading/trailing filter of hilo.cpp.
// Small independent comparison: ./extend 20 16 11 18 1 0 256 0 128
#define HILO_NO_MAIN
#include "hilo.cpp"

struct Range : Scan {
    U jfirst, jlast;
    bool slow=false;

    // A direct reference for small parts. This skips neither the boundary
    // test nor the high-bit filter when comparing the two implementations.
    void simple(D z,U a,U b,U c,U row,U h0,U j0,U inv,Counts& s) const {
        (void)j0;
        (void)inv;
        for(U u=jfirst;u<jlast;u++){
            D value=z*p3.bottom[u];
            if(!highbits.sieve.get(h0+u))continue;
            if(hit(U(value>>(L-2))&mask(A+2)))continue;
            ++s.join;
            if(hit(U(value>>(L-2))&(L>=31?~U(0):mask(2*L+2))))continue;
            ++s.medium;
            if(!hit(value))verify(a,b,c,u,row,value,s);
        }
    }
    void worker(Counts& out) {
        Counts s;
        Bits second;
        const U lowmask=mask(L),othermask=mask(A);
        const U testmask=L>=31 ? ~U(0) : mask(2*L+2);
        std::vector<std::uint32_t> list(J);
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
                    if(slow){ simple(z,a,b,c,row,i0,j0,inv,s); continue; }
                    U base=U(z>>(L-2)),delta=4*C*U(z);
                    U filter=~U(0);
                    if(base&2){
                        if(base&1)filter=U(0x5555555555555555ULL)<<(j0&1);
                        else filter=~(U(0x1111111111111111ULL)<<((3*inv-j0)&3));
                    }
                    // Shifted right by L-2, the cubic error vanishes modulo 2^(2L+2).
                    // quad*u*(u-1) is the quadratic term after this shift.
                    U quad=(C*delta)<<(L-1);
                    U count=0;
                    for(U j=jfirst;j<jlast;j+=64){
                        U flags=highbits.sieve.word(i0+j)&second.word(j0+j)&filter;
                        s.join+=__builtin_popcountll(flags);
                        for(;flags;flags&=flags-1){
                            U u=j+__builtin_ctzll(flags);
                            U w=base+u*delta+quad*(u*(u-1));
                            list[count]=std::uint32_t(u);
                            count+=(hit(w&testmask)==0);
                        }
                    }
                    s.medium+=count;
                    for(U k=0;k<count;k++){
                        U u=list[k];
                        D live=z*p3.bottom[u];
                        if(!hit(live))verify(a,b,c,u,row,live,s);
                    }
                }
            }
        }
        out=s;
    }
};

int main(int argc,char** argv){
    if(argc<10||argc>11){
        std::fprintf(stderr,"Usage: extend B L A LEAD THREADS START STOP JFIRST JLAST [SLOW=0]\n");
        return 2;
    }
    auto start=Clock::now();
    Range task;
    const int nt=std::atoi(argv[5]);
    if(nt<1||nt>12||!task.setup(std::atoi(argv[1]),std::atoi(argv[2]),std::atoi(argv[3]),
         std::atoi(argv[4]),std::strtoull(argv[6],nullptr,10),std::strtoull(argv[7],nullptr,10)))return 2;
    task.jfirst=std::strtoull(argv[8],nullptr,10);
    task.jlast=std::strtoull(argv[9],nullptr,10);
    task.slow=argc==11&&std::atoi(argv[10])!=0;
    require(task.jfirst<task.jlast && task.jlast<=task.J && (task.jfirst|task.jlast)%64==0);
    const auto& f=task.highbits;
    std::printf("bits=%d L=%d A=%d lead=%d begin=%llu end=%llu J=%llu jfirst=%llu jlast=%llu slow=%d\n",
        task.B,task.L,task.A,task.h,1ULL*task.begin,1ULL*task.end,1ULL*task.J,
        1ULL*task.jfirst,1ULL*task.jlast,int(task.slow));
    std::printf("q=%llu numerator=%llu inverse=%llu step=%llu allowed=%llu setup=%.3f\n",
        1ULL*f.q,1ULL*f.a,1ULL*f.recip,1ULL*f.step,1ULL*f.allowed,elapsed(start));
    std::fflush(stdout);
    auto t=Clock::now();
    std::vector<std::thread> jobs;
    std::vector<Counts> parts(nt);
    for(auto& p:parts)jobs.emplace_back(&Range::worker,&task,std::ref(p));
    for(auto& j:jobs)j.join();
    Counts all;
    for(auto& p:parts)all.merge(p);
    std::printf("seeds=%llu rows=%llu both=%llu medium=%llu no128=%llu no192=%llu "
          "no512=%llu max=%d first_m=%llu scan=%.3f\n",
          1ULL*all.seeds,1ULL*all.rows,1ULL*all.join,1ULL*all.medium,1ULL*all.tail,
          1ULL*all.wide,1ULL*all.open,all.maxpos,1ULL*all.first_m,elapsed(t));
    return all.open?1:0;
}
