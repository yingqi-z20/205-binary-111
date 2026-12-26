// Integer bounds on 2^x for a binary fraction x in [0,1).
#pragma once
#include <cstdint>
using u64 = uint64_t;
using wide = unsigned __int128;
constexpr int bits=62, cap=64, step=16;
constexpr u64 unit=u64(1)<<bits;
static u64 mul(u64 a,u64 b) { return u64((wide(a)*b)>>bits); }
static u64 root(u64 a) { // floor(sqrt(a/2^bits) * 2^bits)
    u64 l=unit,h=2*unit;
    const wide x=wide(a)<<bits;
    while(l+1<h) {
        u64 m=(l+h)>>1;
        if(wide(m)*m<=x) l=m;
        else h=m;
    }
    return l;
}
static u64 powers[cap/step][1<<step];
static void tables() {
    u64 x=2*unit;
    for(auto& t:powers) {
        t[0]=unit;
        for(int k=step-1;k>=0;--k) {
            x=root(x);
            for(int j=0;j<(1<<step);j+=2<<k)t[j+(1<<k)]=mul(t[j],x);
        }
    }
}
static u64 lower64(u64 t) { // evaluate a lower bound at t / 2^64
    u64 v=powers[0][t>>48];
    v=mul(v,powers[1][(t>>32)&65535u]);
    if(uint32_t(t))v=mul(v,powers[2][(t>>16)&65535u]);
    if(uint16_t(t))v=mul(v,powers[3][uint16_t(t)]);
    return v;
}
// Prefixes of ell digits include the leading 1.
static bool any_word(u64 lo,u64 hi) {
    while(lo<=hi) {
        u64 t=lo & (lo>>1) & (lo>>2);
        if(!t)return true;
        int b=66-__builtin_clzll(t);
        lo=((lo>>b)+1)<<b;
    }
    return false;
}
