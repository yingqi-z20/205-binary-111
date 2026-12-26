// Directed graph of angular intervals, with one edge per possible base-B digit.
// Vertices must be strictly increasing, with values in [0,q).
#pragma once
#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>
struct Stats {
    uint64_t calls=0,nodes=0,kept=0,graphs=0,peak=0,period=0;
};


template<class T, bool dyadic=false>
struct OrbitGraph {
    using Words=std::vector<T>;
    struct Vertex {
        T x;
        int first=0,count=0;
        int order=-1,low=-1,component=-1;
    };
    struct Frame {int v,k;};
    std::vector<Vertex> g;
    std::vector<int> pending,out;
    std::vector<Frame> path;
    std::vector<Words> branch;
    void edges(int B,T q) {
        out.clear();
        int j=0;
        T prev=q,base=0;
        for(auto& a:g) {
            a.first=int(out.size());
            T x=B*a.x;
            if constexpr (dyadic) x&=q-1;
            else {
                while(x-base>=q)base+=q;
                x-=base;
            }
            if(x<prev)j=0;
            prev=x;
            while(j<int(g.size()) && g[j].x<x)++j;
            for(int i=j;i<int(g.size()) && g[i].x<x+B;++i)out.push_back(i);
            if(x+B>q) { // may wrap more than once at the first few levels
                for(T v=q;v<x+B;v+=q)
                    for(int i=0;i<int(g.size()) && g[i].x<x+B-v;++i)out.push_back(i);
            }
            a.count=int(out.size())-a.first;
        }
    }
    void components(Stats& st) { // iterative Tarjan
        int order=0,nc=0;
        branch.clear();
        pending.clear();path.clear();
        auto push=[&](int i) {
            g[i].low=g[i].order=order++;
            pending.push_back(i);
            path.push_back({i,0});
        };
        for(int start=0;start<int(g.size());++start) {
            if(g[start].order!=-1)continue;
            push(start);
            while(!path.empty()) {
                auto& f=path.back();
                int v=f.v;
                auto& a=g[v];
                if(f.k<a.count) {
                    int k=out[a.first+f.k++];
                    if(g[k].order==-1)push(k);
                    else if(g[k].component==-1)a.low=std::min(a.low,g[k].order);
                    continue;
                }
                if(a.order==a.low) {
                    int end=int(pending.size())-1;
                    while(pending[end]!=v)--end;
                    for(int i=end;i<int(pending.size());++i)g[pending[i]].component=nc;
                    bool many=false,cyclic=false;
                    for(int i=end;i<int(pending.size());++i) {
                        auto& z=g[pending[i]];
                        int degree=0;
                        for(int l=0;l<z.count;++l)
                            degree+=g[out[z.first+l]].component==nc;
                        if(degree>0)cyclic=true;
                        if(degree>1){many=true;break;}
                    }
                    if(many) {
                        Words w;
                        w.reserve(pending.size()-end);
                        for(int i=end;i<int(pending.size());++i)w.push_back(g[pending[i]].x);
                        std::sort(w.begin(),w.end());
                        st.kept+=w.size();
                        ++st.graphs;
                        branch.push_back(std::move(w));
                    } else if(cyclic) {
                        st.period=std::max<uint64_t>(st.period,pending.size()-end);
                    }
                    pending.resize(end);
                    ++nc;
                }
                int low=a.low;
                path.pop_back();
                if(!path.empty()) {
                    auto& parent=g[path.back().v];
                    parent.low=std::min(parent.low,low);
                }
            }
        }
    }
};
