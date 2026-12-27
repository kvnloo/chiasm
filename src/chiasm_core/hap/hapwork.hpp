#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <htslib/sam.h>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <vector>

namespace hap {
// Read size is a cost estimate, never an observation filter. Indexed BAM
// chunks use virtual offsets. A CRAM index supplies no such estimate;
// all tasks then have equal weight and are dispatched in request order.
using Charge=std::uint64_t;
inline Charge volume(samFile* fp,hts_idx_t* idx,int tid,std::int64_t lo,std::int64_t hi) {
    if(fp->format.format!=bam)return 1;
    std::unique_ptr<hts_itr_t,decltype(&hts_itr_destroy)> it(sam_itr_queryi(idx,tid,lo,hi),&hts_itr_destroy);
    if(!it || !it->off)return 1;
    Charge n=0;
    for(int j=0;j<it->n_off;++j){
        const auto& p=it->off[j];
        if(p.v>p.u)n+=p.v-p.u;
    }
    return std::max<Charge>(1,n);
}

// Non-blocking heavy-first memory-packing dispatcher:
//  - Starts the heaviest remaining chunk when live == 0 (or whenever it fits
//    in target - live), pairing heavy chunks early with light chunks.
//  - Never holds a worker idle: if no chunk fits in target - live, dispatches
//    the smallest remaining chunk.
class Dispatch {
    std::mutex mu;
    std::multimap<Charge,size_t> queue;
    long double target=0,live=0;
    void restore(Charge x) {
        std::lock_guard guard(mu);
        live-=x;
    }
public:
    explicit Dispatch(const std::vector<Charge>& work,int threads) {
        long double sum=0,square=0;
        for(size_t i=work.size();i--;) {
            const Charge n=std::max<Charge>(work[i],1);
            queue.emplace(n,i);
            target=std::max<long double>(target,n);
            sum+=n;
            square+=static_cast<long double>(n)*n;
        }
        if(sum>0) target=std::max(target,std::ceil(std::max(1,threads)*square/sum));
    }
    void abort() {}
    struct Ticket {
        Dispatch& host;
        size_t index;
        Charge cost;
        Ticket(Dispatch& h,size_t i,Charge c):host(h),index(i),cost(c){}
        Ticket(const Ticket&)=delete;
        ~Ticket(){if(cost)host.restore(cost);}
        explicit operator bool()const{return cost!=0;}
    };
    Ticket take(){
        std::lock_guard hold(mu);
        if(queue.empty()) return {*this,0,0};
        const long double space=target-live;
        auto it=queue.begin();
        if(live<=0.0L) {
            it=std::prev(queue.end());
        } else if(space>=it->first) {
            it=space>=queue.rbegin()->first ? std::prev(queue.end()) :
               std::prev(queue.upper_bound(static_cast<Charge>(space)));
        }
        auto [cost,i]=*it;
        live+=cost; queue.erase(it);
        return {*this,i,cost};
    }
};
} // namespace hap
