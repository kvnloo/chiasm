#pragma once
#include <unordered_set>
#include <span>
#include "sv_registration.hpp"

namespace chiasm::junction::fragment {

// A generalized suffix automaton. State v describes an equivalence class
// of words with the same set of right endpoints. Reset to the root *at*
// each read and each unknown base, never adding a transition across it.
// Propagating through suffix links gives both multiplicity and recurrence
// on independent physical molecules. No read-to-read overlap matrix.
class Contexts {
    friend class Bridge;
    static constexpr int empty=-1, recurrent=-2, guide=-3;
    struct Node {
        int next[4]{};
        int parent=-1, length=0, count=0, owner=empty, supplied=0;
        void observe(int id) {
            if(owner==empty) owner=id;
            else if(id!=owner) owner=recurrent;
        }
    };
    std::vector<Node> states;
    size_t longest=0;
    int split(int v,int c,int u) {
        if(states[u].length==states[v].length+1) return u;
        int clone=int(states.size());
        states.push_back(states[u]);
        states[clone].length=states[v].length+1;
        states[clone].count=states[clone].supplied=0;
        states[clone].owner=empty;
        do {
            states[v].next[c]=clone;
            v=states[v].parent;
        } while(v>=0 && states[v].next[c]==u);
        states[u].parent=clone;
        return clone;
    }
    int add(int v,int c) {
        if(int u=states[v].next[c]) return split(v,c,u);
        int u=int(states.size());
        states.emplace_back();
        states[u].length=states[v].length+1;
        while(v>=0 && !states[v].next[c]) {
            states[v].next[c]=u;
            v=states[v].parent;
        }
        int p=v<0 ? 0 : split(v,c,states[v].next[c]);
        states[u].parent=p;
        return u;
    }
    void append(std::string_view s,int id,bool reverse) {
        longest=std::max(longest,s.size());
        int v=0;
        for(size_t j=0;j<s.size();++j) {
            int c=base2idx(s[reverse?s.size()-1-j:j]);
            if(c<0) { v=0; continue; }
            v=add(v,c);
            // The reference provides a route across an ordinary gap in
            // coverage. It is not an independent template, and never
            // licenses an anchor in the absence of two actual molecules.
            if(id==guide){ ++states[v].supplied; continue; }
            states[v].observe(id==empty ? int(j) : id);
            ++states[v].count;
        }
    }
    void finish() {
        std::vector<int> counts(longest+1),order(states.size());
        for(const auto& v:states) ++counts[v.length];
        std::partial_sum(counts.begin(),counts.end(),counts.begin());
        for(int i=0;i<int(states.size());++i) order[--counts[states[i].length]]=i;
        for(size_t i=order.size()-1;i>0;--i) {
            const auto& u=states[order[i]];
            auto& v=states[u.parent];
            v.count+=u.count;
            v.supplied+=u.supplied;
            if(u.owner!=empty) v.observe(u.owner);
        }
    }
    void prepare(size_t n) {
        // A letter adds at most one fresh state and one clone.
        if(n>size_t((std::numeric_limits<int>::max()-1)/2))
            throw std::length_error("Too many bases for one fragment index");
        states.reserve(2*n+1);
        states.emplace_back();
    }
    int step(int v,int c,int& len,bool require_repeat) const {
        if(c>=0) while(v>=0) {
            int u=states[v].next[c];
            if(u && (!require_repeat || states[u].owner==recurrent)) {
                ++len;
                return u;
            }
            v=states[v].parent;
            if(v>=0) len=states[v].length;
        }
        len=0;
        return 0;
    }
public:
    explicit Contexts(std::string_view ref) {
        prepare(ref.size());
        append(ref,empty,false);
        finish();
    }
    Contexts(const std::vector<Read>& reads,std::span<const size_t> ids,bool reverse,std::string_view prior={}) {
        size_t total=prior.size();
        for(auto i:ids) total+=reads[i].bases.size();
        prepare(total);
        for(auto i:ids) {
            const auto& r=reads[i];
            if(r.molecule>size_t(std::numeric_limits<int>::max()))
                throw std::length_error("Too many local template identities");
            append(r.bases,int(r.molecule),reverse);
        }
        append(prior,guide,reverse);
        finish();
    }
    struct Anchor {
        int ref,query,n;
        int end() const { return ref+n; }
        int stop() const { return query+n; }
    };
    // Maximal pairs exact in the copy and unique in the local reference.
    std::vector<Anchor> anchors(std::string_view s,int k) const {
        std::vector<Anchor> out;
        int v=0,len=0;
        for(int i=0;i<int(s.size());++i) {
            v=step(v,base2idx(s[i]),len,false);
            if(len<k || states[v].count!=1) continue;
            if(i+1<int(s.size())) {
                int next=base2idx(s[i+1]);
                if(next>=0 && states[v].next[next]) continue;
            }
            out.push_back({states[v].owner+1-len,i+1-len,len});
        }
        return out;
    }
    // A center must contain one full identifying word on either side of
    // the observed discontinuity. Keep equal maxima, not the leftmost.
    void centers(std::string_view s,int at,int k,std::set<std::string>& out) const {
        int v=0,len=0,best=0;
        std::vector<int> ends;
        for(int i=0;i<int(s.size());++i) {
            v=step(v,base2idx(s[i]),len,true);
            if(i+1<at+k || i+1-len>at-k || len<best) continue;
            if(len>best) { best=len; ends.clear(); }
            ends.push_back(i+1);
        }
        for(int end:ends) out.emplace(s.substr(end-best,best));
    }
    // At the longest recurrent suffix, continue with its most frequent
    // recurrent base. An unresolved fork or repeated continuation state
    // terminates this arm. A return to the reference consumes one read's
    // worth of consecutive uniquely placed words, not a single lucky hit.
    template<class Lookup>
    void grow(std::string& walk,int k,int length,bool reverse,Lookup locate) const {
        int v=0,len=0,previous=0,run=0;
        for(char x:walk) v=step(v,base2idx(x),len,true);
        std::unordered_set<int> visited;
        while(len>=k && visited.insert(v).second) {
            int count=0,letter=-1;
            for(int c=0;c<4;++c) {
                int u=states[v].next[c];
                if(!u || states[u].owner!=recurrent) continue;
                int n=states[u].count;
                if(n>count) { count=n; letter=c; }
                else if(n==count) letter=-1;
            }
            if(!count) { v=states[v].parent; len=states[v].length; continue; }
            if(letter<0) break;
            walk+=idx2base(letter);
            ++len;
            v=states[v].next[letter];
            auto word=std::string_view(walk).substr(walk.size()-k);
            int pos=locate(word);
            if(pos<0) { run=0; continue; }
            run=run && pos==previous+(reverse?-1:1) ? run+1 : k;
            previous=pos;
            if(run>=length) break;
        }
    }
};

// Read strings are stored in alignment orientation. The second index is
// read backwards, without complementing: it reconstructs the prefix.
inline std::set<std::string> assemble(const std::vector<Read>& reads,
        std::span<const size_t> ids,std::span<const Seed> cuts,
        std::string_view reference,int k,int length) {
    std::unordered_map<std::string_view,int> positions;
    for(size_t i=0;i+k<=reference.size();++i) {
        auto [p,fresh]=positions.try_emplace(reference.substr(i,k),int(i));
        if(!fresh) p->second=-1;
    }
    auto locate=[&](std::string_view s){
        auto it=positions.find(s);
        return it==positions.end() ? -1 : it->second;
    };
    std::map<std::string,std::string> walks;
    {
        const Contexts right(reads,ids,false);
        std::set<std::string> centers;
        for(auto& m:cuts) right.centers(reads[m.read].bases,m.aligned,k,centers);
        for(auto& s:centers) {
            auto& w=walks[s]; w=s;
            right.grow(w,k,length,false,locate);
        }
    }
    std::set<std::string> proposals;
    if(walks.empty()) return proposals;
    const Contexts left(reads,ids,true);
    std::string scratch;
    for(const auto& [center,suffix]:walks) {
        std::string prefix(center.rbegin(),center.rend());
        left.grow(prefix,k,length,true,[&](std::string_view word){
            scratch.assign(word.rbegin(),word.rend());
            return locate(scratch);
        });
        prefix.erase(0,center.size());
        std::reverse(prefix.begin(),prefix.end());
        proposals.insert(prefix+suffix);
    }
    return proposals;
}

}  // namespace chiasm::junction::fragment
