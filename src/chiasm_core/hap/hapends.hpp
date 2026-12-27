#pragma once
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <list>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>

namespace hap {
// The BAM and CRAM indices return starts. To reflect an alignment of the
// mate we also need its end. A bounded in-RAM LRU cache serves concurrent
// worker ranges cleanly with zero temporary-file disk spills on WGS BAMs.
class Endpoints {
public:
    struct Page {
        struct Placement { int64_t pos, span; size_t name; int role; };
        std::vector<Placement> at;
        std::string names;
        int64_t number = -1;
        void add(int64_t p, int64_t span, int role, const char* name) {
            if (!at.empty() && at.back().pos > p) throw std::runtime_error("Primary coordinates not sorted");
            at.push_back({p, span, names.size(), role});
            names += name;
            names += '\0';
        }
        int64_t span(int64_t position, int role, const char* name) const {
            auto i = std::lower_bound(at.begin(), at.end(), position,
                                      [](const Placement& a, int64_t p) { return a.pos < p; });
            int64_t answer = 0;
            for (; i != at.end() && i->pos == position; ++i) {
                if (i->role == role || std::strcmp(names.data() + i->name, name)) continue;
                if (answer && answer != i->span) return 0;
                answer = i->span;
            }
            return answer;
        }
    };

private:
    using Key = std::pair<int, int64_t>;
    static constexpr size_t MAX_PAGES = 128;  // ~6-8 MB cap in RAM, zero /tmp spill
    struct Slot {
        std::once_flag built;
        std::shared_ptr<Page> data;
    };
    struct Entry {
        std::shared_ptr<Slot> slot;
        std::list<Key>::iterator lru_it;
    };
    std::mutex lock;
    std::list<Key> lru;
    std::map<Key, Entry> table;

public:
    Endpoints() = default;
    Endpoints(const Endpoints&) = delete;
    Endpoints& operator=(const Endpoints&) = delete;

    void evict(int tid) {
        std::lock_guard guard(lock);
        for (auto it = table.lower_bound({tid, std::numeric_limits<int64_t>::min()});
             it != table.end() && it->first.first == tid;) {
            lru.erase(it->second.lru_it);
            it = table.erase(it);
        }
    }

    template<class Read>
    std::shared_ptr<const Page> get(int tid, int64_t number, Read read) {
        std::shared_ptr<Slot> slot;
        {
            std::lock_guard guard(lock);
            Key k{tid, number};
            auto it = table.find(k);
            if (it != table.end()) {
                lru.splice(lru.begin(), lru, it->second.lru_it);
                slot = it->second.slot;
            } else {
                while (table.size() >= MAX_PAGES && !lru.empty()) {
                    table.erase(lru.back());
                    lru.pop_back();
                }
                lru.push_front(k);
                slot = std::make_shared<Slot>();
                table.emplace(k, Entry{slot, lru.begin()});
            }
        }
        std::call_once(slot->built, [&] {
            auto p = std::make_shared<Page>();
            p->number = number;
            read(*p);
            slot->data = std::move(p);
        });
        return slot->data;
    }
};
}  // namespace hap
