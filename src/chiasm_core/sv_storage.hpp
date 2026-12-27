#pragma once
#include <htslib/bgzf.h>
#include <sys/mman.h>
#include <unistd.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <string_view>
#include <stdexcept>
#include <vector>

namespace chiasm::storage {
// The I/O block is a unit of storage only. An alignment longer than the
// block receives an extent of its own and is never truncated or split.
template<class T> struct Pages {
    using value_type=T;
    static bool heap(size_t bytes){
        if constexpr(alignof(T)>alignof(std::max_align_t)){
            static const auto page=::sysconf(_SC_PAGESIZE);
            if(page<=0||page%alignof(T)!=0)return true;
        }
        return bytes<(size_t(1) << 22);
    }
    Pages()=default;
    template<class U> Pages(const Pages<U>&) noexcept {}
    template<class U> bool operator==(const Pages<U>&)const noexcept{return true;}
    T* allocate(size_t n){
        if(n>std::numeric_limits<size_t>::max()/sizeof(T))throw std::bad_array_new_length();
        const auto bytes=n*sizeof(T);
        if(heap(bytes))
            return std::allocator<T>().allocate(n);
        void* p=::mmap(nullptr,bytes,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);
        if(p==MAP_FAILED)throw std::bad_alloc();
        return static_cast<T*>(p);
    }
    void deallocate(T* p,size_t n) noexcept {
        const auto bytes=n*sizeof(T);
        if(heap(bytes))
            std::allocator<T>().deallocate(p,n);
        else ::munmap(p,bytes);
    }
};
template<class T> using Array=std::vector<T,Pages<T>>;

// Each view owns the page on which its sequence lies. Moving a read out
// of the active set can release its page, not the other live pages. A
// physical copy is independent: reversing an unplaced mate cannot mutate
// the spelling supplied to the opposite walk.
class Letters {
    std::shared_ptr<char[]> first;
    size_t length=0;
public:
    Letters()=default;
    Letters(std::shared_ptr<char[]> p,size_t n):first(std::move(p)),length(n){}
    Letters(std::string_view s):first(new char[s.size()]),length(s.size()){
        if(length)std::memcpy(first.get(),s.data(),length);
    }
    Letters(const std::string& s):Letters(std::string_view(s)){}
    Letters(const char* s):Letters(std::string_view(s)){}
    Letters(const Letters& b):Letters(std::string_view(b)){}
    Letters(Letters&&)=default;
    Letters& operator=(Letters b){first.swap(b.first);length=b.length;return *this;}
    size_t size()const{return length;}
    char* data(){return first.get();}
    const char* data()const{return first.get();}
    const char* begin()const{return data();} const char* end() const{return data()+length;}
    char* begin(){return data();} char* end(){return data()+length;}
    char operator[](size_t i)const{return data()[i];}
    operator std::string_view()const{return {data(),length};}
    std::string substr(size_t p,size_t n)const{return std::string(std::string_view(*this).substr(p,n));}
};
class Sequenced {
    std::shared_ptr<char[]> page;
    size_t capacity=0,at=0;
public:
    Letters get(size_t n){
        if(n>capacity-at){
            capacity=std::max(n,size_t(BGZF_MAX_BLOCK_SIZE));
            at=0;
            page.reset(Pages<char>{}.allocate(capacity),[m=capacity](char* p){Pages<char>{}.deallocate(p,m);});
        }
        auto p=std::shared_ptr<char[]>(page,page.get()+at);at+=n;
        return {std::move(p),n};
    }
};

// Rows are assigned once and never move while their column is being
// populated. Each full extent holds at least one compressed I/O block.
template<class T> class Column {
    static constexpr size_t stride=(BGZF_MAX_BLOCK_SIZE+sizeof(T)-1)/sizeof(T);
    std::vector<Array<T>> data;
    size_t length=0;
public:
    size_t size()const{return length;}
    const T& operator[](size_t i)const{return data[i/stride][i%stride];}
    T& operator[](size_t i){return data[i/stride][i%stride];}
    T& add(){
        if(length%stride==0)data.emplace_back().reserve(stride);
        auto& x=data.back().emplace_back();++length;return x;
    }
    void clear(){data.clear();length=0;}
};

// Variable-length rows also keep their addresses, including a row larger
// than the ordinary extent.
class Bytes {
    std::vector<Array<std::uint8_t>> parts;
public:
    std::uint8_t* append(size_t n){
        if(parts.empty()||n>parts.back().capacity()-parts.back().size())
            parts.emplace_back().reserve(std::max(n,size_t(BGZF_MAX_BLOCK_SIZE)));
        auto& p=parts.back();auto offset=p.size();p.resize(offset+n);
        return p.data()+offset;
    }
};

// Templates retain first-observation order. Factor out the exact common
// prefix with the first name, recording its length in one byte. Any
// additional shared bytes are simply part of the literal suffix.
class Names {
public:
    using Key=std::uint32_t;
    static constexpr Key absent=std::numeric_limits<Key>::max();
private:
    Array<Key> table;
    Column<const char*> rows;
    Bytes names;
    std::string prefix;
    static size_t hash(unsigned char shared,std::string_view tail){
        return std::hash<std::string_view>{}(tail)^shared;
    }
    void expand(){
        size_t n=table.size();
        if(n>table.max_size()/2)throw std::length_error("Name directory overflow");
        table.assign(n?2*n:2,absent);
        const auto mask=table.size()-1;
        for(Key i=0;i<rows.size();++i){
            const auto* k=rows[i];size_t j=hash(static_cast<unsigned char>(k[0]),k+1)&mask;
            while(table[j]!=absent)j=(j+1)&mask;
            table[j]=i;
        }
    }
public:
    Key intern(const char* name){
        // A half-full linear probing table. This changes the number of
        // comparisons but never limits or approximates the name set.
        if(rows.size()>=table.size()/2)expand();
        if(!rows.size())prefix=name;
        size_t count=0;
        while(count<prefix.size() && count<std::numeric_limits<unsigned char>::max() &&
              name[count]==prefix[count])++count;
        const auto shared=static_cast<unsigned char>(count);
        const std::string_view tail(name+count);
        const auto mask=table.size()-1;
        auto j=hash(shared,tail)&mask;
        while(table[j]!=absent){
            auto* k=rows[table[j]];
            if(static_cast<unsigned char>(k[0])==shared&&tail==k+1)return table[j];
            j=(j+1)&mask;
        }
        if(rows.size()>=absent)throw std::length_error("Too many local templates");
        auto id=Key(rows.size());auto* p=names.append(tail.size()+2);p[0]=shared;
        std::memcpy(p+1,name+count,tail.size()+1);
        rows.add()=reinterpret_cast<const char*>(p);
        table[j]=id;return id;
    }
};

// Each projection has independent membership. Releasing a rolling
// assembly row cannot invalidate its other two ordinal projections.
class Directory {
public:
    using Key=Names::Key;
    static constexpr Key absent=Names::absent;
    struct Entry {Key active=absent,primary=absent,signature=absent;};
private:
    Names names;
    Column<Entry> rows;
public:
    Key intern(const char* name){
        auto key=names.intern(name);
        if(key==rows.size())rows.add();
        return key;
    }
    Entry& operator[](Key k){return rows[k];}
};
}
