#pragma once
#include "sv_storage.hpp"
#include <compare>
#include <iterator>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace chiasm::storage {
// Non-relocating direct-rank column backed by fixed-stride Pages<T> banks.
// Unlike std::vector, appending never copies predecessors or triggers 2x
// simultaneous reallocation spikes across concurrent worker threads.
template<class T> class Ordinal {
    static constexpr size_t extent = size_t(BGZF_MAX_BLOCK_SIZE) * std::numeric_limits<uint64_t>::digits;
    static constexpr size_t stride = std::max<size_t>(1, extent / sizeof(T));
    using Part = Array<T>;
    std::vector<Part> banks;
    size_t n = 0;
    template<bool ReadOnly> struct Pointer {
        using value_type = T;
        using difference_type = std::ptrdiff_t;
        using reference = std::conditional_t<ReadOnly, const T&, T&>;
        using pointer = std::conditional_t<ReadOnly, const T*, T*>;
        using iterator_category = std::random_access_iterator_tag;
        using Table = std::conditional_t<ReadOnly, const Ordinal, Ordinal>;
        Table* table = nullptr;
        size_t at = 0;
        Pointer() = default;
        Pointer(Table* t, size_t i) : table(t), at(i) {}
        template<bool Other, class = std::enable_if_t<ReadOnly && !Other>>
        Pointer(const Pointer<Other>& o) : table(o.table), at(o.at) {}
        reference operator*() const { return (*table)[at]; }
        pointer operator->() const { return &(*table)[at]; }
        reference operator[](difference_type d) const { return (*table)[at + d]; }
        Pointer& operator++() { ++at; return *this; }
        Pointer operator++(int) { auto c = *this; ++at; return c; }
        Pointer& operator--() { --at; return *this; }
        Pointer operator--(int) { auto c = *this; --at; return c; }
        Pointer& operator+=(difference_type d) { at += d; return *this; }
        Pointer& operator-=(difference_type d) { at -= d; return *this; }
        friend Pointer operator+(Pointer p, difference_type d) { p += d; return p; }
        friend Pointer operator+(difference_type d, Pointer p) { p += d; return p; }
        friend Pointer operator-(Pointer p, difference_type d) { p -= d; return p; }
        friend difference_type operator-(Pointer a, Pointer b) { return difference_type(a.at) - difference_type(b.at); }
        auto operator<=>(const Pointer&) const = default;
    };
public:
    using value_type = T;
    using iterator = Pointer<false>;
    using const_iterator = Pointer<true>;
    size_t size() const noexcept { return n; }
    bool empty() const noexcept { return n == 0; }
    void clear() noexcept { banks.clear(); n = 0; }
    void reset() noexcept {
        if (banks.size() > 1) banks.resize(1);
        if (!banks.empty()) banks[0].clear();
        n = 0;
    }
    void reserve(size_t) {}
    T& operator[](size_t i) noexcept { return banks[i / stride][i % stride]; }
    const T& operator[](size_t i) const noexcept { return banks[i / stride][i % stride]; }
    T& back() noexcept { return (*this)[n - 1]; }
    const T& back() const noexcept { return (*this)[n - 1]; }
    template<class... A> T& emplace_back(A&&... a) {
        const size_t bank = n / stride;
        if (bank == banks.size()) {
            Part p;
            p.reserve(stride);
            banks.push_back(std::move(p));
        }
        banks[bank].emplace_back(std::forward<A>(a)...);
        ++n;
        return banks[bank].back();
    }
    void push_back(const T& x) { emplace_back(x); }
    void push_back(T&& x) { emplace_back(std::move(x)); }
    iterator begin() noexcept { return {this, 0}; }
    iterator end() noexcept { return {this, n}; }
    const_iterator begin() const noexcept { return {this, 0}; }
    const_iterator end() const noexcept { return {this, n}; }
};
} // namespace chiasm::storage
