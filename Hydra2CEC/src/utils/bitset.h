// Bitset implementation

#ifndef BITSET_H_
#define BITSET_H_
#include <atomic>
#include <cstdlib>
#include <queue>
#include <random>
#include <vector>

using ull = unsigned long long;

class Bitset {
public:
    int m_size = 0;
    ull* array = nullptr;
    ull hashval = 0;

    Bitset() = default;
    Bitset(const Bitset&) = delete;
    Bitset(Bitset&& other) noexcept;
    Bitset& operator=(Bitset&& other) noexcept;

    ~Bitset() {
        ::free(array);
    }

    void hash() noexcept;
    void allocate(int sz) noexcept;
    void random() noexcept;
    void ands(const Bitset& u, const Bitset& v, int s, int s1, int s2) noexcept;
    void xors(const Bitset& u, const Bitset& v, int s, int s1, int s2) noexcept;

    Bitset& set(int);
    Bitset& reset(int);
    Bitset& flip() noexcept;
};

class BitsetPool {
public:
    BitsetPool() = default;
    void expand(int n = 128);
    void init(int _w, int _n);
    ~BitsetPool();
    Bitset* allocate();
    void release(Bitset* p);

    int w = 0;

private:
    std::queue<Bitset*> freeList;
    std::atomic_flag free_lock = ATOMIC_FLAG_INIT;

    static constexpr int kLocalBatchSize = 128;
};

#endif
