#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <immintrin.h>

#include "bitset.h"

namespace {
constexpr int kBitsPerWord = 8 * sizeof(ull);

struct BitsetPoolLocalCache { std::vector<Bitset*> buf; };
thread_local BitsetPoolLocalCache bitset_pool_cache;
}

static thread_local std::mt19937_64 tls_rng(1000007);
static thread_local std::uniform_int_distribution<unsigned long long> tls_distr;

Bitset::Bitset(Bitset&& other) noexcept
    : m_size(other.m_size), array(other.array), hashval(other.hashval) {
    other.m_size = 0;
    other.array = nullptr;
    other.hashval = 0;
}

Bitset& Bitset::operator=(Bitset&& other) noexcept {
    if (this == &other) return *this;
    ::free(array);
    m_size = other.m_size;
    array = other.array;
    hashval = other.hashval;
    other.m_size = 0;
    other.array = nullptr;
    other.hashval = 0;
    return *this;
}

void Bitset::allocate(int sz) noexcept{
    assert(sz % kBitsPerWord == 0);
    m_size = sz / kBitsPerWord;
    void* ptr = nullptr;
    size_t bytes = sizeof(ull) * m_size;
    if (posix_memalign(&ptr, 64, bytes) != 0) std::abort();
    array = static_cast<ull*>(ptr);
}

void Bitset::random() noexcept{
    for (int i = 0; i < m_size; i++)
        array[i] = tls_distr(tls_rng);
}

void Bitset::hash() noexcept{
    hashval = array[0];
    for (int i = 1; i < m_size; i++)
        hashval += i * array[i];
}

void Bitset::ands(const Bitset& u, const Bitset& v, int s, int s1, int s2) noexcept{
    int i = 0;
#if defined(__AVX2__)
    const __m256i ones = _mm256_set1_epi64x(-1);
    for (; i + 4 <= m_size; i += 4) {
        __m256i a = _mm256_load_si256(reinterpret_cast<const __m256i*>(&u.array[i]));
        __m256i b = _mm256_load_si256(reinterpret_cast<const __m256i*>(&v.array[i]));
        if (s1 < 0) a = _mm256_xor_si256(a, ones);
        if (s2 < 0) b = _mm256_xor_si256(b, ones);
        __m256i c = _mm256_and_si256(a, b);
        if (s < 0) c = _mm256_xor_si256(c, ones);
        _mm256_store_si256(reinterpret_cast<__m256i*>(&array[i]), c);
    }
#endif
    for (; i < m_size; ++i) {
        ull a = s1 > 0 ? u.array[i] : ~u.array[i];
        ull b = s2 > 0 ? v.array[i] : ~v.array[i];
        ull c = a & b;
        array[i] = s > 0 ? c : ~c;
    }
}

void Bitset::xors(const Bitset& u, const Bitset& v, int s, int s1, int s2) noexcept{
    bool invert = (s < 0) ^ (s1 < 0) ^ (s2 < 0);
    int i = 0;
#if defined(__AVX2__)
    const __m256i ones = _mm256_set1_epi64x(-1);
    for (; i + 4 <= m_size; i += 4) {
        __m256i a = _mm256_load_si256(reinterpret_cast<const __m256i*>(&u.array[i]));
        __m256i b = _mm256_load_si256(reinterpret_cast<const __m256i*>(&v.array[i]));
        __m256i c = _mm256_xor_si256(a, b);
        if (invert) c = _mm256_xor_si256(c, ones);
        _mm256_store_si256(reinterpret_cast<__m256i*>(&array[i]), c);
    }
#endif
    for (; i < m_size; ++i) {
        ull c = u.array[i] ^ v.array[i];
        array[i] = invert ? ~c : c;
    }
}

Bitset& Bitset::set(int position) {
    int index = position / kBitsPerWord;
    int pos = position - index * kBitsPerWord;
    array[index] |= (1ULL << pos);
    return *this;
}

Bitset& Bitset::reset(int position) {
    int index = position / kBitsPerWord;
    int pos = position - index * kBitsPerWord;
    array[index] &= ~(1ULL << pos);
    return *this;
}

Bitset& Bitset::flip() noexcept {    
    for (int i = 0; i < m_size; i++)
    {
        array[i] = ~(array[i]);
    }
    return *this;
}

void BitsetPool::expand(int n) {
    while (free_lock.test_and_set(std::memory_order_acquire)) {}
    for (int i = 0; i < n; i++) {
        Bitset* p = new Bitset();
        p->allocate(w);
        freeList.push(p);
    }
    free_lock.clear(std::memory_order_release);
}

void BitsetPool::init(int _w, int _n) {
    w = _w;
    expand(_n);
}

BitsetPool::~BitsetPool() {
    while (free_lock.test_and_set(std::memory_order_acquire)) {}
    while (!freeList.empty()) {
        auto p = freeList.front();
        freeList.pop();
        delete p;
    }
    free_lock.clear(std::memory_order_release);
}

Bitset* BitsetPool::allocate() {
    if (!bitset_pool_cache.buf.empty()) {
        Bitset* p = bitset_pool_cache.buf.back();
        bitset_pool_cache.buf.pop_back();
        return p;
    }

    while (bitset_pool_cache.buf.empty()) {
        while (free_lock.test_and_set(std::memory_order_acquire)) {}
        if ((int)freeList.size() >= kLocalBatchSize) {
            for (int i = 0; i < kLocalBatchSize && !freeList.empty(); i++) {
                bitset_pool_cache.buf.push_back(freeList.front());
                freeList.pop();
            }
            free_lock.clear(std::memory_order_release);
            break;
        }
        free_lock.clear(std::memory_order_release);
        int need = std::max(kLocalBatchSize * 2, 256);
        expand(need);
    }

    Bitset* res = nullptr;
    if (!bitset_pool_cache.buf.empty()) {
        res = bitset_pool_cache.buf.back();
        bitset_pool_cache.buf.pop_back();
    }

    return res;
}

void BitsetPool::release(Bitset* p) {
    if (p == nullptr) return;
    bitset_pool_cache.buf.push_back(p);
}
