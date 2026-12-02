// Bump allocator. Strings and records that live for a whole sample go here and are freed
// together. Allocations never move, so string_views into an arena stay valid.
#pragma once
#include <cstdlib>
#include <cstring>
#include <vector>

#include "core/common.hpp"

namespace fsf {

class Arena {
public:
    explicit Arena(size_t chunk_bytes = size_t(1) << 20) : chunk_(chunk_bytes) {}
    ~Arena() { for (char* c : chunks_) std::free(c); }
    Arena(const Arena&) = delete;
    Arena& operator=(const Arena&) = delete;

    void* alloc(size_t n, size_t align = alignof(std::max_align_t)) {
        size_t p = (used_ + align - 1) & ~(align - 1);
        if (!cur_ || p + n > cap_) {
            size_t sz = n > chunk_ ? n : chunk_;
            cur_ = static_cast<char*>(std::malloc(sz));
            if (!cur_) die("out of memory (arena chunk of %zu bytes)", sz);
            chunks_.push_back(cur_);
            cap_ = sz;
            p = 0;
        }
        used_ = p + n;
        bytes_ += n;
        return cur_ + p;
    }

    // Copies s into the arena and returns a view of the copy.
    sv copy(sv s) {
        if (s.empty()) return sv();
        char* d = static_cast<char*>(alloc(s.size(), 1));
        std::memcpy(d, s.data(), s.size());
        return sv(d, s.size());
    }

    size_t bytes_allocated() const { return bytes_; }

private:
    size_t chunk_;
    char* cur_ = nullptr;
    size_t cap_ = 0, used_ = 0, bytes_ = 0;
    std::vector<char*> chunks_;
};

}  // namespace fsf
