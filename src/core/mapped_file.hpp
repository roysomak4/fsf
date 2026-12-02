// Read-only memory-mapped file. Inputs are parsed in place as string_view slices.
#pragma once
#include "core/common.hpp"

namespace fsf {

class MappedFile {
public:
    enum Advice { Normal, Sequential, Random };

    MappedFile() = default;
    ~MappedFile();
    MappedFile(const MappedFile&) = delete;
    MappedFile& operator=(const MappedFile&) = delete;
    MappedFile(MappedFile&& o) noexcept : data_(o.data_), size_(o.size_) { o.data_ = nullptr; o.size_ = 0; }
    MappedFile& operator=(MappedFile&& o) noexcept {
        if (this != &o) {
            this->~MappedFile();
            data_ = o.data_; size_ = o.size_;
            o.data_ = nullptr; o.size_ = 0;
        }
        return *this;
    }

    // Maps `path`; dies with a clear message if it can't be opened. An empty file maps to an
    // empty view.
    static MappedFile open_or_die(const char* path, Advice advice = Sequential);

    const char* data() const { return data_; }
    size_t size() const { return size_; }
    const char* begin() const { return data_; }
    const char* end() const { return data_ + size_; }
    sv view() const { return sv(data_, size_); }

    // Drops the pages of [from, upto) from this process's resident memory (they are re-read from
    // the file if touched again). Streaming readers call it on what they have finished with, so a
    // multi-GB input doesn't count as resident. Only whole pages inside the range are released.
    void release(const char* from, const char* upto) const;

private:
    const char* data_ = nullptr;
    size_t size_ = 0;
};

}  // namespace fsf
