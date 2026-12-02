// Buffered output to a file descriptor through write(2). No iostream, no stdio locking.
#pragma once
#include <cerrno>
#include <charconv>
#include <cstring>
#include <string>
#include <unistd.h>

#include "core/common.hpp"

namespace fsf {

class OutBuf {
public:
    explicit OutBuf(int fd, size_t flush_at = size_t(1) << 20) : fd_(fd), flush_at_(flush_at) { buf_.reserve(flush_at + 4096); }
    ~OutBuf() { flush(); }
    OutBuf(const OutBuf&) = delete;
    OutBuf& operator=(const OutBuf&) = delete;

    OutBuf& put(sv s) { buf_.append(s.data(), s.size()); maybe_flush(); return *this; }
    OutBuf& put(char c) { buf_.push_back(c); return *this; }
    OutBuf& put_int(int64_t v) {
        char tmp[24];
        auto r = std::to_chars(tmp, tmp + sizeof tmp, v);
        buf_.append(tmp, size_t(r.ptr - tmp));
        return *this;
    }

    // Writes the buffer out. A buffer made with fd -1 is in-memory only (see raw()) and keeps its bytes.
    void flush() {
        if (fd_ < 0) return;
        const char* p = buf_.data();
        size_t left = buf_.size();
        while (left) {
            ssize_t w = ::write(fd_, p, left);
            if (w < 0) {
                if (errno == EINTR) continue;
                die("write failed: %s", std::strerror(errno));
            }
            p += w;
            left -= size_t(w);
        }
        buf_.clear();
    }

    // For per-thread buffers that are merged later: take the bytes without writing them.
    std::string& raw() { return buf_; }

private:
    void maybe_flush() { if (buf_.size() >= flush_at_ && fd_ >= 0) flush(); }
    int fd_;
    size_t flush_at_;
    std::string buf_;
};

}  // namespace fsf
