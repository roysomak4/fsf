// SHA-256 (FIPS 180-4), for recording which source file a generated file was made from.
#pragma once
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>

namespace fsf {

class Sha256 {
public:
    Sha256();
    void update(const void* data, size_t n);
    void update(std::string_view s) { update(s.data(), s.size()); }
    // The digest as 64 lowercase hex digits. The object can't be updated afterwards.
    std::string hex();

private:
    void block(const uint8_t* p);
    uint32_t h_[8];
    uint8_t buf_[64];
    size_t buf_len_ = 0;
    uint64_t total_ = 0;
};

std::string sha256_hex(std::string_view data);

}  // namespace fsf
