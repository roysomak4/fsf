// Name interning: chromosome, gene and fusion names become dense uint32 IDs at load, so hot
// code compares, hashes and sorts integers. Names are stored once, in an arena.
#pragma once
#include <cstdint>
#include <vector>

#include "ankerl/unordered_dense.h"
#include "core/arena.hpp"
#include "core/common.hpp"

namespace fsf {

class Interner {
public:
    static constexpr uint32_t npos = UINT32_MAX;

    uint32_t intern(sv s) {
        auto it = ids_.find(s);
        if (it != ids_.end()) return it->second;
        sv stored = arena_.copy(s);
        uint32_t id = uint32_t(names_.size());
        names_.push_back(stored);
        ids_.emplace(stored, id);
        return id;
    }
    uint32_t find(sv s) const {
        auto it = ids_.find(s);
        return it == ids_.end() ? npos : it->second;
    }
    sv name(uint32_t id) const { return names_[id]; }
    size_t size() const { return names_.size(); }

    // IDs ordered so that rank[a] < rank[b] exactly when name(a) < name(b) as bytes, the same
    // order as Perl's `cmp` on these ASCII names. Lets sorts by name compare integers.
    std::vector<uint32_t> byte_order_ranks() const;

private:
    Arena arena_{size_t(1) << 16};
    std::vector<sv> names_;
    ankerl::unordered_dense::map<sv, uint32_t> ids_;
};

}  // namespace fsf
