#include "core/intern.hpp"

#include <algorithm>
#include <numeric>

namespace fsf {

std::vector<uint32_t> Interner::byte_order_ranks() const {
    std::vector<uint32_t> order(names_.size());
    std::iota(order.begin(), order.end(), 0u);
    // string_view comparison is char_traits<char>::compare, i.e. unsigned bytes, as Perl's cmp.
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return names_[a] < names_[b]; });
    std::vector<uint32_t> rank(names_.size());
    for (uint32_t r = 0; r < order.size(); r++) rank[order[r]] = r;
    return rank;
}

}  // namespace fsf
