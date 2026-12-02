// Read-only access to a Berkeley DB B-tree file (as written by Perl's DB_File, $DB_BTREE), for
// `fsf prep-lib`. It walks every leaf page and calls back with each key and value; values stored
// on overflow pages are reassembled. Supports what CTAT genome libraries use: B-tree version 9,
// native byte order, no checksums, no encryption, no duplicate keys. Dies on anything else.
#pragma once
#include <functional>
#include <string>

#include "core/common.hpp"

namespace fsf {

// Calls f(key, value) for every live key/value pair, in page order (not key order).
void bdb_btree_each(const std::string& path, const std::function<void(sv key, sv value)>& f);

}  // namespace fsf
