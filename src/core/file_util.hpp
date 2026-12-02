// Small file helpers for stages that write per-thread parts and join them in order.
#pragma once
#include <string>

namespace fsf {

// Opens `path` for writing (create/truncate); dies on failure.
int create_or_die(const std::string& path);
// Appends the whole of file `src_path` to `dst_fd` (copy_file_range, falling back to read/write).
void append_file(int dst_fd, const std::string& src_path);
// Appends each part to dst_fd in order and deletes it.
void join_parts(int dst_fd, const std::string* parts, size_t n);

}  // namespace fsf
