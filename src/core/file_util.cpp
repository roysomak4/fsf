#include "core/file_util.hpp"

#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

#include "core/common.hpp"

namespace fsf {

int create_or_die(const std::string& path) {
    int fd = ::open(path.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0644);
    if (fd < 0) die("cannot write %s: %s", path.c_str(), std::strerror(errno));
    return fd;
}

void append_file(int dst, const std::string& src_path) {
    int src = ::open(src_path.c_str(), O_RDONLY | O_CLOEXEC);
    if (src < 0) die("cannot open %s: %s", src_path.c_str(), std::strerror(errno));
    struct stat st;
    if (fstat(src, &st) != 0) die("cannot stat %s: %s", src_path.c_str(), std::strerror(errno));
    off_t left = st.st_size;
    while (left > 0) {
        ssize_t n = copy_file_range(src, nullptr, dst, nullptr, size_t(left), 0);
        if (n > 0) { left -= n; continue; }
        if (n < 0 && errno == EINTR) continue;
        // Not supported here (a pipe, or an old kernel): copy the rest by read/write.
        std::vector<char> buf(size_t(1) << 20);
        ssize_t r;
        while ((r = ::read(src, buf.data(), buf.size())) > 0)
            for (ssize_t w = 0; w < r;) {
                ssize_t k = ::write(dst, buf.data() + w, size_t(r - w));
                if (k < 0) {
                    if (errno == EINTR) continue;
                    die("write failed: %s", std::strerror(errno));
                }
                w += k;
            }
        if (r < 0) die("read %s: %s", src_path.c_str(), std::strerror(errno));
        break;
    }
    ::close(src);
}

void join_parts(int dst_fd, const std::string* parts, size_t n) {
    for (size_t i = 0; i < n; i++) {
        append_file(dst_fd, parts[i]);
        ::unlink(parts[i].c_str());
    }
}

}  // namespace fsf
