#include "core/mapped_file.hpp"

#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

namespace fsf {

MappedFile::~MappedFile() {
    if (data_ && size_) munmap(const_cast<char*>(data_), size_);
}

void MappedFile::release(const char* from, const char* upto) const {
    static const uintptr_t page = uintptr_t(sysconf(_SC_PAGESIZE));
    uintptr_t a = (reinterpret_cast<uintptr_t>(from) + page - 1) & ~(page - 1);
    uintptr_t b = reinterpret_cast<uintptr_t>(upto) & ~(page - 1);
    if (b > a) madvise(reinterpret_cast<void*>(a), b - a, MADV_DONTNEED);
}

MappedFile MappedFile::open_or_die(const char* path, Advice advice) {
    int fd = ::open(path, O_RDONLY | O_CLOEXEC);
    if (fd < 0) die("cannot open %s: %s", path, std::strerror(errno));
    struct stat st;
    if (fstat(fd, &st) != 0) die("cannot stat %s: %s", path, std::strerror(errno));
    MappedFile f;
    f.size_ = size_t(st.st_size);
    if (f.size_) {
        void* p = mmap(nullptr, f.size_, PROT_READ, MAP_PRIVATE, fd, 0);
        if (p == MAP_FAILED) die("cannot map %s: %s", path, std::strerror(errno));
        int adv = advice == Sequential ? MADV_SEQUENTIAL : advice == Random ? MADV_RANDOM : MADV_NORMAL;
        madvise(p, f.size_, adv);
        f.data_ = static_cast<const char*>(p);
    }
    ::close(fd);
    return f;
}

}  // namespace fsf
