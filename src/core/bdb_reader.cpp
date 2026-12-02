#include "core/bdb_reader.hpp"

#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

namespace fsf {
namespace {

// Page header (PAGE in db_page.h): lsn(8) pgno(4) prev_pgno(4) next_pgno(4) entries(2)
// hf_offset(2) level(1) type(1), then the item index (uint16 offsets).
constexpr size_t kPageHeader = 26;
constexpr uint8_t kLeafBtree = 5, kOverflow = 7, kBtreeMeta = 9;
constexpr uint8_t kKeyData = 1, kItemOverflow = 3, kDeleted = 0x80;

template <class T> T rd(const char* p) { T v; std::memcpy(&v, p, sizeof v); return v; }

// The whole file, read front to back in large pieces. Overflow chains jump around the file, which
// through mmap on a network share (CIFS, NFS) becomes many small random reads: 40 MB/s against
// 105 MB/s for a sequential read on one CIFS share.
std::vector<char> read_whole(const std::string& path) {
    const int fd = ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
    if (fd < 0) die("cannot open %s: %s", path.c_str(), std::strerror(errno));
    struct stat st;
    if (fstat(fd, &st) != 0) die("cannot stat %s: %s", path.c_str(), std::strerror(errno));
    std::vector<char> buf(size_t(st.st_size));
    posix_fadvise(fd, 0, 0, POSIX_FADV_SEQUENTIAL);
    constexpr size_t kChunk = size_t(16) << 20;
    for (size_t off = 0; off < buf.size();) {
        const size_t want = buf.size() - off < kChunk ? buf.size() - off : kChunk;
        const ssize_t got = ::pread(fd, buf.data() + off, want, off_t(off));
        if (got < 0 && errno == EINTR) continue;
        if (got <= 0) die("cannot read %s: %s", path.c_str(), got < 0 ? std::strerror(errno) : "file shrank");
        off += size_t(got);
    }
    ::close(fd);
    return buf;
}

}  // namespace

void bdb_btree_each(const std::string& path, const std::function<void(sv, sv)>& f) {
    const std::vector<char> m = read_whole(path);
    const char* d = m.data();
    if (m.size() < 512) die("%s is too small to be a Berkeley DB file", path.c_str());
    // DBMETA: lsn(8) pgno(4) magic(4) version(4) pagesize(4) encrypt_alg(1) type(1) metaflags(1)
    if (rd<uint32_t>(d + 12) != 0x053162) die("%s is not a native-byte-order Berkeley DB B-tree", path.c_str());
    if (rd<uint32_t>(d + 16) != 9) die("%s: unsupported Berkeley DB B-tree version %u", path.c_str(), rd<uint32_t>(d + 16));
    const uint32_t page = rd<uint32_t>(d + 20);
    if (uint8_t(d[24]) != 0) die("%s is encrypted", path.c_str());
    if (uint8_t(d[25]) != kBtreeMeta) die("%s is not a B-tree database", path.c_str());
    if (uint8_t(d[26]) != 0) die("%s has metadata flags %u (checksums?) this reader doesn't handle", path.c_str(), unsigned(uint8_t(d[26])));
    if (page < 512 || page > 65536 || m.size() % page) die("%s: unexpected page size %u", path.c_str(), page);
    const size_t n_pages = m.size() / page;

    auto overflow = [&](uint32_t pgno, uint32_t total, std::string& out) {
        out.clear();
        out.reserve(total);
        size_t guard = 0;
        while (pgno != 0) {
            if (pgno >= n_pages || ++guard > n_pages) die("%s: broken overflow chain", path.c_str());
            const char* p = d + size_t(pgno) * page;
            if (uint8_t(p[25]) != kOverflow) die("%s: page %u isn't an overflow page", path.c_str(), pgno);
            const uint16_t len = rd<uint16_t>(p + 22);   // hf_offset holds the bytes on this page
            out.append(p + kPageHeader, len);
            pgno = rd<uint32_t>(p + 16);                 // next_pgno
        }
        if (out.size() != total) die("%s: overflow item is %zu bytes, expected %u", path.c_str(), out.size(), total);
    };
    auto item = [&](const char* p, uint16_t off, std::string& buf) -> sv {
        if (size_t(off) + 3 > page) die("%s: item offset past the page", path.c_str());
        const char* it = p + off;
        const uint8_t type = uint8_t(it[2]) & 0x7f;
        if (type == kKeyData) {
            const uint16_t len = rd<uint16_t>(it);
            if (size_t(off) + 3 + len > page) die("%s: item runs past the page", path.c_str());
            return sv(it + 3, len);
        }
        if (type == kItemOverflow) {
            overflow(rd<uint32_t>(it + 4), rd<uint32_t>(it + 8), buf);
            return sv(buf);
        }
        die("%s: unsupported item type %u (duplicate keys?)", path.c_str(), unsigned(type));
    };

    std::string kbuf, vbuf;
    for (size_t pg = 1; pg < n_pages; pg++) {
        const char* p = d + pg * page;
        if (uint8_t(p[25]) != kLeafBtree) continue;
        const uint16_t entries = rd<uint16_t>(p + 20);
        if (entries % 2) die("%s: leaf page %zu has an odd number of items", path.c_str(), pg);
        for (uint16_t i = 0; i < entries; i += 2) {
            const uint16_t koff = rd<uint16_t>(p + kPageHeader + 2 * i);
            const uint16_t voff = rd<uint16_t>(p + kPageHeader + 2 * (i + 1));
            if ((uint8_t(p[koff + 2]) & kDeleted) || (uint8_t(p[voff + 2]) & kDeleted)) continue;
            sv k = item(p, koff, kbuf);
            sv v = item(p, voff, vbuf);
            f(k, v);
        }
    }
}

}  // namespace fsf
