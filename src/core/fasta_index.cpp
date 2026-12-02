#include "core/fasta_index.hpp"

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

namespace fsf {

FastaIndex::~FastaIndex() {
    if (fd_ >= 0) ::close(fd_);
}

void FastaIndex::open(const std::string& fasta) {
    path_ = fasta;
    fd_ = ::open(fasta.c_str(), O_RDONLY | O_CLOEXEC);
    if (fd_ < 0) die("cannot open %s: %s", fasta.c_str(), std::strerror(errno));
    struct stat st;
    if (fstat(fd_, &st) != 0) die("cannot stat %s: %s", fasta.c_str(), std::strerror(errno));
    fa_size_ = int64_t(st.st_size);
    fai_ = MappedFile::open_or_die((fasta + ".fai").c_str());
    sv x[5];
    for (const char* p = fai_.begin(); p < fai_.end();) {
        sv line = next_line(p, fai_.end());
        if (line.empty()) continue;
        if (split_tabs(line, x, 5) < 5) die("%s.fai: malformed line [%.*s]", fasta.c_str(), int(line.size()), line.data());
        Entry e;
        if (!parse_i64(x[1], e.length) || !parse_i64(x[2], e.offset) || !parse_i64(x[3], e.line_bases) ||
            !parse_i64(x[4], e.line_width) || e.line_bases <= 0)
            die("%s.fai: malformed line [%.*s]", fasta.c_str(), int(line.size()), line.data());
        index_[std::string(x[0])] = e;
    }
}

bool FastaIndex::fetch(sv chr, int64_t lend, int64_t rend, std::string& out) const {
    out.clear();
    auto it = index_.find(std::string(chr));
    if (it == index_.end()) return false;
    const Entry& e = it->second;
    int64_t beg = lend - 1, end = rend;   // 0-based half-open
    if (beg < 0) beg = 0;
    if (end > e.length) end = e.length;
    if (beg >= end) return true;
    auto file_off = [&](int64_t i) { return e.offset + (i / e.line_bases) * e.line_width + (i % e.line_bases); };
    const int64_t first = file_off(beg), last = file_off(end - 1);
    if (first < 0 || last < first || last >= fa_size_)
        die("FASTA index points past the end of the file (%.*s)", int(chr.size()), chr.data());
    thread_local std::string raw;
    raw.resize(size_t(last - first + 1));
    for (size_t got = 0; got < raw.size();) {
        ssize_t r = ::pread(fd_, raw.data() + got, raw.size() - got, off_t(first + int64_t(got)));
        if (r < 0 && errno == EINTR) continue;
        if (r <= 0) die("read %s: %s", path_.c_str(), r < 0 ? std::strerror(errno) : "unexpected end of file");
        got += size_t(r);
    }
    out.reserve(size_t(end - beg));
    for (int64_t i = beg; i < end;) {
        const int64_t in_line = e.line_bases - i % e.line_bases;   // bases left on this line
        const int64_t n = std::min(in_line, end - i);
        out.append(raw.data() + (file_off(i) - first), size_t(n));
        i += n;
    }
    return true;
}

}  // namespace fsf
