#include "core/pair_table.hpp"

#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <numeric>
#include <sys/stat.h>
#include <unistd.h>

namespace fsf {

void PairTableBuilder::put(sv a, sv b, sv value) {
    uint32_t ia = genes_.intern(a), ib = genes_.intern(b);
    uint64_t key = (uint64_t(ia) << 32) | ib;
    uint64_t off = values_.size();
    values_.append(value.data(), value.size());
    auto [it, inserted] = index_.emplace(key, uint32_t(entries_.size()));
    if (inserted) entries_.push_back({ia, ib, off, uint32_t(value.size())});
    else { entries_[it->second].off = off; entries_[it->second].len = uint32_t(value.size()); }
}

void PairTableBuilder::put_at(sv a, sv b, uint64_t off, uint32_t len) {
    uint32_t ia = genes_.intern(a), ib = genes_.intern(b);
    uint64_t key = (uint64_t(ia) << 32) | ib;
    auto [it, inserted] = index_.emplace(key, uint32_t(entries_.size()));
    if (inserted) entries_.push_back({ia, ib, off, len});
    else { entries_[it->second].off = off; entries_[it->second].len = len; }
}

namespace {
void write_all(int fd, const void* p, size_t n, const std::string& path) {
    const char* c = static_cast<const char*>(p);
    while (n) {
        ssize_t w = ::write(fd, c, n);
        if (w < 0) {
            if (errno == EINTR) continue;
            die("write %s: %s", path.c_str(), std::strerror(errno));
        }
        c += w;
        n -= size_t(w);
    }
}
}  // namespace

void PairTableBuilder::write(const std::string& path, PairTableKind kind, const std::string& source_name,
                             uint64_t source_size) {
    // Gene IDs in byte order of the names, so a lookup can binary-search the names.
    const std::vector<uint32_t> rank = genes_.byte_order_ranks();
    std::vector<uint32_t> by_rank(rank.size());
    for (uint32_t id = 0; id < rank.size(); id++) by_rank[rank[id]] = id;
    std::string names;
    std::vector<uint32_t> name_off;
    name_off.reserve(rank.size() + 1);
    for (uint32_t id : by_rank) { name_off.push_back(uint32_t(names.size())); names.append(genes_.name(id)); }
    name_off.push_back(uint32_t(names.size()));

    std::vector<PairTableEntry> out(entries_.size());
    for (size_t i = 0; i < entries_.size(); i++)
        out[i] = {rank[entries_[i].a], rank[entries_[i].b], entries_[i].off, entries_[i].len, 0};
    std::sort(out.begin(), out.end(), [](const PairTableEntry& x, const PairTableEntry& y) {
        return x.a != y.a ? x.a < y.a : x.b < y.b;
    });

    PairTableHeader h;
    std::memset(&h, 0, sizeof h);
    std::memcpy(h.magic, "FSFPAIR", 8);
    h.version = 2;
    h.kind = uint32_t(kind);
    h.n_genes = by_rank.size();
    h.n_entries = out.size();
    auto align8 = [](uint64_t x) { return (x + 7) & ~uint64_t(7); };
    h.names_off = sizeof h;
    h.names_len = names.size();
    h.name_off_off = align8(h.names_off + h.names_len);
    std::vector<uint64_t> a_start(by_rank.size() + 1, out.size());
    for (size_t i = out.size(); i-- > 0;) a_start[out[i].a] = i;
    for (size_t g = by_rank.size(); g-- > 0;) a_start[g] = std::min(a_start[g], a_start[g + 1]);
    h.a_start_off = align8(h.name_off_off + name_off.size() * 4);
    h.entries_off = h.a_start_off + a_start.size() * 8;
    h.values_off = h.entries_off + out.size() * sizeof(PairTableEntry);
    h.values_len = values_.size();
    h.source_size = source_size;
    std::snprintf(h.source_name, sizeof h.source_name, "%s", source_name.c_str());

    const std::string tmp = path + ".tmp";
    int fd = ::open(tmp.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0644);
    if (fd < 0) die("cannot write %s: %s", tmp.c_str(), std::strerror(errno));
    const char zeros[8] = {};
    write_all(fd, &h, sizeof h, tmp);
    write_all(fd, names.data(), names.size(), tmp);
    write_all(fd, zeros, h.name_off_off - (h.names_off + h.names_len), tmp);
    write_all(fd, name_off.data(), name_off.size() * 4, tmp);
    write_all(fd, zeros, h.a_start_off - (h.name_off_off + name_off.size() * 4), tmp);
    write_all(fd, a_start.data(), a_start.size() * 8, tmp);
    write_all(fd, out.data(), out.size() * sizeof(PairTableEntry), tmp);
    write_all(fd, values_.data(), values_.size(), tmp);
    if (::fsync(fd) != 0 || ::close(fd) != 0) die("cannot finish %s: %s", tmp.c_str(), std::strerror(errno));
    if (std::rename(tmp.c_str(), path.c_str()) != 0) die("cannot rename %s: %s", tmp.c_str(), std::strerror(errno));
}

void PairTable::open(const std::string& path, PairTableKind kind, const std::string& source_dir) {
    struct stat st;
    if (stat(path.c_str(), &st) != 0)
        die("missing %s: run `fsf prep-lib --genome-lib-dir <dir>` once for this genome library", path.c_str());
    file_ = MappedFile::open_or_die(path.c_str(), MappedFile::Random);
    if (file_.size() < sizeof(PairTableHeader)) die("%s is not an fsf pair table", path.c_str());
    hdr_ = reinterpret_cast<const PairTableHeader*>(file_.data());
    if (std::memcmp(hdr_->magic, "FSFPAIR", 8) != 0 || hdr_->version != 2)
        die("%s is not an fsf pair table of a supported version", path.c_str());
    if (hdr_->kind != uint32_t(kind)) die("%s holds the wrong kind of table", path.c_str());
    if (hdr_->values_off + hdr_->values_len != file_.size()) die("%s is truncated", path.c_str());
    const std::string source = source_dir + "/" + hdr_->source_name;
    if (stat(source.c_str(), &st) == 0 && uint64_t(st.st_size) != hdr_->source_size)
        die("%s is older than %s: run `fsf prep-lib` again", path.c_str(), source.c_str());
    names_ = file_.data() + hdr_->names_off;
    name_off_ = reinterpret_cast<const uint32_t*>(file_.data() + hdr_->name_off_off);
    a_start_ = reinterpret_cast<const uint64_t*>(file_.data() + hdr_->a_start_off);
    entries_ = reinterpret_cast<const PairTableEntry*>(file_.data() + hdr_->entries_off);
    values_ = file_.data() + hdr_->values_off;
}

sv PairTable::name(uint32_t id) const { return sv(names_ + name_off_[id], name_off_[id + 1] - name_off_[id]); }

uint32_t PairTable::gene_id(sv n) const {
    uint32_t lo = 0, hi = uint32_t(hdr_->n_genes);
    while (lo < hi) {
        uint32_t mid = lo + (hi - lo) / 2;
        if (name(mid) < n) lo = mid + 1; else hi = mid;
    }
    return lo < hdr_->n_genes && name(lo) == n ? lo : UINT32_MAX;
}

bool PairTable::find(sv a, sv b, sv& value) const {
    if (!hdr_) return false;
    thread_local uint32_t lookups = 0;
    if (++lookups == kReleaseEvery) {
        lookups = 0;
        file_.release(file_.begin(), file_.end());
    }
    uint32_t ia = gene_id(a), ib = gene_id(b);
    if (ia == UINT32_MAX || ib == UINT32_MAX) return false;
    const PairTableEntry* begin = entries_ + a_start_[ia];
    const PairTableEntry* end = entries_ + a_start_[ia + 1];
    const PairTableEntry* e = std::lower_bound(begin, end, ib, [](const PairTableEntry& x, uint32_t b2) { return x.b < b2; });
    if (e == end || e->b != ib) return false;
    value = sv(values_ + e->off, e->len);
    return true;
}

void PairTable::entry(uint64_t i, sv& a, sv& b, sv& value) const {
    const PairTableEntry& e = entries_[i];
    a = name(e.a);
    b = name(e.b);
    value = sv(values_ + e.off, e.len);
}

std::string prep_dir(const std::string& genome_lib_dir) {
    if (const char* env = std::getenv("FSF_PREP_DIR"); env && *env) return env;
    return genome_lib_dir + "/fsf_prep";
}

}  // namespace fsf
