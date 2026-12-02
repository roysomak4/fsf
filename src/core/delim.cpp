#include "core/delim.hpp"

#include <cerrno>
#include <cstring>
#include <unistd.h>

#include "core/file_util.hpp"
#include "core/mapped_file.hpp"

namespace fsf {

int Table::col(const std::string& name) const {
    for (size_t i = 0; i < cols.size(); i++)
        if (cols[i] == name) return int(i);
    return -1;
}

int Table::need(const std::string& name, const std::string& what) const {
    int k = col(name);
    if (k < 0) die("Error, %s doesn't include key: [%s]", what.c_str(), name.c_str());
    return k;
}

void clean_table(Table& t) {
    for (Row& r : t.rows)
        for (std::string& v : r)
            for (char& c : v)
                if (c == '\t' || c == '\n') c = ' ';
}

Table read_table(const std::string& path) {
    MappedFile f = MappedFile::open_or_die(path.c_str());
    Table t;
    const char* p = f.begin();
    if (p >= f.end()) die("Error, no header row read from %s", path.c_str());
    {
        sv header = next_line(p, f.end());
        std::vector<sv> h(4096);
        int n = split_tabs(header, h.data(), int(h.size()));
        if (n == 0) die("Error, no header row read from %s", path.c_str());
        for (int i = 0; i < n; i++) t.cols.emplace_back(h[size_t(i)]);
    }
    std::vector<sv> x(t.cols.size() + 1);
    while (p < f.end()) {
        const char* s = p;
        const char* nl = static_cast<const char*>(std::memchr(p, '\n', size_t(f.end() - p)));
        p = nl ? nl + 1 : f.end();
        sv line(s, size_t(p - s));
        int n = split_tabs(line, x.data(), int(x.size()));
        if (n != int(t.cols.size()))
            die("Error, line: [%.*s] is lacking %zu fields (%s)", int(line.size()), line.data(), t.cols.size(), path.c_str());
        Row r(t.cols.size());
        for (int i = 0; i < n; i++) r[size_t(i)] = std::string(x[size_t(i)]);
        if (!r.back().empty() && r.back().back() == '\n') r.back().pop_back();
        t.rows.push_back(std::move(r));
    }
    return t;
}

TableWriter::TableWriter(const std::string& path, const std::vector<std::string>& cols)
    : fd_(path.empty() ? -1 : path == "-" ? 1 : create_or_die(path)), own_fd_(!path.empty() && path != "-"),
      enabled_(!path.empty()), out_(fd_), path_(path) {
    if (!enabled_) return;
    for (size_t i = 0; i < cols.size(); i++) {
        if (i) out_.put('\t');
        out_.put(cols[i]);
    }
    out_.put('\n');
}

TableWriter::~TableWriter() {
    if (!enabled_) return;
    out_.flush();
    if (own_fd_ && ::close(fd_) != 0) die("cannot close %s: %s", path_.c_str(), std::strerror(errno));
}

void TableWriter::row(const Row& r) {
    if (!enabled_) return;
    for (size_t i = 0; i < r.size(); i++) {
        if (i) out_.put('\t');
        const std::string& v = r[i];
        if (v.find_first_of("\t\n") == std::string::npos) out_.put(v);
        else for (char c : v) out_.put(c == '\t' || c == '\n' ? ' ' : c);
    }
    out_.put('\n');
}

}  // namespace fsf
