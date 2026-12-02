// fsf evidence-reads: drop-in for STAR-Fusion v1.15.1 util/get_FUSION_EVIDENCE_fastqs.pl (paired
// or single-end FASTQ, plain or gzipped; no --samples_file).
//
// Every junction read and spanning fragment named in the final predictions is pulled from the
// input FASTQs into <prefix>.fusion_evidence_reads_1.fq (and _2.fq), with the fusion name written
// on the '+' line; FusionInspector's "inspect" mode aligns only these reads. Each FASTQ is read in
// its own thread. As the Perl, it fails if a named read isn't found in a FASTQ.
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <string>
#include <thread>
#include <vector>

#include "ankerl/unordered_dense.h"
#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "core/delim.hpp"
#include "core/log.hpp"
#include "core/file_util.hpp"
#include "core/out_buf.hpp"
#include "stages/post_filter.hpp"
#include "zlib.h"

namespace fsf {
namespace {

using FragMap = ankerl::unordered_dense::map<std::string, std::string>;   // core read name -> new name

// The fragment names of the final predictions, with "&sample@" prefixes and /1 /2 removed.
FragMap fragments(const Table& t) {
    const int nm = t.need("#FusionName", "fusion predictions"), jr = t.need("JunctionReads", "fusion predictions"),
              sf = t.need("SpanningFrags", "fusion predictions");
    FragMap m;
    auto strip_sample = [](std::string& r) {   // s/^\&[^\@]+\@//
        if (r.size() > 1 && r[0] == '&') {
            size_t at = r.find('@', 1);
            if (at != std::string::npos && at > 1) r = r.substr(at + 1);
        }
    };
    auto split = [](const std::string& s) {
        std::vector<std::string> out;
        size_t start = 0;
        for (size_t i = 0; i <= s.size(); i++)
            if (i == s.size() || s[i] == ',') { out.push_back(s.substr(start, i - start)); start = i + 1; }
        while (!out.empty() && out.back().empty()) out.pop_back();
        return out;
    };
    for (const Row& r : t.rows) {
        const std::string& fusion = r[size_t(nm)];
        if (fusion.empty() || fusion == "0") die("Error, cannot get fusion name from a row of the predictions");
        for (std::string read : split(r[size_t(jr)])) {
            if (read == ".") continue;
            strip_sample(read);
            std::string pair_end;
            // /^(\S+)\/([12])$/
            if (read.size() > 2 && read[read.size() - 2] == '/' && (read.back() == '1' || read.back() == '2') &&
                read.find_first_of(" \t\n\r\f\v") == std::string::npos) {
                pair_end = read.substr(read.size() - 1);
                read.resize(read.size() - 2);
            }
            m[read] = fusion + "|J" + pair_end + "|" + read;
        }
        for (std::string frag : split(r[size_t(sf)])) {
            if (frag == ".") continue;
            strip_sample(frag);
            m[frag] = fusion + "|S|" + frag;
        }
    }
    return m;
}

class LineReader {
public:
    explicit LineReader(const std::string& path) : path_(path) {
        if (path.size() > 4 && path.compare(path.size() - 4, 4, ".bz2") == 0) die("%s: bzip2 FASTQ isn't supported", path.c_str());
        gz_ = gzopen(path.c_str(), "rb");   // reads gzip and plain files alike
        if (!gz_) die("Error: Couldn't open %s", path.c_str());
        gzbuffer(gz_, 1 << 20);
        buf_.resize(1 << 20);
    }
    ~LineReader() { if (gz_) gzclose(gz_); }
    // The next line with its newline; false at end of file.
    bool next(std::string& line) {
        line.clear();
        while (true) {
            if (pos_ == len_) {
                int n = gzread(gz_, buf_.data(), unsigned(buf_.size()));
                if (n < 0) { int e; die("%s: %s", path_.c_str(), gzerror(gz_, &e)); }
                if (n == 0) return !line.empty();
                len_ = size_t(n);
                pos_ = 0;
            }
            const char* s = buf_.data() + pos_;
            const char* nl = static_cast<const char*>(std::memchr(s, '\n', len_ - pos_));
            if (nl) {
                line.append(s, size_t(nl - s) + 1);
                pos_ += size_t(nl - s) + 1;
                return true;
            }
            line.append(s, len_ - pos_);
            pos_ = len_;
        }
    }

private:
    std::string path_;
    gzFile gz_ = nullptr;
    std::vector<char> buf_;
    size_t pos_ = 0, len_ = 0;
};

// write_fastq_files() for one FASTQ.
void extract(const std::string& fastq, const std::string& out_path, const FragMap& m) {
    LineReader in(fastq);
    int fd = create_or_die(out_path);
    OutBuf out(fd);
    ankerl::unordered_dense::set<std::string> captured;
    std::string l[4];
    while (true) {
        int got = 0;
        for (int i = 0; i < 4 && in.next(l[i]); i++) got++;
        if (got == 0) break;
        // Fastq_record: split(/\n/) must give 4 lines, the first starting with '@'.
        for (int i = 0; i < got; i++)
            if (!l[i].empty() && l[i].back() == '\n') l[i].pop_back();
        if (got != 4) die("Error, fastQ entry doesn't have 4 lines (%s)", fastq.c_str());
        if (l[0].empty() || l[0][0] != '@') die("Error, cannot identify first line as read name line: %s", l[0].c_str());
        // ($read_name) = split(/\s+/, $name_line); s/^\@//; strip /1 or /2.
        size_t end = l[0].find_first_of(" \t\n\r\f\v");
        std::string core = l[0].substr(1, end == std::string::npos ? std::string::npos : end - 1);
        if (core.size() > 2 && core[core.size() - 2] == '/' && (core.back() == '1' || core.back() == '2')) core.resize(core.size() - 2);
        auto it = m.find(core);
        if (it == m.end()) continue;
        captured.insert(core);
        out.put(l[0]).put('\n').put(l[1]).put('\n').put('+').put(it->second).put('\n').put(l[3]).put('\n');
    }
    out.flush();
    if (::close(fd) != 0) die("cannot close %s: %s", out_path.c_str(), std::strerror(errno));
    if (captured.size() != m.size()) {
        for (const auto& kv : m)
            if (!captured.count(kv.first)) die("Error, failed to capture fusion evidence reads from %s (e.g. %s)", fastq.c_str(), kv.first.c_str());
    }
}

}  // namespace

void extract_evidence_reads(const Table& predictions, const std::string& left_fq, const std::string& right_fq, const std::string& prefix) {
    const FragMap m = fragments(predictions);
    std::thread right;
    if (!right_fq.empty()) right = std::thread([&] { extract(right_fq, prefix + ".fusion_evidence_reads_2.fq", m); });
    extract(left_fq, prefix + ".fusion_evidence_reads_1.fq", m);
    if (right.joinable()) right.join();
}

// fsf evidence-reads --fusions <tsv> --left_fq <fq> [--right_fq <fq>] --output_prefix <prefix>
int cmd_evidence_reads(int argc, char** argv) {
    std::string fusions, left, right, samples, prefix;
    bool help = false;
    Options opt;
    opt.flag("help|h", &help);
    opt.str("fusions", &fusions);
    opt.str("left-fq", &left);
    opt.str("right-fq", &right);
    opt.str("samples-file", &samples);
    opt.str("output-prefix", &prefix);
    if (!opt.parse(argc, argv) || help || fusions.empty() || (left.empty() && samples.empty()) || prefix.empty()) {
        std::fputs("usage: fsf evidence-reads --fusions <tsv> --left-fq <fq> [--right-fq <fq>] --output-prefix <prefix>\n", stderr);
        return 255;
    }
    if (!samples.empty()) die("fsf evidence-reads: --samples-file isn't ported");
    if (left.find(',') != std::string::npos || right.find(',') != std::string::npos)
        die("fsf evidence-reads: comma-separated FASTQ lists aren't ported");
    extract_evidence_reads(read_table(fusions), left, right, prefix);
    
    return 0;
}

}  // namespace fsf
