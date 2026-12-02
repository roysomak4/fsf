// Phase 5 step 5, parts b and c: FusionInspector's read BAMs and report. Drop-ins for:
//   fsf column-extractions   util/column_extractions.pl
//   fsf fi-retrieve-reads    util/retrieve_fusion_{junction,spanning}_reads_by_accession.pl
//   fsf fi-sam-to-bam        `samtools view -bT <fa> - | samtools sort - -o <bam>` and `samtools index`
//   fsf fi-index-bam         `samtools index`
//   fsf fi-report-json       util/create_fusion_inspector_igvjs.py (report JSON, ROI BED)
//   fsf fi-html              igv-reports 1.8.0 `create_report <json> <fa> --type fusion --track-config ...`
//
// fi-html fills igv-reports' fusion template (third_party/igv-reports, embedded at build time) as
// create_report does: the table JSON, and per fusion row a session (as a gzip+base64 data URI) with
// the contig's sequence and every track's data for that contig. Differences that don't change what
// the report shows: the gzip headers carry mtime 0 instead of the time of the run; BAM slices keep
// the input BAM's header (samtools view adds a @PG line naming its command); BED slices list the
// contig's lines in file order (igv-reports lists them in Python set order, from an interval tree).
#include <algorithm>
#include <atomic>
#include <thread>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

#include "ankerl/unordered_dense.h"
#include "cli/commands.hpp"
#include "core/delim.hpp"
#include "core/log.hpp"
#include "core/mapped_file.hpp"
#include "core/out_buf.hpp"
#include "core/json_dom.hpp"
#include "htslib/sam.h"
#include "stages/fi.hpp"
#include "zlib.h"

namespace fsf {
namespace {

bool perl_true(sv s) { return !s.empty() && s != "0"; }

std::vector<std::string> split_commas(const std::string& s) {   // split(/,/), trailing empties dropped
    std::vector<std::string> out;
    size_t start = 0;
    for (size_t i = 0; i <= s.size(); i++)
        if (i == s.size() || s[i] == ',') { out.push_back(s.substr(start, i - start)); start = i + 1; }
    while (!out.empty() && out.back().empty()) out.pop_back();
    return out;
}

std::string usage_die(const char* text) { std::fputs(text, stderr); std::exit(255); }

}  // namespace

// ---- column-extractions --------------------------------------------------------------------------

Table extract_columns(const Table& in, const std::vector<std::string>& names) {
    Table out;
    out.cols = names;
    std::vector<int> idx;
    for (const std::string& n : names) {
        const int k = in.col(n);
        if (k < 0) die("Error, missing value for required column field: %s", n.c_str());
        idx.push_back(k);
    }
    for (const Row& r : in.rows) {
        Row o;
        for (int k : idx) o.push_back(r[size_t(k)]);
        out.rows.push_back(std::move(o));
    }
    return out;
}

// fsf column-extractions inputFile.tab comma-delim-headers   (stdout)
int cmd_column_extractions(int argc, char** argv) {
    if (argc < 3 || !perl_true(argv[1]) || !perl_true(argv[2]))
        usage_die("\n\tusage: fsf column-extractions inputFile.tab comma-delim-headers\n\n");
    std::vector<std::string> names;
    {   // split(/,/, ...)
        std::string s = argv[2];
        size_t start = 0;
        for (size_t i = 0; i <= s.size(); i++)
            if (i == s.size() || s[i] == ',') { names.push_back(s.substr(start, i - start)); start = i + 1; }
        while (!names.empty() && names.back().empty()) names.pop_back();
    }
    const Table t = extract_columns(read_table(argv[1]), names);
    TableWriter w("-", t.cols);
    for (const Row& r : t.rows) w.row(r);
    return 0;
}

// ---- fi-retrieve-reads ---------------------------------------------------------------------------

// The SAM lines of `sam_text` (records only; header and blank lines skipped) for the reads that
// `accs` (LeftGene, RightGene and JunctionReads or SpanningFrags) lists, as the two Perl scripts
// pick them. Appends to `out`; returns how many wanted reads were not found.
size_t fi_retrieve_reads(const Table& accs, sv sam_text, bool spanning, std::string& out) {
    const int lg = accs.need("LeftGene", "read accessions"), rg = accs.need("RightGene", "read accessions");
    const int rl = accs.need(spanning ? "SpanningFrags" : "JunctionReads", "read accessions");
    ankerl::unordered_dense::set<std::string> want;
    for (const Row& r : accs.rows) {
        auto sym = [](const std::string& g) { return g.substr(0, g.find('^')); };   // s/\^.*$//
        const std::string contig = sym(r[size_t(lg)]) + "--" + sym(r[size_t(rg)]);
        for (std::string read : split_commas(r[size_t(rl)])) {
            if (spanning) {
                // s/^\&[^\@]+\@//
                if (read.size() > 2 && read[0] == '&') {
                    const size_t at = read.find('@', 1);
                    if (at != std::string::npos && at > 1) read.erase(0, at + 1);
                }
            } else if (read.size() >= 2 && read[read.size() - 2] == '/' && (read.back() == '1' || read.back() == '2')) {
                read.resize(read.size() - 2);   // s/\/[12]$//
            }
            want.insert(contig + "|" + read);
        }
    }
    ankerl::unordered_dense::set<std::string> seen;   // junction: names printed; spanning: "scaffold|full name"
    const char* p = sam_text.data();
    const char* end = p + sam_text.size();
    while (p < end) {
        const sv line = next_line(p, end);
        if (line.empty() || line[0] == '@' ||
            std::none_of(line.begin(), line.end(), [](char c) { return std::isalnum(static_cast<unsigned char>(c)) || c == '_'; }))
            continue;
        sv f[4];
        size_t start = 0;
        for (int i = 0; i < 4; i++) {
            size_t t = line.find('\t', start);
            f[i] = line.substr(start, t == sv::npos ? sv::npos : t - start);
            if (t == sv::npos) { start = line.size(); for (int j = i + 1; j < 4; j++) f[j] = sv(); break; }
            start = t + 1;
        }
        std::string core(f[0]);   // get_core_read_name(): s|/\d$||
        if (core.size() >= 2 && core[core.size() - 2] == '/' && is_digit(core.back())) core.resize(core.size() - 2);
        const std::string scaffold(f[2]);
        if (!spanning) {
            std::string name = core;
            const size_t rgp = line.find("RG:Z:");   // /RG:Z:(\S+)/
            if (rgp != sv::npos) {
                size_t e = rgp + 5;
                while (e < line.size() && !std::isspace(static_cast<unsigned char>(line[e]))) e++;
                if (e > rgp + 5) name = "&" + std::string(line.substr(rgp + 5, e - rgp - 5)) + "@" + name;
            }
            const std::string key = scaffold + "|" + name;
            if (want.count(key)) {
                out.append(line.data(), line.size());
                out.push_back('\n');
                seen.insert(key);
            }
        } else {
            const std::string key = scaffold + "|" + core;
            if (!want.count(key)) continue;
            const long flag = std::strtol(std::string(f[1]).c_str(), nullptr, 10);
            std::string full = key;
            if (flag & 0x40) full += "/1";
            else if (flag & 0x80) full += "/2";
            else die("Error cannot parse read end from %s", full.c_str());
            const std::string opposite = key + ((flag & 0x40) ? "/2" : "/1");
            if (seen.insert(full).second) {
                out.append(line.data(), line.size());
                out.push_back('\n');
                if (seen.count(opposite)) want.erase(key);
            }
        }
    }
    if (!spanning) for (const std::string& k : seen) want.erase(k);
    return want.size();
}

// fsf fi-retrieve-reads junction|spanning read_name.accs file.sam   (stdout)
int cmd_fi_retrieve_reads(int argc, char** argv) {
    if (argc < 4 || (std::strcmp(argv[1], "junction") != 0 && std::strcmp(argv[1], "spanning") != 0))
        usage_die("usage: fsf fi-retrieve-reads junction|spanning read_names.accs file.sam\n\n");
    const bool spanning = argv[1][0] == 's';
    const std::string sam = argv[3];
    if (sam.size() >= 4 && sam.compare(sam.size() - 4, 4, ".bam") == 0)
        die("fsf fi-retrieve-reads reads SAM text (FusionInspector gives it the .sam files)");
    MappedFile f = MappedFile::open_or_die(argv[3]);
    std::string out;
    const size_t missing = fi_retrieve_reads(read_table(argv[2]), f.view(), spanning, out);
    if (missing)
        note("missing %s reads, presumably filtered out earlier on: %zu", spanning ? "spanning" : "junction", missing);
    OutBuf o(1);
    o.put(out);
    return 0;
}

// ---- fi-sam-to-bam / fi-index-bam -----------------------------------------------------------------

// samtools view -bT <fasta> - | samtools sort - -o <bam>; samtools index <bam>. The header is
// @HD (SO:coordinate), the @SQ lines of <fasta>.fai and an fsf @PG line; records are sorted as
// samtools sort does (reference, position, reverse strand; ties in input order).
void fi_sam_to_bam(sv sam_text, const std::string& fasta, const std::string& bam, const std::string& command_line) {
    std::string htext = "@HD\tVN:1.6\tSO:coordinate\n";
    {
        MappedFile fai = MappedFile::open_or_die((fasta + ".fai").c_str());
        const char* p = fai.begin();
        while (p < fai.end()) {
            const sv line = next_line(p, fai.end());
            if (line.empty()) continue;
            const size_t t1 = line.find('\t'), t2 = line.find('\t', t1 + 1);
            if (t1 == sv::npos) die("malformed %s.fai", fasta.c_str());
            htext += "@SQ\tSN:" + std::string(line.substr(0, t1)) + "\tLN:" + std::string(line.substr(t1 + 1, t2 - t1 - 1)) + "\n";
        }
    }
    htext += "@PG\tID:fsf\tPN:fsf\tCL:" + command_line + "\n";
    sam_hdr_t* hdr = sam_hdr_parse(htext.size(), htext.c_str());
    if (!hdr) die("cannot build the BAM header for %s", bam.c_str());
    std::vector<bam1_t*> recs;
    kstring_t ks = KS_INITIALIZE;
    const char* p = sam_text.data();
    const char* end = p + sam_text.size();
    while (p < end) {
        const sv line = next_line(p, end);
        if (line.empty() || line[0] == '@') continue;
        ks.l = 0;
        kputsn(line.data(), line.size(), &ks);
        bam1_t* b = bam_init1();
        if (sam_parse1(&ks, hdr, b) < 0) die("cannot parse a SAM record for %s: %.*s", bam.c_str(), int(std::min<size_t>(line.size(), 200)), line.data());
        recs.push_back(b);
    }
    ks_free(&ks);
    std::stable_sort(recs.begin(), recs.end(), [](const bam1_t* a, const bam1_t* b) {
        const uint32_t ta = uint32_t(a->core.tid), tb = uint32_t(b->core.tid);
        if (ta != tb) return ta < tb;
        if (a->core.pos != b->core.pos) return a->core.pos < b->core.pos;
        return bam_is_rev(a) < bam_is_rev(b);
    });
    samFile* out = sam_open(bam.c_str(), "wb");
    if (!out) die("cannot write %s: %s", bam.c_str(), std::strerror(errno));
    if (sam_hdr_write(out, hdr) != 0) die("cannot write the header of %s", bam.c_str());
    for (bam1_t* b : recs) {
        if (sam_write1(out, hdr, b) < 0) die("cannot write %s", bam.c_str());
        bam_destroy1(b);
    }
    if (sam_close(out) != 0) die("cannot write %s", bam.c_str());
    sam_hdr_destroy(hdr);
    if (sam_index_build(bam.c_str(), 0) != 0) die("cannot index %s", bam.c_str());
}

// fsf fi-sam-to-bam --fasta <fa> -i <in.sam|-> -o <out.bam>
int cmd_fi_sam_to_bam(int argc, char** argv) {
    std::string fasta, in, out;
    for (int i = 1; i + 1 < argc; i += 2) {
        const std::string a = argv[i];
        if (a == "--fasta") fasta = argv[i + 1];
        else if (a == "-i") in = argv[i + 1];
        else if (a == "-o") out = argv[i + 1];
        else die("fsf fi-sam-to-bam: unknown option %s", a.c_str());
    }
    if (fasta.empty() || in.empty() || out.empty()) usage_die("usage: fsf fi-sam-to-bam --fasta <contigs.fa> -i <in.sam|-> -o <out.bam>\n");
    std::string cl = "fsf";
    for (int i = 1; i < argc; i++) { cl += ' '; cl += argv[i]; }
    if (in == "-") {
        std::string text;
        char buf[1 << 16];
        size_t n;
        while ((n = std::fread(buf, 1, sizeof buf, stdin)) > 0) text.append(buf, n);
        fi_sam_to_bam(text, fasta, out, cl);
    } else {
        MappedFile f = MappedFile::open_or_die(in.c_str());
        fi_sam_to_bam(f.view(), fasta, out, cl);
    }
    return 0;
}

// fsf fi-index-bam [--threads N] <bam>   (samtools index)
int cmd_fi_index_bam(int argc, char** argv) {
    int threads = 0, i = 1;
    if (argc > 3 && (std::strcmp(argv[1], "--threads") == 0 || std::strcmp(argv[1], "-@") == 0)) { threads = std::atoi(argv[2]); i = 3; }
    if (argc - i != 1) usage_die("usage: fsf fi-index-bam [--threads N] <bam>\n");
    if (sam_index_build3(argv[i], nullptr, 0, threads > 1 ? threads : 0) != 0) die("cannot index %s", argv[i]);
    return 0;
}

// ---- JSON, gzip and data URIs as Python writes them ------------------------------------------------

extern const char kIgvFusionTemplate[];
extern const unsigned long kIgvFusionTemplate_size;

namespace {

// json.dumps() string with ensure_ascii: the UTF-8 text decoded, non-ASCII as \uXXXX (surrogate
// pairs above the BMP), control characters as \n, \r, \t, \b, \f or \u00XX.
void py_json_string(sv s, std::string& out) {
    static const char* hex = "0123456789abcdef";
    auto u = [&](unsigned v) { out += "\\u"; for (int sh = 12; sh >= 0; sh -= 4) out += hex[(v >> sh) & 15]; };
    out += '"';
    for (size_t i = 0; i < s.size();) {
        const unsigned char c = static_cast<unsigned char>(s[i]);
        if (c < 0x80) {
            switch (c) {
                case '"': out += "\\\""; break;
                case '\\': out += "\\\\"; break;
                case '\n': out += "\\n"; break;
                case '\r': out += "\\r"; break;
                case '\t': out += "\\t"; break;
                case '\b': out += "\\b"; break;
                case '\f': out += "\\f"; break;
                default: if (c < 0x20) u(c); else out += char(c);
            }
            i++;
            continue;
        }
        int n = c >= 0xf0 ? 3 : c >= 0xe0 ? 2 : c >= 0xc0 ? 1 : -1;
        if (n < 0) die("text that isn't UTF-8 in a report field");
        unsigned cp = c & (0x3f >> n);
        for (int k = 1; k <= n; k++) {
            if (i + size_t(k) >= s.size()) die("text that isn't UTF-8 in a report field");
            const unsigned char d = static_cast<unsigned char>(s[i + size_t(k)]);
            if ((d & 0xc0) != 0x80) die("text that isn't UTF-8 in a report field");
            cp = (cp << 6) | (d & 0x3f);
        }
        i += size_t(n) + 1;
        if (cp >= 0x10000) { cp -= 0x10000; u(0xd800 + (cp >> 10)); u(0xdc00 + (cp & 0x3ff)); }
        else u(cp);
    }
    out += '"';
}

// json.dumps() of a parsed document, key order kept (Python's dict order), default separators.
void py_json_value(const JsonValue& v, std::string& out) {
    switch (v.kind) {
        case JsonValue::Null: out += "null"; break;
        case JsonValue::True: out += "true"; break;
        case JsonValue::False: out += "false"; break;
        case JsonValue::Number: {
            const bool integer = !v.text.empty() && std::all_of(v.text.begin() + (v.text[0] == '-'), v.text.end(), [](char c) { return is_digit(c); });
            if (!integer) die("fsf fi-html: track config number %s isn't an integer (Python would rewrite it)", v.text.c_str());
            out += v.text;
            break;
        }
        case JsonValue::String: py_json_string(v.text, out); break;
        case JsonValue::Array:
            out += '[';
            for (size_t i = 0; i < v.items.size(); i++) { if (i) out += ", "; py_json_value(v.items[i], out); }
            out += ']';
            break;
        case JsonValue::Object:
            out += '{';
            for (size_t i = 0; i < v.members.size(); i++) {
                if (i) out += ", ";
                py_json_string(v.members[i].first, out);
                out += ": ";
                py_json_value(v.members[i].second, out);
            }
            out += '}';
            break;
    }
}

// html.escape(s): & < > " '
std::string html_escape(sv s) {
    std::string o;
    for (char c : s) {
        switch (c) {
            case '&': o += "&amp;"; break;
            case '<': o += "&lt;"; break;
            case '>': o += "&gt;"; break;
            case '"': o += "&quot;"; break;
            case '\'': o += "&#x27;"; break;
            default: o += c;
        }
    }
    return o;
}

// gzip.compress(data) (level 9) with mtime 0.
std::string py_gzip(sv data) {
    std::string out = std::string("\x1f\x8b\x08\x00\x00\x00\x00\x00\x02\xff", 10);
    z_stream z{};
    if (deflateInit2(&z, 9, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY) != Z_OK) die("deflateInit2 failed");
    const size_t at = out.size();
    out.resize(at + deflateBound(&z, uLong(data.size())) + 16);
    z.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(data.data()));
    z.avail_in = uInt(data.size());
    z.next_out = reinterpret_cast<Bytef*>(&out[at]);
    z.avail_out = uInt(out.size() - at);
    if (deflate(&z, Z_FINISH) != Z_STREAM_END) die("deflate failed");
    out.resize(at + z.total_out);
    deflateEnd(&z);
    const uint32_t crc = uint32_t(crc32(0, reinterpret_cast<const Bytef*>(data.data()), uInt(data.size())));
    const uint32_t isize = uint32_t(data.size());
    for (uint32_t v : {crc, isize})
        for (int k = 0; k < 4; k++) out += char((v >> (8 * k)) & 0xff);
    return out;
}

std::string base64(sv d) {
    static const char* t = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::string o;
    o.reserve((d.size() + 2) / 3 * 4);
    size_t i = 0;
    for (; i + 2 < d.size(); i += 3) {
        const unsigned v = (unsigned(uint8_t(d[i])) << 16) | (unsigned(uint8_t(d[i + 1])) << 8) | uint8_t(d[i + 2]);
        o += t[v >> 18]; o += t[(v >> 12) & 63]; o += t[(v >> 6) & 63]; o += t[v & 63];
    }
    if (i + 1 == d.size()) {
        const unsigned v = unsigned(uint8_t(d[i])) << 16;
        o += t[v >> 18]; o += t[(v >> 12) & 63]; o += "==";
    } else if (i + 2 == d.size()) {
        const unsigned v = (unsigned(uint8_t(d[i])) << 16) | (unsigned(uint8_t(d[i + 1])) << 8);
        o += t[v >> 18]; o += t[(v >> 12) & 63]; o += t[(v >> 6) & 63]; o += '=';
    }
    return o;
}

// datauri.get_data_uri(): text is gzipped; bytes keep their own (gzip) compression.
std::string data_uri_text(sv text) { return "data:application/gzip;base64," + base64(py_gzip(text)); }
std::string data_uri_bytes(sv bytes) {
    const bool gz = bytes.size() >= 2 && uint8_t(bytes[0]) == 0x1f && uint8_t(bytes[1]) == 0x8b;
    return std::string(gz ? "data:application/gzip" : "data:application:octet-stream") + ";base64," + base64(bytes);
}

std::string slurp(const std::string& path) {
    MappedFile f = MappedFile::open_or_die(path.c_str());
    return std::string(f.view());
}

bool file_exists(const std::string& p) { struct stat st; return ::stat(p.c_str(), &st) == 0; }

}  // namespace

// ---- fi-report-json ------------------------------------------------------------------------------

// fsf fi-report-json --fusion_inspector_directory <dir> --json_outfile <json> --roi_outfile <bed> --file_prefix <prefix>
int cmd_fi_report_json(int argc, char** argv) {
    std::string dir, json_out, roi_out, prefix;
    for (int i = 1; i < argc; i++) {
        const std::string a = argv[i];
        auto val = [&](std::string& dst) { if (i + 1 >= argc) die("fsf fi-report-json: %s needs a value", a.c_str()); dst = argv[++i]; };
        if (a == "--fusion-inspector-directory") val(dir);
        else if (a == "--json-outfile") val(json_out);
        else if (a == "--roi-outfile") val(roi_out);
        else if (a == "--file-prefix") val(prefix);
        else die("fsf fi-report-json: unrecognized argument %s", a.c_str());
    }
    if (dir.empty() || json_out.empty() || roi_out.empty() || prefix.empty())
        usage_die("usage: fsf fi-report-json --fusion-inspector-directory <dir> --json-outfile <json> --roi-outfile <bed> --file-prefix <prefix>\n");
    static const std::vector<std::pair<std::string, std::string>> kEng = {
        {"#FusionName", "Fusion"}, {"num_LR", "# Long Reads"}, {"JunctionReadCount", "Junction Reads"},
        {"SpanningFragCount", "Spanning Fragments"}, {"FFPM", "Expr Level (FFPM)"}, {"SpliceType", "Splice Type"},
        {"LeftGene", "Left Gene"}, {"RightGene", "Right Gene"}, {"LeftBreakpoint", "Left Breakpoint"},
        {"RightBreakpoint", "Right Breakpoint"}, {"annots", "Annotations"}};
    const std::string table = dir + "/" + prefix + ".FusionInspector.fusions.abridged.tsv";
    const Table t = read_table(table);
    for (const Row& r : t.rows)
        for (const std::string& v : r)
            if ((!v.empty() && v[0] == '"') || v.find('\r') != std::string::npos)
                die("fsf fi-report-json: %s has a field starting with a double quote or holding a carriage return, which Python's csv module reads differently", table.c_str());
    // Columns with an English name, in the table's order; the JSON object sorts them by name.
    struct Out { std::string eng; int col; };
    std::vector<Out> outs;
    for (size_t c = 0; c < t.cols.size(); c++) {
        auto it = std::find_if(kEng.begin(), kEng.end(), [&](const auto& e) { return e.first == t.cols[c]; });
        if (it == kEng.end()) { note("no text conversion for header field: %s", t.cols[c].c_str()); continue; }
        int last = int(c);   // csv.DictReader keeps the last of repeated column names
        for (size_t d = c + 1; d < t.cols.size(); d++) if (t.cols[d] == t.cols[c]) last = int(d);
        if (std::none_of(outs.begin(), outs.end(), [&](const Out& o) { return o.eng == it->second; })) outs.push_back({it->second, last});
    }
    std::sort(outs.begin(), outs.end(), [](const Out& a, const Out& b) { return a.eng < b.eng; });
    const int name = t.need("#FusionName", table), lb = t.need("LeftLocalBreakpoint", table), rb = t.need("RightLocalBreakpoint", table);
    std::string js = "{\n  \"fusions\": [";
    std::string roi;
    for (size_t i = 0; i < t.rows.size(); i++) {
        const Row& r = t.rows[i];
        js += i ? ",\n    " : "\n    ";
        if (outs.empty()) js += "{}";
        else {
            js += "{";
            for (size_t k = 0; k < outs.size(); k++) {
                js += k ? ",\n      " : "\n      ";
                py_json_string(outs[k].eng, js);
                js += ": ";
                py_json_string(r[size_t(outs[k].col)], js);
            }
            js += "\n    }";
        }
        char* endp = nullptr;
        const long long right = std::strtoll(r[size_t(rb)].c_str(), &endp, 10);
        if (r[size_t(rb)].empty() || *endp) die("fsf fi-report-json: RightLocalBreakpoint %s isn't an integer", r[size_t(rb)].c_str());
        roi += r[size_t(name)] + "\t" + r[size_t(lb)] + "\t" + std::to_string(right - 1) + "\n";
    }
    js += t.rows.empty() ? "]\n}" : "\n  ]\n}";
    {
        FILE* f = std::fopen(json_out.c_str(), "w");
        if (!f || std::fwrite(js.data(), 1, js.size(), f) != js.size() || std::fclose(f) != 0) die("cannot write %s", json_out.c_str());
        f = std::fopen(roi_out.c_str(), "w");
        if (!f || std::fwrite(roi.data(), 1, roi.size(), f) != roi.size() || std::fclose(f) != 0) die("cannot write %s", roi_out.c_str());
    }
    const std::string trinity = dir + "/IGV_inputs/TrinityFusion.bed";
    if (!file_exists(trinity)) {
        FILE* f = std::fopen(trinity.c_str(), "a");
        if (!f) die("cannot create %s: %s", trinity.c_str(), std::strerror(errno));
        std::fclose(f);
    }
    return 0;
}

// ---- fi-html -------------------------------------------------------------------------------------

namespace {

// igv-reports' FeatureReader over a BED file (parse_bed): the lines of one contig, with their
// newlines as read, after the file's "track" line if it has one.
class BedSlicer {
public:
    explicit BedSlicer(const std::string& path) {
        const std::string text = slurp(path);
        const char* p = text.data();
        const char* end = p + text.size();
        while (p < end) {
            const char* q = static_cast<const char*>(std::memchr(p, '\n', size_t(end - p)));
            const char* next = q ? q + 1 : end;
            const sv line(p, size_t(next - p));
            p = next;
            if (line.substr(0, 5) == "track") { trackline_ = std::string(line); continue; }
            if (line.substr(0, 1) == "#" || line.substr(0, 7) == "browser") continue;
            sv body = line;
            while (!body.empty() && body.back() == '\n') body.remove_suffix(1);
            while (!body.empty() && body.back() == '\r') body.remove_suffix(1);
            std::vector<sv> tok;
            size_t s = 0;
            for (size_t i = 0; i <= body.size(); i++)
                if (i == body.size() || body[i] == '\t') { tok.push_back(body.substr(s, i - s)); s = i + 1; }
            if (tok.size() < 3) continue;
            const long long start = py_int(tok[1], path);
            if (start < 0) continue;
            const long long stop = py_int(tok[2], path);
            if (stop <= start) die("fsf fi-html: %s has a feature of length <= 0 (%.*s), which igv-reports' interval tree rejects", path.c_str(),
                                   int(std::min<size_t>(body.size(), 120)), body.data());
            by_chr_[std::string(tok[0])] += line;
        }
    }
    std::string slice(const std::string& chr) const {
        auto it = by_chr_.find(chr);
        return trackline_ + (it == by_chr_.end() ? std::string() : it->second);
    }

private:
    static long long py_int(sv s, const std::string& path) {   // int(): surrounding whitespace allowed
        std::string t(s);
        char* e = nullptr;
        const long long v = std::strtoll(t.c_str(), &e, 10);
        while (e && *e && std::isspace(static_cast<unsigned char>(*e))) e++;
        if (t.empty() || !e || *e) die("fsf fi-html: %s has a BED coordinate that isn't an integer: %s", path.c_str(), t.c_str());
        return v;
    }
    std::string trackline_;
    ankerl::unordered_dense::map<std::string, std::string> by_chr_;
};

// samtools view -b -h -F <flags> <bam> <contig>: the BAM bytes (BGZF) of the contig's records.
class BamSlicer {
public:
    BamSlicer(const std::string& path, int exclude, std::string tmp) : path_(path), exclude_(exclude), tmp_(std::move(tmp)) {
        in_ = sam_open(path.c_str(), "r");
        if (!in_) die("cannot open %s: %s", path.c_str(), std::strerror(errno));
        hdr_ = sam_hdr_read(in_);
        if (!hdr_) die("cannot read the header of %s", path.c_str());
        idx_ = sam_index_load(in_, path.c_str());
        if (!idx_) die("cannot load the index of %s", path.c_str());
    }
    ~BamSlicer() { hts_idx_destroy(idx_); sam_hdr_destroy(hdr_); sam_close(in_); }
    BamSlicer(const BamSlicer&) = delete;
    BamSlicer& operator=(const BamSlicer&) = delete;
    std::string slice(const std::string& chr) {
        if (sam_hdr_name2tid(hdr_, chr.c_str()) < 0) die("fsf fi-html: %s has no sequence %s", path_.c_str(), chr.c_str());
        samFile* out = sam_open(tmp_.c_str(), "wb");
        if (!out) die("cannot write %s: %s", tmp_.c_str(), std::strerror(errno));
        if (sam_hdr_write(out, hdr_) != 0) die("cannot write %s", tmp_.c_str());
        hts_itr_t* it = sam_itr_querys(idx_, hdr_, chr.c_str());
        if (!it) die("cannot query %s for %s", path_.c_str(), chr.c_str());
        bam1_t* b = bam_init1();
        int r;
        while ((r = sam_itr_next(in_, it, b)) >= 0)
            if (!(b->core.flag & exclude_) && sam_write1(out, hdr_, b) < 0) die("cannot write %s", tmp_.c_str());
        if (r < -1) die("cannot read %s", path_.c_str());
        bam_destroy1(b);
        hts_itr_destroy(it);
        if (sam_close(out) != 0) die("cannot write %s", tmp_.c_str());
        std::string bytes = slurp(tmp_);
        ::unlink(tmp_.c_str());
        return bytes;
    }

private:
    std::string path_;
    int exclude_;
    std::string tmp_;
    samFile* in_ = nullptr;
    sam_hdr_t* hdr_ = nullptr;
    hts_idx_t* idx_ = nullptr;
};

}  // namespace

// fsf fi-html <fusions.json> <contigs.fa> --type fusion --track-config <tracks.json> --output <html>
int cmd_fi_html(int argc, char** argv) {
    std::vector<std::string> positional, track_configs;
    std::string type, output = "igvjs_viewer.html", fasta;
    long exclude = 1536;
    for (int i = 1; i < argc; i++) {
        const std::string a = argv[i];
        auto val = [&]() -> std::string { if (i + 1 >= argc) die("fsf fi-html: %s needs a value", a.c_str()); return argv[++i]; };
        if (a == "--type") type = val();
        else if (a == "--output") output = val();
        else if (a == "--fasta") fasta = val();
        else if (a == "--exclude-flags") exclude = std::strtol(val().c_str(), nullptr, 10);
        else if (a == "--flanking") val();   // fusion sessions show whole contigs; flanking isn't used
        else if (a == "--track-config") { while (i + 1 < argc && argv[i + 1][0] != '-') track_configs.push_back(argv[++i]); }
        else if (a.size() > 1 && a[0] == '-') die("fsf fi-html: option %s is not supported (only what FusionInspector passes)", a.c_str());
        else positional.push_back(a);
    }
    if (positional.empty() || type != "fusion") usage_die("usage: fsf fi-html <fusions.json> <contigs.fa> --type fusion --track-config <tracks.json> --output <html>\n");
    if (fasta.empty() && positional.size() > 1) fasta = positional[1];
    if (fasta.empty()) die("fsf fi-html: a contig FASTA is needed");

    // GenericTable.from_fusionjson
    JsonValue doc;
    if (!json_parse(slurp(positional[0]), doc) || !doc.get("fusions") || doc.get("fusions")->kind != JsonValue::Array)
        die("fsf fi-html: %s isn't a FusionInspector report JSON", positional[0].c_str());
    static const char* kHeader[] = {"Fusion", "# Long Reads", "Junction Reads", "Spanning Fragments", "Expr Level (FFPM)",
                                    "Splice Type", "Left Gene", "Left Breakpoint", "Right Breakpoint", "Annotations"};
    const std::vector<JsonValue>& records = doc.get("fusions")->items;
    auto field = [&](const JsonValue& rec, const char* h) -> std::string {
        const JsonValue* v = rec.get(h);
        if (!v) return "";
        if (v->kind != JsonValue::String) die("fsf fi-html: field %s of the report JSON isn't text", h);
        return v->text;
    };
    std::string table_json = "{\"headers\": [\"unique_id\"";
    for (const char* h : kHeader) { table_json += ", "; py_json_string(html_escape(h), table_json); }
    table_json += "], \"rows\": [";
    for (size_t i = 0; i < records.size(); i++) {
        if (i) table_json += ", ";
        table_json += "[" + std::to_string(i);
        for (const char* h : kHeader) { table_json += ", "; py_json_string(html_escape(field(records[i], h)), table_json); }
        table_json += "]";
    }
    table_json += "]}";

    // Track configs (--track-config): url resolved against the config file's folder unless it exists as given.
    struct Track { JsonValue config; std::string format, type, path; };
    std::vector<Track> tracks;
    for (const std::string& tc : track_configs) {
        JsonValue arr;
        if (!json_parse(slurp(tc), arr) || arr.kind != JsonValue::Array) die("fsf fi-html: %s isn't a JSON array of track configs", tc.c_str());
        for (JsonValue& c : arr.items) {
            Track t;
            t.config = c;
            const JsonValue* url = c.get("url");
            const JsonValue* fmt = c.get("format");
            const JsonValue* ty = c.get("type");
            if (!url || !fmt || !ty || url->kind != JsonValue::String) die("fsf fi-html: every track config in %s needs url, format and type", tc.c_str());
            t.format = fmt->text;
            t.type = ty->text;
            t.path = url->text;
            if (!(t.path.rfind("http://", 0) == 0 || t.path.rfind("https://", 0) == 0 || t.path[0] == '/') && !file_exists(t.path)) {
                const size_t slash = tc.rfind('/');
                t.path = (slash == std::string::npos ? std::string() : tc.substr(0, slash + 1)) + t.path;
            }
            for (auto& m : t.config.members) if (m.first == "url") m.second.text = t.path;
            if (t.format != "bam" && t.format != "bed") die("fsf fi-html: track format %s is not supported (FusionInspector uses bam and bed)", t.format.c_str());
            tracks.push_back(std::move(t));
        }
    }
    // Track configs as each session writes them: the url is the slice's data URI; "height"
    // (alignments) and "order" are added where missing, as igv-reports does to the shared config.
    for (size_t k = 0; k < tracks.size(); k++) {
        Track& t = tracks[k];
        auto add = [&](const char* key, const std::string& number) {
            if (t.config.get(key)) return;
            JsonValue v;
            v.kind = JsonValue::Number;
            v.text = number;
            t.config.members.emplace_back(key, v);
        };
        if (t.type == "alignment") add("height", "500");
        add("order", std::to_string(k + 1));
    }
    std::vector<std::unique_ptr<BedSlicer>> beds(tracks.size());
    for (size_t k = 0; k < tracks.size(); k++)
        if (tracks[k].format == "bed") beds[k] = std::make_unique<BedSlicer>(tracks[k].path);
    ankerl::unordered_dense::map<std::string, std::string> seqs;
    for (auto& [acc, seq] : fi_read_fasta(fasta)) seqs.emplace(acc, std::move(seq));
    std::vector<std::string> chrs(records.size());
    for (size_t i = 0; i < records.size(); i++) {
        chrs[i] = field(records[i], "Fusion");
        if (!seqs.count(chrs[i])) die("fsf fi-html: %s has no sequence %s", fasta.c_str(), chrs[i].c_str());
    }

    // The sessions, built on several threads (each with its own BAM readers and slice file); the
    // output doesn't depend on how many. Most of the time is gzip level 9, as igv-reports uses.
    std::vector<std::string> session_uri(records.size());
    {
        std::atomic<size_t> next{0};
        auto work = [&](size_t worker) {
            std::vector<std::unique_ptr<BamSlicer>> bams(tracks.size());
            for (size_t k = 0; k < tracks.size(); k++)
                if (tracks[k].format == "bam")
                    bams[k] = std::make_unique<BamSlicer>(tracks[k].path, int(exclude),
                                                          output + ".fsf_slice." + std::to_string(worker) + ".tmp.bam");
            for (size_t i; (i = next.fetch_add(1)) < records.size();) {
                const std::string& chr = chrs[i];
                std::string session = "{\"locus\": ";
                py_json_string(chr, session);
                session += ", \"reference\": {\"fastaURL\": ";
                py_json_string(data_uri_text(">" + chr + ":None-None\n" + seqs.at(chr)), session);
                session += "}, \"tracks\": [";
                std::string roi;
                bool first_track = true;
                for (size_t k = 0; k < tracks.size(); k++) {
                    JsonValue config = tracks[k].config;
                    const std::string uri = tracks[k].format == "bam" ? data_uri_bytes(bams[k]->slice(chr)) : data_uri_text(beds[k]->slice(chr));
                    for (auto& m : config.members) if (m.first == "url") m.second.text = uri;
                    std::string js;
                    py_json_value(config, js);
                    if (tracks[k].type == "roi") { roi += roi.empty() ? "" : ", "; roi += js; }
                    else { session += first_track ? "" : ", "; session += js; first_track = false; }
                }
                session += "]";
                if (!roi.empty()) session += ", \"roi\": [" + roi + "]";
                session += "}";
                session_uri[i] = data_uri_text(session);
            }
        };
        const size_t n = std::min<size_t>(records.size(), std::clamp<size_t>(std::thread::hardware_concurrency(), 1, 16));
        std::vector<std::thread> pool;
        for (size_t t = 1; t < n; t++) pool.emplace_back(work, t);
        work(0);
        for (std::thread& t : pool) t.join();
    }
    for (size_t i = 0; i < records.size(); i++) note("working on variant %zu/%zu", i + 1, records.size());
    std::string sessions = "{";
    for (size_t i = 0; i < session_uri.size(); i++) {
        sessions += i ? ", " : "";
        py_json_string(std::to_string(i), sessions);
        sessions += ": ";
        py_json_string(session_uri[i], sessions);
    }
    sessions += "}";

    // The template, line by line, with the two placeholders filled.
    const sv tpl(kIgvFusionTemplate, kIgvFusionTemplate_size);
    std::string html;
    html.reserve(tpl.size() + table_json.size() + sessions.size());
    for (size_t p = 0; p < tpl.size();) {
        size_t q = tpl.find('\n', p);
        q = q == sv::npos ? tpl.size() : q + 1;
        std::string line(tpl.substr(p, q - p));
        p = q;
        for (auto [ph, val] : {std::pair<const char*, const std::string*>{"\"@TABLE_JSON@\"", &table_json},
                               std::pair<const char*, const std::string*>{"\"@SESSION_DICTIONARY@\"", &sessions}}) {
            for (size_t at = line.find(ph); at != std::string::npos; at = line.find(ph, at + val->size())) line.replace(at, std::strlen(ph), *val);
        }
        html += line;
    }
    FILE* f = std::fopen(output.c_str(), "w");
    if (!f || std::fwrite(html.data(), 1, html.size(), f) != html.size() || std::fclose(f) != 0) die("cannot write %s", output.c_str());
    return 0;
}

}  // namespace fsf
