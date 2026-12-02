// fsf map: drop-in for STAR-Fusion v1.15.1 util/STAR-Fusion.map_chimeric_reads_to_genes.
//
// For each chimeric alignment in Chimeric.out.junction, finds the annotated exons each side's
// aligned blocks overlap, keeps the best hit per gene, and appends both sides' hits as JSON
// columns. Output is byte-identical to the Perl run at --CPU 1, at every --CPU:
//   - The input is cut into --CPU byte ranges as the Perl threads cut it, but each line belongs to
//     the range it starts in. The Perl re-read the rest of a line cut by a range boundary as a
//     line of its own; when the cut fell in column 1, that copy had all 21 fields and no gene
//     hits, and could fail its read in the multimap filter. fsf drops it (behaviour table).
//   - Hits come in Set::IntervalTree's fetch order (ExonIndex fetch_rank), are stably sorted by
//     delta then gene_id, and the first hit per gene is kept.
//   - JSON matches JSON::XS: the key order Perl produces, and numbers vs strings as Perl holds
//     them (pt_align is a number after --, a string after ++'s magic string increment).
#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <fcntl.h>
#include <malloc.h>
#include <string>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>
#include <vector>

#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "core/cigar.hpp"
#include "core/log.hpp"
#include "core/exon_index.hpp"
#include "core/file_util.hpp"
#include "core/json_out.hpp"
#include "core/junction.hpp"
#include "core/mapped_file.hpp"
#include "core/out_buf.hpp"
#include "stages/records.hpp"

namespace fsf {
namespace {

const char* kUsage =
    "\n###################################################################################\n"
    "#\n"
    "#  fsf map: drop-in for STAR-Fusion.map_chimeric_reads_to_genes (v1.15.1)\n"
    "#\n"
    "#  Required:\n"
    "#\n"
    "#    --chimeric-junction|J <string>     Chimeric.out.junction file\n"
    "#\n"
    "#    --genome-lib-dir <string>          path to genome lib dir \n"
    "#\n"
    "#    --output-filename|O <string>         name of output filename\n"
    "#\n"
    "#  Optional:\n"
    "#\n"
    "#    --cpu <int>                        num threads (default: 1)\n"
    "#\n"
    "###################################################################################\n\n";

// One side's breakpoint coordinate after the Perl ++/--: its numeric value and, when Perl holds
// it as a string (after ++'s magic increment), that string.
struct Coord {
    int64_t value = 0;
    bool is_string = false;
    char text[24];
    size_t text_len = 0;
};

// $coord = ($orient eq '+') ? --$coord : ++$coord on side A; the reverse on side B.
// Perl's -- is numeric. ++ on a string of digits never used as a number is the magic string
// increment ("0099" -> "0100", "99" -> "100") and leaves a string; on anything else it is numeric.
bool adjust_coord(sv raw, bool increment, Coord& c) {
    int64_t v;
    if (!parse_i64(raw, v)) return false;
    bool all_digits = !raw.empty() && raw.size() < 20;
    for (char ch : raw) all_digits = all_digits && is_digit(ch);
    c.is_string = increment && all_digits;
    c.value = increment ? v + 1 : v - 1;
    if (c.is_string) {
        size_t n = raw.size();
        std::memcpy(c.text, raw.data(), n);
        size_t i = n;
        while (i > 0) {
            if (c.text[i - 1] != '9') { c.text[i - 1]++; break; }
            c.text[--i] = '0';
        }
        if (i == 0) {   // every digit carried: "99" -> "100"
            std::memmove(c.text + 1, c.text, n);
            c.text[0] = '1';
            n++;
        }
        c.text_len = n;
    }
    return true;
}

struct Side {
    sv chr, strand, cigar;
    int64_t aln_start = 0;
    Coord coord;
    bool left = true;
};

using Hit = MapHit2;

struct Scratch {
    std::vector<AlignedBlock> blocks;
    std::vector<const Exon*> fetched;
    std::vector<Hit> hits, kept;
    int64_t anchor = 0;
};

class Mapper {
public:
    explicit Mapper(const ExonIndex& idx) : idx_(idx), gene_rank_(idx.genes.byte_order_ranks()) {}

    // find_exon_junction_matches(): fills w.kept with the best hit per gene, in Perl's order.
    void find_hits(const Side& s, Scratch& w, sv read_name) const {
        w.hits.clear();
        w.kept.clear();
        char bad = 0;
        if (parse_chimeric_cigar(s.aln_start, s.cigar, w.blocks, &bad) != CigarStatus::Ok)
            die("Error, cannot parse cigar code [%c] (read %.*s)", bad, int(read_name.size()), read_name.data());
        // compute_anchor_length() dereferences the terminal block, so the Perl dies without one.
        if (w.blocks.empty())
            die("Can't use an undefined value as an ARRAY reference: cigar %.*s has no aligned block (read %.*s)",
                int(s.cigar.size()), s.cigar.data(), int(read_name.size()), read_name.data());
        const bool plus = s.strand == "+";
        const AlignedBlock& term = (s.left == plus) ? w.blocks.back() : w.blocks.front();
        w.anchor = term.read_rend - term.read_lend + 1;
        const ChrExons* c = idx_.chr(s.chr);
        for (const AlignedBlock& b : w.blocks) {
            if (b.genome_rend < b.genome_lend) {
                warn("map: %.*s:%lld-%lld coordinates out of order; alignment block skipped", int(s.chr.size()), s.chr.data(),
                             (long long)b.genome_lend, (long long)b.genome_rend);
                continue;
            }
            if (b.genome_lend == b.genome_rend || !c) continue;
            w.fetched.clear();
            c->for_each_overlap(b.genome_lend, b.genome_rend, [&](const Exon& e) { w.fetched.push_back(&e); });
            std::sort(w.fetched.begin(), w.fetched.end(),
                      [](const Exon* a, const Exon* b2) { return a->fetch_rank < b2->fetch_rank; });
            for (const Exon* e : w.fetched) {
                const bool sense = e->orient_text == s.strand;
                const bool plus_exon = e->orient_text == "+";
                // ($end5, $end3) = $exon_orient eq '+' ? (lend, rend) : (rend, lend);
                // sense: left takes end3, right end5; antisense: left end5, right end3.
                const bool use_end3 = sense == s.left;
                const bool is_lend = use_end3 ? !plus_exon : plus_exon;
                const int64_t ec = is_lend ? e->lend : e->rend;
                const int64_t d = s.coord.value > ec ? s.coord.value - ec : ec - s.coord.value;
                w.hits.push_back({e, d, sense, is_lend});
            }
        }
        // sort { $a->{delta} <=> $b->{delta} || $a->{gene_id} cmp $b->{gene_id} } (stable), then
        // the first hit per gene.
        std::stable_sort(w.hits.begin(), w.hits.end(), [&](const Hit& a, const Hit& b) {
            if (a.delta != b.delta) return a.delta < b.delta;
            return gene_rank_[a.exon->gene] < gene_rank_[b.exon->gene];
        });
        for (const Hit& h : w.hits) {
            bool seen = false;
            for (const Hit& k : w.kept)
                if (k.exon->gene == h.exon->gene) { seen = true; break; }
            if (!seen) w.kept.push_back(h);
        }
    }

    void put_hits_json(OutBuf& o, const Side& s, const Hit* hits, size_t n, int64_t anchor) const {
        if (n == 0) { o.put('.'); return; }
        o.put('[');
        for (size_t i = 0; i < n; i++) {
            const Hit& h = hits[i];
            const Exon& e = *h.exon;
            const sv gene = idx_.genes.name(e.gene);
            if (i) o.put(',');
            o.put("{\"delta\":").put_int(h.delta);
            o.put(h.sense ? ",\"sense_or_antisense\":\"sense\"" : ",\"sense_or_antisense\":\"antisense\"");
            o.put(",\"pt_align\":");
            if (s.coord.is_string) put_json_string(o, sv(s.coord.text, s.coord.text_len));
            else o.put_int(s.coord.value);
            o.put(",\"gene_id\":"); put_json_string(o, gene);
            o.put(",\"chr\":"); put_json_string(o, s.chr);
            o.put(",\"exon\":{\"lend\":"); put_json_string(o, e.lend_text);
            o.put(",\"orient\":"); put_json_string(o, e.orient_text);
            o.put(",\"chr\":"); put_json_string(o, s.chr);
            o.put(",\"gene\":"); put_json_string(o, gene);
            o.put(",\"rend\":"); put_json_string(o, e.rend_text);
            o.put(",\"token\":\"");   // join("^", gene, lend, rend, orient)
            put_json_escaped(o, gene); o.put('^');
            put_json_escaped(o, e.lend_text); o.put('^');
            put_json_escaped(o, e.rend_text); o.put('^');
            put_json_escaped(o, e.orient_text);
            o.put("\"},\"pt_exon\":"); put_json_string(o, h.pt_exon_is_lend ? e.lend_text : e.rend_text);
            o.put(",\"anchor_length\":").put_int(anchor);
            o.put('}');
        }
        o.put(']');
    }

private:
    const ExonIndex& idx_;
    std::vector<uint32_t> gene_rank_;
};

// map_chimeric_reads_to_genes_OneThread(), with its range boundary fixed: the range owns every
// line that starts in [begin, end). A range starting mid-line skips to the next line start (that
// line belongs to the previous range); the Perl re-read the rest of it as a line of its own.
// Skips comments and the header; processes lines with exactly 21 fields. Appends records and hits.
void map_range(const Mapper& m, const MappedFile& in, size_t begin, size_t end, std::vector<MapRec>& recs,
               std::vector<Hit>& hits) {
    Scratch wa, wb;
    Side a, b;
    a.left = true;
    b.left = false;
    sv f[kJunctionCols];
    const char* p = in.begin() + begin;
    const char* const eof = in.end();
    const char* const stop = in.begin() + end;
    if (begin > 0 && p[-1] != '\n') {
        const char* nl = static_cast<const char*>(std::memchr(p, '\n', size_t(eof - p)));
        p = nl ? nl + 1 : eof;
    }
    const char* released = p;
    while (p < stop) {
        if (p - released >= (16 << 20)) { in.release(released, p); released = p; }
        const char* nl = static_cast<const char*>(std::memchr(p, '\n', size_t(eof - p)));
        const char* next = nl ? nl + 1 : eof;
        sv line(p, size_t((nl ? nl : eof) - p));   // chomp
        p = next;
        if (!line.empty() && line[0] == '#') continue;
        if (line.substr(0, 16) == "chr_donorA\tbrkpt") continue;
        if (split_tabs(line, f, kJunctionCols) != kJunctionCols) continue;

        a.chr = f[0]; a.strand = f[2]; a.aln_start = 0; a.cigar = f[11];
        b.chr = f[3]; b.strand = f[5]; b.cigar = f[13];
        if (!adjust_coord(f[1], a.strand != "+", a.coord) || !adjust_coord(f[4], b.strand == "+", b.coord) ||
            !parse_i64(f[10], a.aln_start) || !parse_i64(f[12], b.aln_start))
            die("non-numeric coordinate in junction line for read %.*s", int(f[9].size()), f[9].data());
        m.find_hits(a, wa, f[9]);
        m.find_hits(b, wb, f[9]);
        if (wa.kept.size() > 65535 || wb.kept.size() > 65535) die("more than 65535 gene hits for read %.*s", int(f[9].size()), f[9].data());
        MapRec r;
        r.off = uint64_t(line.data() - in.begin());
        r.len = uint32_t(line.size());
        r.hit = uint32_t(hits.size());
        r.na = uint16_t(wa.kept.size());
        r.nb = uint16_t(wb.kept.size());
        r.anchor_a = int32_t(wa.anchor);
        r.anchor_b = int32_t(wb.anchor);
        recs.push_back(r);
        hits.insert(hits.end(), wa.kept.begin(), wa.kept.end());
        hits.insert(hits.end(), wb.kept.begin(), wb.kept.end());
    }
}

}  // namespace

bool pt_align_text(sv raw, sv strand, bool side_a, std::string& out) {
    Coord c;
    const bool increment = side_a ? strand != "+" : strand == "+";
    if (!adjust_coord(raw, increment, c)) return false;
    if (c.is_string) out.assign(c.text, c.text_len);
    else out = std::to_string(c.value);
    return true;
}

void run_map(const std::string& junctions, const std::string& lib, long cpu, MapResult& out) {
    if (cpu < 1) die("--cpu must be at least 1");
    const std::string ref_gtf = lib + "/ref_annot.gtf";
    struct stat st;
    if (stat(ref_gtf.c_str(), &st) != 0 || st.st_size == 0)
        die("Error, cannot locate reference annotation file: %s", ref_gtf.c_str());
    if (junctions.size() > 3 && junctions.compare(junctions.size() - 3, 3, ".gz") == 0)
        die("%s: gzipped junction files aren't supported (the Perl stage can't read them either)", junctions.c_str());
    note("parsing fusion evidence: %s", junctions.c_str());
    out.junctions = MappedFile::open_or_die(junctions.c_str());
    const MappedFile& in = out.junctions;
    if (const char* err = check_junction_header(in.view())) die("Error, file: %s %s", junctions.c_str(), err);
    out.index.load((lib + "/ref_annot.gtf.mini.sortu").c_str());
    Mapper mapper(out.index);

    // As the Perl: range = int(size / CPU); thread t covers [t*range, (t+1)*range). The last range
    // runs to the end of the file, so the output is the same at every --CPU.
    const size_t range = in.size() / size_t(cpu);
    std::vector<std::vector<MapRec>> recs(static_cast<size_t>(cpu));
    std::vector<std::vector<Hit>> hits(static_cast<size_t>(cpu));
    std::vector<std::thread> threads;
    for (long t = 0; t < cpu; t++) {
        const size_t b = size_t(t) * range, e = t + 1 == cpu ? in.size() : size_t(t + 1) * range;
        threads.emplace_back([&, t, b, e] { map_range(mapper, in, b, e, recs[size_t(t)], hits[size_t(t)]); });
    }
    for (auto& th : threads) th.join();
    // Concatenate in thread order (the Perl `cat`s its thread files in that order).
    size_t nr = 0, nh = 0;
    for (long t = 0; t < cpu; t++) { nr += recs[size_t(t)].size(); nh += hits[size_t(t)].size(); }
    out.recs.reserve(nr);
    out.hits.reserve(nh);
    for (long t = 0; t < cpu; t++) {
        const uint32_t base = uint32_t(out.hits.size());
        for (MapRec r : recs[size_t(t)]) { r.hit += base; out.recs.push_back(r); }
        out.hits.insert(out.hits.end(), hits[size_t(t)].begin(), hits[size_t(t)].end());
        std::vector<MapRec>().swap(recs[size_t(t)]);
        std::vector<Hit>().swap(hits[size_t(t)]);
    }
    if (out.hits.size() > UINT32_MAX) die("too many gene hits for the record format");
    malloc_trim(0);   // hand the per-thread vectors' memory back (glibc keeps freed thread arenas otherwise)
}

void write_map_lines(const MapResult& m, size_t begin, size_t end, OutBuf& out) {
    Mapper mapper(m.index);
    sv f[kJunctionCols];
    Side a, b;
    a.left = true;
    b.left = false;
    for (size_t i = begin; i < end; i++) {
        const MapRec& r = m.recs[i];
        split_tabs(m.line(r), f, kJunctionCols);
        a.chr = f[0]; a.strand = f[2];
        b.chr = f[3]; b.strand = f[5];
        adjust_coord(f[1], a.strand != "+", a.coord);
        adjust_coord(f[4], b.strand == "+", b.coord);
        for (int k = 0; k < kJunctionCols; k++) { out.put(f[k]); out.put('\t'); }
        mapper.put_hits_json(out, a, m.hits.data() + r.hit, r.na, r.anchor_a);
        out.put('\t');
        mapper.put_hits_json(out, b, m.hits.data() + r.hit + r.na, r.nb, r.anchor_b);
        out.put('\n');
    }
}

int cmd_map(int argc, char** argv) {
    std::string junctions, lib, output;
    long cpu = 1;
    bool help = false, debug = false;
    Options opt;
    opt.flag("h", &help);
    opt.str("chimeric-junction|J", &junctions);
    opt.str("genome-lib-dir", &lib);
    opt.integer("cpu", &cpu);
    opt.flag("d", &debug);
    opt.str("output-filename|O", &output);
    if (!opt.parse(argc, argv) || help || junctions.empty() || lib.empty() || output.empty()) {
        std::fputs(kUsage, stderr);
        return 255;
    }
    MapResult m;
    run_map(junctions, lib, cpu, m);
    write_map_file(m, output, cpu);
    return 0;
}

void write_map_file(const MapResult& m, const std::string& output, long cpu) {
    // Each thread writes an equal share of the records to a part file; the parts are joined in order.
    const size_t n = m.recs.size(), threads_n = size_t(std::max(1L, cpu));
    std::vector<std::string> parts(threads_n);
    std::vector<std::thread> threads;
    for (size_t t = 0; t < threads_n; t++) {
        parts[t] = output + ".fsf_part_" + std::to_string(t + 1);
        threads.emplace_back([&, t] {
            int fd = create_or_die(parts[t]);
            {
                OutBuf out(fd);
                write_map_lines(m, n * t / threads_n, n * (t + 1) / threads_n, out);
            }
            ::close(fd);
        });
    }
    for (auto& th : threads) th.join();
    int fd = create_or_die(output);
    join_parts(fd, parts.data(), parts.size());
    if (::close(fd) != 0) die("cannot close %s: %s", output.c_str(), std::strerror(errno));
}

}  // namespace fsf
