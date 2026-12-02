// FusionInspector's alignment step (FI 3418788), steps 2 of the Phase 5 port:
//
// fsf fi-star: drop-in for util/run_FI_STAR.pl. Same options; builds the same STAR commands (STAR
//   stays a separate program): a genomeGenerate of --genome into <genome>.star.idx when that folder
//   is missing, then the alignment, run in --out_dir with the Perl Pipeliner's checkpoints
//   (star_align.ok, <prefix>.sortedByCoord.out.bam.ok, <prefix>.sortedByCoord.out.bam.bai.ok) and
//   its pipeliner.<pid>.cmds log. The BAM is renamed and indexed (.bai, as `samtools index`) here,
//   with htslib, instead of by `mv` and `samtools`.
//
// fsf fi-dedup: drop-in for util/bam_mark_duplicates.py (-i/--input_bam, -o/--output_bam,
//   -r/--remove_dups). The input must be coordinate-sorted (@HD SO:coordinate). Placed records are
//   read in order (the script's fetch() over the index skips unplaced ones). Per contig, a record
//   is a duplicate when (a) its name was queued at this start, or (b) its mate starts to its right
//   at a mate start already seen at this start, which queues its name under the mate start, so
//   the mate is a duplicate too. Duplicates get flag 0x400, or are left out with --remove_dups;
//   other records are written unchanged, under the input's header. --threads N decompresses and
//   compresses the BGZF blocks on N threads; the output is the same bytes.
#include <cerrno>
#include <cctype>
#include <cmath>
#include <functional>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

#include "ankerl/unordered_dense.h"
#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "core/common.hpp"
#include "core/log.hpp"
#include "htslib/sam.h"
#include "htslib/thread_pool.h"

namespace fsf {
namespace {

bool exists(const std::string& p) { struct stat st; return stat(p.c_str(), &st) == 0; }
bool is_dir(const std::string& p) { struct stat st; return stat(p.c_str(), &st) == 0 && S_ISDIR(st.st_mode); }
int64_t file_size(const std::string& p) { struct stat st; return stat(p.c_str(), &st) == 0 ? int64_t(st.st_size) : 0; }

std::string cwd() {
    std::vector<char> buf(4096);
    if (!getcwd(buf.data(), buf.size())) die("getcwd: %s", std::strerror(errno));
    return buf.data();
}

// Pipeliner::ensure_full_path
std::string full_path(const std::string& p) { return !p.empty() && p[0] == '/' ? p : cwd() + "/" + p; }

// `which <prog>`: the first executable on $PATH, or the name itself when it has a '/'.
std::string which(const std::string& prog) {
    if (prog.find('/') != std::string::npos) return access(prog.c_str(), X_OK) == 0 ? prog : std::string();
    const char* path = std::getenv("PATH");
    std::string p = path ? path : "";
    size_t start = 0;
    while (start <= p.size()) {
        size_t colon = p.find(':', start);
        if (colon == std::string::npos) colon = p.size();
        std::string dir = p.substr(start, colon - start);
        if (dir.empty()) dir = ".";
        const std::string cand = dir + "/" + prog;
        struct stat st;
        if (stat(cand.c_str(), &st) == 0 && S_ISREG(st.st_mode) && access(cand.c_str(), X_OK) == 0) return cand;
        start = colon + 1;
    }
    return std::string();
}

// Perl's system($cmd) through /bin/sh; returns its status as Perl's $? would hold it.
int run_shell(const std::string& cmd) {
    return run_logged("/bin/sh", cmd);
}

void touch(const std::string& p) {
    FILE* f = std::fopen(p.c_str(), "a");
    if (!f || std::fclose(f) != 0) die("Error creating checkpoint file: %s", p.c_str());
}

// Perl split(/\s+/, $s): leading empty field kept, trailing ones dropped.
std::vector<std::string> split_ws(const std::string& s) {
    std::vector<std::string> out;
    size_t i = 0;
    std::string cur;
    bool any = false;
    for (; i < s.size(); i++) {
        if (std::isspace(static_cast<unsigned char>(s[i]))) {
            out.push_back(cur);
            cur.clear();
            while (i + 1 < s.size() && std::isspace(static_cast<unsigned char>(s[i + 1]))) i++;
            any = true;
        } else {
            cur += s[i];
        }
    }
    out.push_back(cur);
    (void)any;
    while (!out.empty() && out.back().empty()) out.pop_back();
    return out;
}

// samtools index <bam>: a .bai beside it (threads decompress; the index is the same).
void index_bam(const std::string& bam, int threads) {
    if (sam_index_build3(bam.c_str(), nullptr, 0, threads > 1 ? threads : 0) != 0) die("cannot index %s", bam.c_str());
}

// One command of the Perl Pipeliner (verbose 2): logged, skipped when its checkpoint exists, else
// run and checkpointed.
struct Pipeline {
    FILE* log = nullptr;
    void step(const std::string& logged, const std::string& checkpoint, const std::function<bool()>& run) {
        std::fprintf(log, "%s\n", logged.c_str());
        std::fflush(log);
        if (exists(checkpoint)) {
            note("skipping %s: checkpoint %s exists", logged.c_str(), checkpoint.c_str());
            return;
        }
        if (!run()) die("STAR failed: %s", logged.c_str());
        touch(checkpoint);
    }
};

}  // namespace

int cmd_fi_star(int argc, char** argv) {
    std::string genome, patch, reads, samples_file, out_prefix = "star", gtf, out_dir, star_path = "STAR", xtra;
    long cpu = 2, max_mate_dist = 100000;
    bool help = false, adv = false, prep_only = false, only_fusion = false, capture = false, chim = false, no_boost = false;
    Options opt;
    opt.flag("h", &help);
    opt.str("genome", &genome);
    opt.str("patch", &patch);
    opt.str("reads", &reads);
    opt.str("samples-file", &samples_file);
    opt.integer("cpu", &cpu);
    opt.str("out-prefix", &out_prefix);
    opt.str("G", &gtf);
    opt.str("out-dir", &out_dir);
    opt.flag("adv", &adv);
    opt.str("star-path", &star_path);
    opt.flag("prep-reference-only", &prep_only);
    opt.flag("only-fusion-reads", &only_fusion);
    opt.flag("capture-genome-alignments", &capture);
    opt.flag("chim-search", &chim);
    opt.integer("max-mate-dist", &max_mate_dist);
    opt.flag("no-splice-score-boost", &no_boost);
    opt.str("star-xtra-params", &xtra);
    if (!opt.parse(argc, argv) || help || genome.empty() || (reads.empty() && samples_file.empty())) {
        std::fputs("usage: fsf fi-star --genome <fa> (--reads \"left.fq right.fq\" | --samples-file <file>) [--patch <fa>]\n"
                   "         [-G <gtf>] [--cpu 2] [--out-prefix star] [--out-dir <dir>] [--star-path STAR] [--max-mate-dist 100000]\n"
                   "         [--only-fusion-reads | --capture-genome-alignments] [--chim-search] [--no-splice-score-boost]\n"
                   "         [--star-xtra-params \"...\"] [--prep-reference-only]\n", stderr);
        return 2;
    }
    if (!opt.leftover().empty()) {
        std::string rest;
        for (const auto& a : opt.leftover()) rest += (rest.empty() ? "" : " ") + a;
        die("Error, cannot recognize opts: %s", rest.c_str());
    }
    const std::string star = which(star_path);
    if (star.empty()) die("Error, cannot locate STAR program. Be sure it's in your PATH setting.  ");
    if (!samples_file.empty() && !reads.empty()) die("Error, must specify --reads or --samples-file, not both");

    genome = full_path(genome);
    if (!gtf.empty()) gtf = full_path(gtf);
    std::string read_group_ids;
    if (!reads.empty()) {
        std::vector<std::string> files = split_ws(reads);
        std::string joined;
        for (size_t i = 0; i < files.size(); i++) {
            if (!files[i].empty()) files[i] = full_path(files[i]);
            if (i) joined += ' ';
            joined += files[i];
        }
        reads = joined;
    } else {
        FILE* f = std::fopen(samples_file.c_str(), "r");
        if (!f) die("Error, cannot open file: %s", samples_file.c_str());
        std::vector<std::string> lefts, rights, groups;
        char* line = nullptr;
        size_t cap = 0;
        ssize_t n;
        while ((n = getline(&line, &cap, f)) > 0) {
            std::string l(line, size_t(n));
            if (!l.empty() && l.back() == '\n') l.pop_back();
            std::vector<std::string> x;
            size_t s = 0;
            while (true) {
                size_t t = l.find('\t', s);
                x.push_back(l.substr(s, t == std::string::npos ? std::string::npos : t - s));
                if (t == std::string::npos) break;
                s = t + 1;
            }
            while (!x.empty() && x.back().empty()) x.pop_back();   // Perl split drops trailing empties
            x.resize(std::max<size_t>(x.size(), 3));
            groups.push_back("ID:" + x[0]);
            if (file_size(x[1]) == 0) die("Error, cannot locate file: %s", x[1].c_str());
            lefts.push_back(full_path(x[1]));
            if (!x[2].empty()) {
                if (file_size(x[2]) == 0) die("Error, cannot locate file: %s", x[2].c_str());
                rights.push_back(full_path(x[2]));
            }
        }
        std::free(line);
        std::fclose(f);
        for (size_t i = 0; i < lefts.size(); i++) reads += (i ? "," : "") + lefts[i];
        if (!rights.empty()) {
            reads += ' ';
            for (size_t i = 0; i < rights.size(); i++) reads += (i ? "," : "") + rights[i];
        }
        for (size_t i = 0; i < groups.size(); i++) read_group_ids += (i ? " , " : "") + groups[i];
    }

    if (!out_dir.empty()) {
        if (!is_dir(out_dir) && mkdir(out_dir.c_str(), 0777) != 0) die("Error, cannot mkdir %s", out_dir.c_str());
        if (chdir(out_dir.c_str()) != 0) die("Error, cannot cd to %s", out_dir.c_str());
    }

    const int64_t genome_size = file_size(genome);
    const int64_t min_ram = int64_t(1) << 30;
    const int64_t ram = std::max(genome_size * 15, min_ram);
    const std::string star_index = genome + ".star.idx";
    if (!is_dir(star_index)) {
        if (mkdir(star_index.c_str(), 0777) != 0) die("Error, cannot mkdir %s", star_index.c_str());
        // int(log(size) / log(2) / 2), as the Perl computes it
        const long sa_bases = long(std::log(double(genome_size)) / std::log(2.0) / 2);
        std::string cmd = star + " --runThreadN " + std::to_string(cpu) + " --runMode genomeGenerate --genomeDir " + star_index +
                          "  --genomeFastaFiles " + genome + "  --genomeSAindexNbases " + std::to_string(sa_bases) +
                          " --limitGenomeGenerateRAM " + std::to_string(ram) + " ";
        if (!gtf.empty()) cmd += " --sjdbGTFfile " + gtf + "  --sjdbOverhang 150 ";
        if (int ret = run_shell(cmd)) die_child("STAR genomeGenerate", ret);
        touch(star_index + "/build.ok");
        if (prep_only) {
            note("built the genome index; stopping here (--prep-reference-only)");
            return 0;
        }
    }

    const std::string mmd = std::to_string(max_mate_dist);
    std::string cmd = star + " " + " --runThreadN " + std::to_string(cpu) + " " + " --genomeDir " + star_index + " " +
                      " --outSAMtype BAM SortedByCoordinate " + " --twopassMode None " + " --alignSJDBoverhangMin 10 " +
                      " --genomeSuffixLengthMax 10000" + " --alignInsertionFlush Right  " + " --alignMatesGapMax " + mmd + " " +
                      " --alignIntronMax " + mmd + " " + " --outSAMattributes All ";
    if (reads.size() > 1000) {
        const std::string params = "star_params." + std::to_string(getpid()) + ".txt";
        FILE* f = std::fopen(params.c_str(), "w");
        if (!f) die("Error, cannot write to file: %s", params.c_str());
        std::fprintf(f, "readFilesIn %s\n", reads.c_str());
        if (!read_group_ids.empty()) std::fprintf(f, "outSAMattrRGline %s\n", read_group_ids.c_str());
        std::fclose(f);
        cmd += " --parametersFiles " + params + " ";
    } else {
        cmd += " --readFilesIn " + reads + " ";
        if (!read_group_ids.empty()) cmd += " --outSAMattrRGline " + read_group_ids + " ";
    }
    if (chim) cmd += std::string(" --chimJunctionOverhangMin 12 ") + " --chimSegmentMin 12 " + " --chimSegmentReadGapMax 3 ";
    if (!patch.empty()) {
        cmd += " --genomeFastaFiles " + patch + " ";
        if (only_fusion) cmd += " --outSAMfilter KeepOnlyAddedReferences ";
        else if (!capture) cmd += " --outSAMfilter KeepAllAddedReferences ";
    }
    if (!gtf.empty()) cmd += " --sjdbGTFfile " + gtf + " ";
    if (no_boost) cmd += std::string(" --alignSJstitchMismatchNmax 5 5 5 5 ") + " --scoreGapGCAG -8 ";
    else cmd += std::string(" --alignSJstitchMismatchNmax 5 -1 5 5 ") + " --scoreGapNoncan -6 ";
    if (reads.size() >= 3 && reads.compare(reads.size() - 3, 3, ".gz") == 0) cmd += " --readFilesCommand 'gunzip -c' ";
    if (!xtra.empty()) cmd += " " + xtra + " ";
    if (cmd.find("--limitBAMsortRAM ") == std::string::npos) cmd += " --limitBAMsortRAM " + std::to_string(ram) + " ";

    Pipeline p;
    const std::string log_name = "pipeliner." + std::to_string(getpid()) + ".cmds";
    p.log = std::fopen(log_name.c_str(), "w");
    if (!p.log) die("Error, cannot write to %s", log_name.c_str());
    const std::string bam = out_prefix + ".sortedByCoord.out.bam";
    p.step(cmd, "star_align.ok", [&] { return run_shell(cmd) == 0; });
    p.step("mv Aligned.sortedByCoord.out.bam " + bam, bam + ".ok",
           [&] { return std::rename("Aligned.sortedByCoord.out.bam", bam.c_str()) == 0; });
    p.step("samtools index " + bam, bam + ".bai.ok", [&] { index_bam(bam, int(cpu)); return true; });
    std::fclose(p.log);
    return 0;
}

int cmd_fi_dedup(int argc, char** argv) {
    std::string in, out;
    bool remove = false, help = false;
    long threads = 1;
    Options opt;
    opt.flag("h|help", &help);
    opt.integer("threads|@", &threads);
    opt.str("input-bam|i", &in);
    opt.str("output-bam|o", &out);
    opt.flag("remove-dups|r", &remove);
    if (!opt.parse(argc, argv) || help || in.empty() || out.empty()) {
        std::fputs("usage: fsf fi-dedup -i <coordinate-sorted.bam> -o <out.bam> [--remove-dups] [--threads N]\n", stderr);
        return help ? 0 : 2;
    }
    samFile* fin = sam_open(in.c_str(), "r");
    if (!fin) die("cannot open %s", in.c_str());
    sam_hdr_t* hdr = sam_hdr_read(fin);
    if (!hdr) die("cannot read the header of %s", in.c_str());
    {
        kstring_t so = KS_INITIALIZE;
        const bool sorted = sam_hdr_find_tag_hd(hdr, "SO", &so) == 0 && std::strcmp(so.s, "coordinate") == 0;
        ks_free(&so);
        if (!sorted) die("Error, file: %s must be coordinate sorted", in.c_str());
    }
    samFile* fout = sam_open(out.c_str(), "wb");
    if (!fout) die("cannot write %s", out.c_str());
    if (sam_hdr_write(fout, hdr) != 0) die("cannot write the header of %s", out.c_str());
    // One pool for both files: BGZF blocks are decompressed and compressed on it, in order, so
    // the output is the same bytes as with one thread.
    htsThreadPool pool = {nullptr, 0};
    if (threads > 1) {
        pool.pool = hts_tpool_init(int(threads));
        if (!pool.pool) die("cannot start %ld threads", threads);
        hts_set_opt(fin, HTS_OPT_THREAD_POOL, &pool);
        hts_set_opt(fout, HTS_OPT_THREAD_POOL, &pool);
    }

    bam1_t* b = bam_init1();
    int32_t prev_tid = -2;
    int64_t prev_start = -1;
    ankerl::unordered_dense::map<std::string, int64_t> queued;   // read name -> the start it is expected at
    ankerl::unordered_dense::set<int64_t> mate_starts;           // mate starts seen at this start
    long n_in = 0, n_dup = 0;
    int r;
    while ((r = sam_read1(fin, hdr, b)) >= 0) {
        if (b->core.tid < 0) continue;   // unplaced: fetch() doesn't return them
        n_in++;
        const int64_t start = b->core.pos;
        if (b->core.tid != prev_tid) { mate_starts.clear(); queued.clear(); }
        else if (start != prev_start) mate_starts.clear();
        const int64_t mate_start = b->core.mpos;
        bool dup = false;
        const std::string name(bam_get_qname(b));
        auto q = queued.find(name);
        if (q != queued.end() && q->second == start) {
            dup = true;
            queued.erase(q);
        } else if (mate_start > start && mate_starts.count(mate_start)) {
            queued[name] = mate_start;
            dup = true;
        } else {
            mate_starts.insert(mate_start);
        }
        if (dup) { b->core.flag |= BAM_FDUP; n_dup++; }
        if (!dup || !remove)
            if (sam_write1(fout, hdr, b) < 0) die("cannot write %s", out.c_str());
        prev_tid = b->core.tid;
        prev_start = start;
    }
    if (r < -1) die("error reading %s", in.c_str());
    bam_destroy1(b);
    if (sam_close(fout) != 0) die("cannot finish %s", out.c_str());
    sam_hdr_destroy(hdr);
    sam_close(fin);
    if (pool.pool) hts_tpool_destroy(pool.pool);
    note("%ld placed records, %ld duplicates %s", n_in, n_dup, remove ? "removed" : "marked");
    return 0;
}

}  // namespace fsf
