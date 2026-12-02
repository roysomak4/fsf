// fsf inspect: drop-in for the FusionInspector 2.10.0 driver (as shipped in STAR-Fusion v1.15.1) in
// the two configurations STAR-Fusion uses: --FusionInspector inspect (the fusion evidence reads
// aligned to the fusion contigs only, --fusion_contigs_only) and --FusionInspector validate (all
// reads aligned to the genome with the contigs added, then FFPM), with or without the report
// (--vis). It runs the same
// pipeline, with the same output files and the same Pipeliner checkpoints in <out>/chckpts_dir, so
// a stopped run resumes where it stopped. Each step is the fsf command that replaces its script
// (Phase 5 steps 1-5), run as its own process; STAR is still STAR.
//
// Not supported (fsf stops with a message): --samples_file, --include_Trinity,
// --write_intermediate_results, --incl_microH_expr_brkpt_plots, --extract_fusion_reads_file,
// --FI_contigs_gtf/--FI_contigs_fa, --predict_cosmic_like (an R model; STAR-Fusion never asks for
// it). --annotate and --no_annot_filter have no effect, as in FusionInspector (annotation always
// runs).
#include <cctype>
#include <cerrno>
#include <chrono>
#include <optional>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fcntl.h>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

#include "cli/commands.hpp"
#include "core/common.hpp"
#include "core/log.hpp"
#include "core/progress.hpp"
#include "core/mapped_file.hpp"

extern char** environ;

namespace fsf {

extern const char kFiTracksJson[];
extern const unsigned long kFiTracksJson_size;

namespace {

bool exists(const std::string& p) { struct stat st; return ::stat(p.c_str(), &st) == 0; }

std::string abspath(const std::string& p) {
    std::string out;
    if (!p.empty() && p[0] == '/') out = p;
    else {
        char buf[PATH_MAX];
        if (!::getcwd(buf, sizeof buf)) die("cannot get the working directory: %s", std::strerror(errno));
        out = std::string(buf) + "/" + p;
    }
    // os.path.abspath also normalizes: drop "." parts, resolve "..", collapse slashes.
    std::vector<std::string> parts;
    size_t s = 0;
    while (s <= out.size()) {
        size_t e = out.find('/', s);
        if (e == std::string::npos) e = out.size();
        const std::string part = out.substr(s, e - s);
        if (part == "..") { if (!parts.empty()) parts.pop_back(); }
        else if (!part.empty() && part != ".") parts.push_back(part);
        s = e + 1;
    }
    std::string r;
    for (const std::string& part : parts) r += "/" + part;
    return r.empty() ? "/" : r;
}

void mkdirs(const std::string& path) {
    for (size_t i = 1; i <= path.size(); i++)
        if (i == path.size() || path[i] == '/') {
            const std::string sub = path.substr(0, i);
            if (::mkdir(sub.c_str(), 0777) != 0 && errno != EEXIST) die("cannot create %s: %s", sub.c_str(), std::strerror(errno));
        }
}

// Shell quoting, only where needed (FusionInspector doesn't quote; fsf quotes unusual paths).
std::string q(const std::string& s) {
    bool plain = !s.empty();
    for (char c : s)
        if (!(std::isalnum(static_cast<unsigned char>(c)) || std::strchr("/._-+,:=@%^", c))) plain = false;
    if (plain) return s;
    std::string o = "'";
    for (char c : s) { if (c == '\'') o += "'\\''"; else o += c; }
    return o + "'";
}

std::string self_exe() {
    char buf[PATH_MAX];
    const ssize_t n = ::readlink("/proc/self/exe", buf, sizeof buf - 1);
    if (n <= 0) die("cannot find the fsf executable (/proc/self/exe): %s", std::strerror(errno));
    std::string exe(buf, size_t(n));
    // Replaced on disk while running (an upgrade): the kernel appends " (deleted)".
    if (exe.size() > 10 && exe.compare(exe.size() - 10, 10, " (deleted)") == 0) exe.resize(exe.size() - 10);
    return exe;
}

// PyLib/Pipeliner.py: each command runs unless its checkpoint exists; the checkpoint is created
// when it succeeds. Commands and times go to FusionInspector.log and cmds.txt; their output to
// fsf.log. Commands come in groups (contigs, STAR, ...), one step line each when fsf inspect runs
// on its own; under fsf run the caller's "FusionInspector" line covers them all.
class Pipeliner {
public:
    Pipeliner(std::string dir, FILE* log) : dir_(std::move(dir)), log_(log) {}
    void group(std::string name) { groups_.push_back(std::move(name)); }
    void add(std::string cmd, std::string checkpoint, bool ignore_error = false) {
        cmds_.push_back({std::move(cmd), std::move(checkpoint), ignore_error, groups_.empty() ? 0 : groups_.size() - 1});
    }
    const std::vector<std::string>& groups() const { return groups_; }
    void run(Progress* progress) {
        size_t current = size_t(-1);
        bool ran = false;
        auto finish = [&] {
            if (!progress || current == size_t(-1)) return;
            if (ran) progress->done(current);
            else progress->skip(current);
        };
        for (const Cmd& c : cmds_) {
            if (c.group != current) {
                finish();
                current = c.group;
                ran = false;
                if (progress) progress->start(current);
                if (current < groups_.size()) note("== FusionInspector: %s ==", groups_[current].c_str());
            }
            const std::string ck = dir_ + "/" + c.checkpoint;
            if (exists(ck)) { say("CMD: " + c.cmd + " already processed. Skipping."); continue; }
            ran = true;
            say("Running: " + c.cmd);
            const time_t t0 = std::time(nullptr);
            const int rc = run_logged("/bin/bash", c.cmd);
            if (rc != 0) {
                say("Error, command: [ " + c.cmd + " ] failed, exit val: " + std::to_string(rc));
                if (!c.ignore_error) die_child("FusionInspector step " + c.checkpoint, rc);
                continue;
            }
            char mins[32];
            std::snprintf(mins, sizeof mins, "%.2f", double(std::time(nullptr) - t0) / 60);
            say(std::string("Execution Time = ") + mins + " minutes. CMD: " + c.cmd);
            const int fd = ::open(ck.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0644);
            if (fd < 0) die("cannot create checkpoint %s: %s", ck.c_str(), std::strerror(errno));
            ::close(fd);
        }
        finish();
        cmds_.clear();
    }
    void say(const std::string& msg) {
        if (log_) { std::fprintf(log_, "%s\n", msg.c_str()); std::fflush(log_); }
    }

private:
    struct Cmd { std::string cmd, checkpoint; bool ignore_error; size_t group; };
    std::string dir_;
    FILE* log_;
    std::vector<Cmd> cmds_;
    std::vector<std::string> groups_;
};

// contains_fusions(): a line that isn't a comment and has "--" in some file of the list.
bool contains_fusions(const std::string& files) {
    size_t s = 0;
    while (s <= files.size()) {
        size_t e = files.find(',', s);
        if (e == std::string::npos) e = files.size();
        const std::string f = files.substr(s, e - s);
        if (f.size() >= 3 && f.compare(f.size() - 3, 3, ".gz") == 0) die("fsf inspect: gzipped fusion lists are not supported (%s)", f.c_str());
        MappedFile m = MappedFile::open_or_die(f.c_str());
        const char* p = m.begin();
        while (p < m.end()) {
            const sv line = next_line(p, m.end());
            if (!line.empty() && line[0] != '#' && line.find("--") != sv::npos) return true;
        }
        s = e + 1;
    }
    return false;
}

struct Args {
    std::string fusions, left_fq, right_fq, genome_lib_dir, out_dir = "FI", out_prefix = "finspector";
    long min_junction_reads = 0, min_sum_frags = 1, min_novel_junction_support = 3, min_spanning_frags_only = 5;
    long require_ldas = 1, max_promiscuity = 10, min_pct_dom_promiscuity = 50, min_per_id = 96, max_mate_dist = 100000;
    long cpu = 4, shrink_intron_max_length = 1000;
    bool only_fusion_reads = false, vis = false, cleanup = false, examine_coding_effect = false, fusion_contigs_only = false;
    bool no_remove_dups = false, no_ffpm = false, no_splice_score_boost = false, no_shrink_introns = false, skip_em = false;
    bool no_homology_filter = false, max_sensitivity = false, extreme_sensitivity = false, capture_genome_alignments = false;
    std::string aligner_path, star_xtra_params;
};

const char* const kInspectOptions[] = {
    "--fusions", "--left-fq", "--right-fq", "--genome-lib-dir", "--output-dir", "--out-prefix", "--min-junction-reads",
    "--min-sum-frags", "--min-novel-junction-support", "--min-spanning-frags-only", "--require-ldas", "--max-promiscuity",
    "--min-pct-dom-promiscuity", "--min-per-id", "--max-mate-dist", "--only-fusion-reads", "--vis", "--cleanup", "--cpu",
    "--annotate", "--no-annot-filter", "--predict-cosmic-like", "--examine-coding-effect", "--aligner-path",
    "--fusion-contigs-only", "--no-remove-dups", "--no-ffpm", "--no-splice-score-boost", "--no-shrink-introns",
    "--shrink-intron-max-length", "--skip-em", "--star-xtra-params", "--no-homology-filter", "--max-sensitivity",
    "--extreme-sensitivity", "--samples-file", "--include-trinity", "--write-intermediate-results",
    "--incl-microh-expr-brkpt-plots", "--extract-fusion-reads-file", "--fi-contigs-gtf", "--fi-contigs-fa",
    "--capture-genome-alignments"};

const char* const kInspectHelp =
    "usage: fsf inspect --fusions <list> --left-fq <fq> [--right-fq <fq>] --genome-lib-dir <dir>\n"
    "                   [--fusion-contigs-only] [-O <output dir>] [--cpu <n>] [--vis] [options]\n"
    "\n"
    "FusionInspector (v2.10.0), as fsf run --fusion-inspector runs it. With --fusion-contigs-only (inspect)\n"
    "the reads are aligned to the fusion contigs only; without it (validate) all reads are aligned to the\n"
    "genome with the contigs added, and FFPM is computed.\n"
    "stdout shows one line per group of steps; commands go to <output dir>/cmds.txt, details to fsf.log.\n"
    "\n"
    "  --fusions <file[,file]>   fusions (geneA--geneB in the first column)\n"
    "  -O, --output-dir <dir>    default: FI     --out-prefix <name>  default: finspector\n"
    "  --vis                     build the HTML report     --examine-coding-effect   coding effect of each fusion\n"
    "  --only-fusion-reads  --capture-genome-alignments  --annotate  --no-ffpm  --cleanup  --no-remove-dups\n"
    "  --skip-em  --no-homology-filter\n"
    "  --min-junction-reads <n> (0)  --min-sum-frags <n> (1)  --min-novel-junction-support <n> (3)\n"
    "  --min-spanning-frags-only <n> (5)  --require-ldas <0|1> (1)  --max-promiscuity <n> (10)\n"
    "  --min-pct-dom-promiscuity <n> (50)  --min-per-id <n> (96)  --max-mate-dist <n> (100000)\n"
    "  --no-shrink-introns  --shrink-intron-max-length <n> (1000)  --no-splice-score-boost\n"
    "  --aligner-path <STAR>  --star-xtra-params '<options>'  --max-sensitivity  --extreme-sensitivity\n"
    "  --version, -h/--help\n";

// argparse, for the options FusionInspector defines: "--opt value" or "--opt=value".
Args parse_args(int argc, char** argv) {
    Args a;
    auto unsupported = [&](const std::string& o) {
        die("%s is not supported: fsf inspect runs FusionInspector as STAR-Fusion uses it", o.c_str());
    };
    for (int i = 1; i < argc; i++) {
        std::string o = argv[i], v;
        bool has_v = false;
        if (o.rfind("--", 0) == 0) {
            const size_t eq = o.find('=');
            if (eq != std::string::npos) { v = o.substr(eq + 1); o.resize(eq); has_v = true; }
        }
        auto val = [&]() -> std::string {
            if (has_v) return v;
            if (i + 1 >= argc) die("option %s needs a value", o.c_str());
            return argv[++i];
        };
        auto num = [&]() -> long {
            const std::string s = val();
            char* e = nullptr;
            const long n = std::strtol(s.c_str(), &e, 10);
            if (s.empty() || *e) die("option %s needs a whole number, not '%s'", o.c_str(), s.c_str());
            return n;
        };
        if (o == "-h" || o == "--help") { std::fputs(kInspectHelp, stdout); std::exit(0); }
        else if (o == "--fusions") a.fusions = val();
        else if (o == "--left-fq") a.left_fq = val();
        else if (o == "--right-fq") a.right_fq = val();
        else if (o == "--genome-lib-dir") a.genome_lib_dir = val();
        else if (o == "-O" || o == "--output-dir") a.out_dir = val();
        else if (o == "--out-prefix") a.out_prefix = val();
        else if (o == "--min-junction-reads") a.min_junction_reads = num();
        else if (o == "--min-sum-frags") a.min_sum_frags = num();
        else if (o == "--min-novel-junction-support") a.min_novel_junction_support = num();
        else if (o == "--min-spanning-frags-only") a.min_spanning_frags_only = num();
        else if (o == "--require-ldas") a.require_ldas = num();
        else if (o == "--max-promiscuity") a.max_promiscuity = num();
        else if (o == "--min-pct-dom-promiscuity") a.min_pct_dom_promiscuity = num();
        else if (o == "--min-per-id") a.min_per_id = num();
        else if (o == "--max-mate-dist") a.max_mate_dist = num();
        else if (o == "--only-fusion-reads") a.only_fusion_reads = true;
        else if (o == "--vis") a.vis = true;
        else if (o == "--cleanup") a.cleanup = true;
        else if (o == "--cpu") a.cpu = num();
        else if (o == "--annotate" || o == "--no-annot-filter") {}
        else if (o == "--capture-genome-alignments") a.capture_genome_alignments = true;
        else if (o == "--examine-coding-effect") a.examine_coding_effect = true;
        else if (o == "--aligner-path") a.aligner_path = val();
        else if (o == "--fusion-contigs-only") a.fusion_contigs_only = true;
        else if (o == "--no-remove-dups") a.no_remove_dups = true;
        else if (o == "--no-ffpm") a.no_ffpm = true;
        else if (o == "--no-splice-score-boost") a.no_splice_score_boost = true;
        else if (o == "--no-shrink-introns") a.no_shrink_introns = true;
        else if (o == "--shrink-intron-max-length") a.shrink_intron_max_length = num();
        else if (o == "--skip-em") a.skip_em = true;
        else if (o == "--star-xtra-params") a.star_xtra_params = val();
        else if (o == "--no-homology-filter") a.no_homology_filter = true;
        else if (o == "--max-sensitivity") a.max_sensitivity = true;
        else if (o == "--extreme-sensitivity") a.extreme_sensitivity = true;
        else if (o == "--samples-file" || o == "--include-trinity" || o == "--write-intermediate-results" ||
                 o == "--incl-microh-expr-brkpt-plots" || o == "--extract-fusion-reads-file" || o == "--fi-contigs-gtf" ||
                 o == "--fi-contigs-fa" || o == "--predict-cosmic-like")
            unsupported(o);
        else {
            // An old FusionInspector spelling (--genome_lib_dir, --CPU): name the new one.
            auto loose = [](const std::string& n) {
                std::string k;
                for (char ch : n)
                    if (ch != '-' && ch != '_') k += char(std::tolower(static_cast<unsigned char>(ch)));
                return k;
            };
            for (const char* n : kInspectOptions)
                if (loose(n) == loose(o)) die("unknown option %s (use %s)", o.c_str(), n);
            die("unknown option %s (see fsf inspect --help)", argv[i]);
        }
    }
    if (a.fusions.empty()) die("--fusions is required (see fsf inspect --help)");
    return a;
}

}  // namespace

int cmd_inspect(int argc, char** argv) {
    for (int i = 1; i < argc; i++)
        if (std::strcmp(argv[i], "--version") == 0) {
            std::puts("fsf inspect (FusionInspector 2.10.0)");
            return 0;
        }
    Args a = parse_args(argc, argv);
    if (!contains_fusions(a.fusions)) {
        warn("FusionInspector: no fusions listed in %s; nothing to inspect", a.fusions.c_str());
        return 0;
    }
    if (a.left_fq.empty()) die("--left-fq is required");
    if (a.extreme_sensitivity) {
        note("--extreme-sensitivity: same as --max-sensitivity --fusion-contigs-only --max-mate-dist 10000000");
        a.max_sensitivity = true;
        a.fusion_contigs_only = true;
        a.max_mate_dist = 10000000;
    }
    if (a.max_sensitivity) {
        note("--max-sensitivity: --min-sum-frags 1 --min-spanning-frags-only 1 --min-novel-junction-support 1 "
             "--require-ldas 0 --no-homology-filter --no-annot-filter --min-per-id 1 --no-remove-dups --skip-em");
        a.min_sum_frags = 1;
        a.min_spanning_frags_only = 1;
        a.min_novel_junction_support = 1;
        a.require_ldas = 0;
        a.no_homology_filter = true;
        a.min_per_id = 1;
        a.no_remove_dups = true;
        a.skip_em = true;
    }
    if (a.fusion_contigs_only) a.no_ffpm = true;
    if (a.genome_lib_dir.empty()) {
        if (const char* e = std::getenv("CTAT_GENOME_LIB")) a.genome_lib_dir = e;
        else die("--genome-lib-dir is required (or set CTAT_GENOME_LIB)");
    }
    const std::string lib = abspath(a.genome_lib_dir);
    const std::string gtf = lib + "/ref_annot.gtf", genome_fa = lib + "/ref_genome.fa";
    const std::string out = abspath(a.out_dir);
    const std::string workdir = out + "/fi_workdir", igv = out + "/IGV_inputs", ckdir = out + "/chckpts_dir";
    mkdirs(workdir);
    mkdirs(igv);
    mkdirs(ckdir);
    // On its own (not under fsf run): this command owns the log and the step lines.
    const bool own = !log_is_open();
    const auto t_start = std::chrono::steady_clock::now();
    if (own) {
        std::vector<std::string> args = {"inspect"};
        for (int i = 1; i < argc; i++) args.push_back(argv[i]);
        log_open(out, "fsf " + shell_join(args));
        std::printf("fsf inspect (FusionInspector 2.10.0)  %s  %ld CPUs\n", a.fusions.c_str(), a.cpu);
        std::fflush(stdout);
    }

    // Empty fusion files are dropped from the existence check (the contig builder still gets the list).
    std::vector<std::string> fusion_files;
    {
        size_t s = 0;
        while (s <= a.fusions.size()) {
            size_t e = a.fusions.find(',', s);
            if (e == std::string::npos) e = a.fusions.size();
            const std::string f = a.fusions.substr(s, e - s);
            struct stat st;
            if (::stat(f.c_str(), &st) == 0 && st.st_size == 0) warn("FusionInspector: no fusions in %s", f.c_str());
            else fusion_files.push_back(f);
            s = e + 1;
        }
        if (fusion_files.empty()) {
            warn("FusionInspector: all fusion files (%s) are empty; nothing to inspect", a.fusions.c_str());
            return 0;
        }
    }
    auto abs_list = [&](const std::string& list) {
        std::string r;
        size_t s = 0;
        while (s <= list.size()) {
            size_t e = list.find(',', s);
            if (e == std::string::npos) e = list.size();
            const std::string f = list.substr(s, e - s);
            if (!exists(f)) die("cannot find %s", f.c_str());
            r += (r.empty() ? "" : ",") + abspath(f);
            s = e + 1;
        }
        return r;
    };
    const std::string left = abs_list(a.left_fq), right = a.right_fq.empty() ? "" : abs_list(a.right_fq);
    {
        bool missing = false;
        std::vector<std::string> need{gtf, genome_fa};
        need.insert(need.end(), fusion_files.begin(), fusion_files.end());
        for (const std::string& f : need)
            if (!exists(f)) { note("cannot find %s", f.c_str()); missing = true; }
        if (missing) {
            std::string all;
            for (const std::string& f : need)
                if (!exists(f)) all += "\n    " + f;
            die("missing files:%s", all.c_str());
        }
    }

    FILE* log = std::fopen("FusionInspector.log", "w");
    Pipeliner p(ckdir, log);
    const std::string fsf = q(self_exe());
    const std::string P = a.out_prefix;
    const std::string cpu = std::to_string(a.cpu);

    // ---- contigs, gene tracks, STAR
    const std::string contig_fa = igv + "/" + P + ".fa", contig_gtf = igv + "/" + P + ".gtf";
    p.group("contigs");
    {
        std::string c = fsf + " fi-contigs --fusions " + q(a.fusions) + " --gtf " + q(gtf) + " --genome-fa " + q(genome_fa) +
                        " --out-prefix " + q(igv + "/" + P);
        if (!a.no_shrink_introns) c += " --shrink-introns --max-intron-length " + std::to_string(a.shrink_intron_max_length) + " ";
        p.add(c, "fusion_contigs.ok");
    }
    const std::string wd_fa = workdir + "/" + P + ".fa", wd_gtf = workdir + "/" + P + ".gtf";
    p.add("cp " + q(contig_fa) + " " + q(wd_fa), "cp_contigs_file_workdir");
    p.add("cp " + q(contig_gtf) + " " + q(wd_gtf), "cp_gtf_file_workdir.ok");
    p.add(fsf + " fi-cytoband " + q(contig_fa) + " " + q(contig_gtf) + " > " + q(igv + "/cytoBand.txt"), "cytoband.ok");
    const std::string bed = igv + "/" + P + ".bed";
    p.add(fsf + " fi-gene-bed " + q(contig_gtf) + " > " + q(bed), "merged_contig_gtf_to_bed.ok");
    // sort_and_index_bed(): sort, bgzip and tabix are one fsf command; the three checkpoints follow it.
    const std::string bed_base = P + ".bed";
    p.add(fsf + " fi-bed-tabix " + q(bed), bed_base + ".bedsort.ok");
    p.add("true", bed_base + ".bgzip.ok");
    p.add("true", bed_base + ".tabix.ok");
    // samtools faidx: fi-contigs has written the .fai already (byte-identical to samtools faidx).
    p.add("test -s " + q(contig_fa + ".fai"), "merged_contig_fai.ok");
    p.group(a.fusion_contigs_only ? "STAR on contigs" : "STAR on genome");
    {
        // Validate mode: the library's STAR index with the contigs added at mapping time
        // (run_FI_STAR.pl --patch), keeping the alignments to the contigs.
        std::string c = fsf + " fi-star --genome " + q(a.fusion_contigs_only ? wd_fa : genome_fa);
        if (!a.fusion_contigs_only) c += " --patch " + q(wd_fa);
        c += " --max-mate-dist " + std::to_string(a.max_mate_dist) + " -G " + q(wd_gtf) + " --cpu " + cpu + " --out-prefix " +
             q(P + ".star") + " --out-dir " + q(workdir);
        if (!a.fusion_contigs_only) {
            if (a.only_fusion_reads) c += " --only-fusion-reads ";
            else if (a.capture_genome_alignments) c += " --capture-genome-alignments ";
        }
        c += " --reads " + q(left + " " + right);
        if (!a.aligner_path.empty()) c += " --star-path " + q(a.aligner_path);
        if (a.no_splice_score_boost) c += " --no-splice-score-boost ";
        if (!a.star_xtra_params.empty()) c += " --star-xtra-params " + q(a.star_xtra_params) + " ";
        p.add(c, "run_STAR.ok");
    }
    std::string bam = workdir + "/" + P + ".star.sortedByCoord.out.bam";
    if (!a.no_remove_dups) {
        const std::string dedup = workdir + "/" + P + ".star.cSorted.dupsMarked.bam";
        p.add(fsf + " fi-dedup -i " + q(bam) + " -o " + q(dedup) + " --remove-dups --threads " + cpu, "mark_dup_reads.ok");
        p.add(fsf + " fi-index-bam --threads " + cpu + " " + q(dedup), "mark_dups_reads.index.ok");
        bam = dedup;
    }

    // ---- junction and spanning reads, fusion calling
    p.group("fusion calling");
    const std::string sens = a.max_sensitivity ? " --no-seq-sim-filter --ignore-num-hits" : "";
    p.add(fsf + " fi-junction-reads --gtf-file " + q(wd_gtf) + " --min-align-per-id " + std::to_string(a.min_per_id) + " --bam " + q(bam) +
              sens + " --genome-lib-dir " + q(a.genome_lib_dir) + " --threads " + cpu + " > " + q(bam + ".fusion_junc_reads.sam"),
          "get_fusion_JUNCTION_reads_from_bam.ok");
    p.add(fsf + " fi-spanning-reads --gtf-file " + q(wd_gtf) + " --min-align-per-id " + std::to_string(a.min_per_id) + " --bam " + q(bam) +
              " --junction-info " + q(bam + ".fusion_junction_info") + " --genome-lib-dir " + q(a.genome_lib_dir) + sens +
              " --threads " + cpu + " > " +
              q(bam + ".fusion_span_reads.sam"),
          "get_fusion_SPANNING_reads_from_bam.ok");
    const std::string summary = workdir + "/" + P + ".fusion_preds.coalesced.summary";
    p.add(fsf + " fi-coalesce " + q(bam + ".fusion_junction_info") + " " + q(bam + ".fusion_spanning_info") + " 1 > " + q(summary),
          "coalesce_junc_n_span.ok");
    std::string to_filter = summary;
    if (!a.skip_em) {
        p.add(fsf + " fi-em " + q(summary) + " > " + q(summary + ".EMadj"), "init_EM_adj_counts.ok");
        to_filter = summary + ".EMadj";
    }
    const std::string thresh = to_filter + ".min_frag_thresh";
    p.add(fsf + " fi-frag-filter --min-junction-reads " + std::to_string(a.min_junction_reads) + " --min-sum-frags " +
              std::to_string(a.min_sum_frags) + " --min-novel-junction-support " + std::to_string(a.min_novel_junction_support) +
              " --min-spanning-frags-only " + std::to_string(a.min_spanning_frags_only) + " --fusion-preds " + q(to_filter) +
              " --require-ldas " + std::to_string(a.require_ldas) + " > " + q(thresh),
          "filter_by_frag_threshs.ok");

    // ---- read BAMs and tracks for the report
    if (a.vis) {
        const std::string jaccs = summary + ".fusion_junction_read_accs", saccs = summary + ".fusion_spanning_read_accs";
        const std::string jbam = igv + "/" + P + ".junction_reads.bam", sbam = igv + "/" + P + ".spanning_reads.bam";
        p.add(fsf + " column-extractions " + q(summary) + " LeftGene,RightGene,JunctionReads > " + q(jaccs), "prep_igv_extract_junc_reads.ok");
        p.add("set -eo pipefail; " + fsf + " fi-retrieve-reads junction " + q(jaccs) + " " + q(bam + ".fusion_junc_reads.sam") + " | " + fsf +
                  " fi-sam-to-bam --fasta " + q(contig_fa) + " -i - -o " + q(jbam),
              "prep_igv_junc_reads_bam.ok");
        p.add(fsf + " fi-index-bam --threads " + cpu + " " + q(jbam), "samtools_idx_junc_reads_bam.ok");
        p.add(fsf + " column-extractions " + q(summary) + " LeftGene,RightGene,SpanningFrags > " + q(saccs), "span_reads_acc.ok");
        p.add(fsf + " fi-sam-to-bam --fasta " + q(contig_fa) + " -i /dev/null -o " + q(sbam), "init_spanning_reads_bam.ok");
        p.add(fsf + " fi-retrieve-reads spanning " + q(saccs) + " " + q(bam + ".fusion_span_reads.sam") + " | " + fsf +
                  " fi-sam-to-bam --fasta " + q(contig_fa) + " -i - -o " + q(sbam) + " || : ",
              "prep_spanning_reads.ok");
        p.add(fsf + " fi-index-bam --threads " + cpu + " " + q(sbam), "samtools_index_span_reads_bam.ok");
        const std::string consol = igv + "/" + P + ".consolidated.bam";
        p.add("cp " + q(bam) + " " + q(consol), "cp_consol_bam.ok");
        p.add(fsf + " fi-index-bam --threads " + cpu + " " + q(consol), "index_consol_bam.ok");
        const std::string pfam_gff3 = workdir + "/" + P + ".igv.Pfam.gff3", ss_gff3 = workdir + "/" + P + ".igv.seqsimilar.gff3";
        p.add(fsf + " fi-pfam --finspector-gtf " + q(contig_gtf) + " --genome-lib-dir " + q(a.genome_lib_dir) + " > " + q(pfam_gff3),
              "prep_igv_pfam_gff3.ok");
        p.add(fsf + " fi-gff3-to-bed " + q(pfam_gff3) + " > " + q(igv + "/" + P + ".igv.Pfam.bed"), "prep_igv_pfam_bed.ok");
        p.add(fsf + " fi-seqsimilar --finspector-gtf " + q(contig_gtf) + " --genome-lib-dir " + q(a.genome_lib_dir) + " > " + q(ss_gff3),
              "prep_igv_seqsim_gff3.ok");
        p.add(fsf + " fi-gff3-to-bed " + q(ss_gff3) + " > " + q(igv + "/" + P + ".igv.seqsimilar.bed"), "prep_igv_seqsim_bed.ok");
    }

    // ---- splice info, filters, EM, microhomology, annotation, coding effect
    std::string fusions = thresh + ".wSpliceInfo";
    p.add(fsf + " fi-splice-info " + q(thresh) + " " + q(contig_fa) + " > " + q(fusions), "add_splice_info.ok");
    if (!a.no_homology_filter) {
        p.add(fsf + " fi-filter --fusion-preds " + q(fusions) + " --out-prefix " + q(workdir + "/" + P) + " --genome-lib-dir " +
                  q(a.genome_lib_dir) + " --max-promiscuity " + std::to_string(a.max_promiscuity) + " --min-pct-dom-promiscuity " +
                  std::to_string(a.min_pct_dom_promiscuity),
              "blast_filter.ok");
        fusions = workdir + "/" + P + ".post_blast_and_promiscuity_filter";
    }
    if (!a.skip_em) {
        p.add(fsf + " fi-em " + q(fusions) + " > " + q(fusions + ".EMadj"), "EM_adj_counts.ok");
        fusions += ".EMadj";
    }
    if (!left.empty() && !a.no_ffpm) {
        // FFPM over the left FASTQ's fragments; STAR's log (same reads) saves counting them again.
        p.add(fsf + " fi-ffpm --star-log " + q(workdir + "/Log.final.out") + " " + q(left) + " " + q(fusions) + " > " +
                  q(fusions + ".FFPM"),
              "add_FFPM.ok");
        fusions += ".FFPM";
    }
    const std::string microh = workdir + "/microH.dat";
    p.add(fsf + " fi-microh --fasta " + q(contig_fa) + " --gtf " + q(contig_gtf) + " > " + q(microh), "microH.dat.ok");
    p.add(fsf + " fi-microh-dist " + q(microh) + " " + q(fusions) + " > " + q(fusions + ".wMicroH"), "append_microH_info.ok");
    fusions += ".wMicroH";
    p.add(fsf + " annotate --annotate " + q(fusions) + " --genome-lib-dir " + q(lib) + " > " + q(fusions + ".annotated"), "fusion_annotator.ok");
    fusions += ".annotated";
    if (a.examine_coding_effect) {
        p.add(fsf + " coding-effect --fusions " + q(fusions) + " --genome-lib-dir " + q(lib) + " > " + q(fusions + ".coding_effect"),
              "fusion_coding_region_effect.ok");
        fusions += ".coding_effect";
    }
    const std::string final_tsv = out + "/" + P + ".FusionInspector.fusions.tsv";
    const std::string abridged = out + "/" + P + ".FusionInspector.fusions.abridged.tsv";
    p.add("cp " + q(fusions) + " " + q(final_tsv), "cp_final.ok");
    p.add(fsf + " column-exclusions " + q(final_tsv) + " JunctionReads,SpanningFrags,CounterFusionLeftReads,CounterFusionRightReads > " +
              q(abridged),
          "final.abridged.ok");

    // ---- report
    if (a.vis) {
        p.group("report");
        const std::string json = igv + "/" + P + ".fusion_inspector_web.json";
        p.add(fsf + " fi-report-json --fusion-inspector-directory " + q(out) + " --json-outfile " + q(json) + " --roi-outfile " +
                  q(igv + "/" + P + ".ROI.bed") + " --file-prefix " + q(P),
              "create_fi_igvjs.ok");
        // cp util/fusion_html_meta/tracks.json (embedded), with the prefix substituted when it isn't "finspector".
        p.add(fsf + " _fi-tracks-json " + q(P) + " > " + q(igv + "/tracks.json"), "cp_tracks_json.ok");
        p.add("cd " + q(igv) + " && " + fsf + " fi-html " + q(json) + " " + q(contig_fa) + " --type fusion --track-config " +
                  q(igv + "/tracks.json") + "  --output " + q(out + "/" + P + ".fusion_inspector_web.html"),
              "fusion_reports_html.ok");
    }
    if (a.cleanup) p.add("/bin/rm -rf " + q(workdir), "final_cleanup.ok");
    {
        std::optional<Progress> progress;
        if (own) progress.emplace(p.groups());
        p.run(progress ? &*progress : nullptr);
    }
    if (log) std::fclose(log);
    if (own) {
        log_show_child_warnings();
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        std::printf("done in %s -> %s/%s.FusionInspector.fusions.abridged.tsv\n", format_duration(secs).c_str(), out.c_str(), P.c_str());
        std::printf("  commands: cmds.txt   log: fsf.log\n");
    }
    return 0;
}

// fsf _fi-tracks-json <prefix>: FusionInspector's util/fusion_html_meta/tracks.json on stdout, with
// "finspector" replaced by the prefix (the driver's `sed -i 's/finspector/<prefix>/g'`).
int cmd_fi_tracks_json(int argc, char** argv) {
    const std::string prefix = argc > 1 ? argv[1] : "finspector";
    std::string tracks(kFiTracksJson, kFiTracksJson_size);
    if (prefix != "finspector")
        for (size_t at = tracks.find("finspector"); at != std::string::npos; at = tracks.find("finspector", at + prefix.size()))
            tracks.replace(at, 10, prefix);
    if (std::fwrite(tracks.data(), 1, tracks.size(), stdout) != tracks.size()) die("cannot write tracks.json");
    return 0;
}

}  // namespace fsf
