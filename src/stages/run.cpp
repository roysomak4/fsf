// fsf run: replaces the STAR-Fusion v1.15.1 driver script, with the same options and outputs.
//
// It runs STAR (unless -J gives a Chimeric.out.junction), then every STAR-Fusion stage in this
// process: map, multimap, predict, filter, FFPM, splice info, FusionAnnotator, the annotation,
// RT-artifact and min-FFPM filters, the final and abridged tables, coding effect and the evidence
// reads. FusionInspector, when asked for (inspect or validate), runs as `fsf inspect` (the same
// command line, built-in); $FSF_FUSIONINSPECTOR (or --fusion-inspector-path) pointing at the
// original FusionInspector script runs that instead.
//
// Like the Perl driver's Pipeliner, each step leaves a checkpoint in _starF_checkpoints and is
// skipped when that checkpoint exists, so a failed run can be resumed. The intermediate files in
// star-fusion.preliminary/ are the Perl's, which lets every step be compared with a reference.
#include <cerrno>
#include <chrono>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <optional>
#include <regex>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "core/delim.hpp"
#include "core/file_util.hpp"
#include "core/gene_spans.hpp"
#include "core/junction.hpp"
#include "core/log.hpp"
#include "core/mapped_file.hpp"
#include "core/pair_table.hpp"
#include "core/progress.hpp"
#include "stages/post_filter.hpp"
#include "stages/records.hpp"
#include "version.hpp"

namespace fsf {
namespace {

const char* kVersion = "1.15.1";   // the STAR-Fusion release fsf follows (its Perl $VERSION says 1.15.0)

struct Opts {
    std::string left_fq, right_fq, samples_file, junctions, output_dir = "STAR-Fusion_outdir", tmpdir = "/tmp";
    std::string genome_lib_dir, out_tmp_dir, star_path, limit_bam_sort_ram = "40G", rg_line, fi_mode, misc_fi_opts;
    std::string fi_path, sample_name;
    long min_junction_reads = 1, min_sum_frags = 2, max_promiscuity = 10, min_spanning_frags_only = 5;
    double min_pct_dom_prom = 20, min_alt_pct_junction = 10.0, min_ffpm = 0.1;
    long min_pct_mm_nonspecific = 50, require_ldas = 1, min_novel_junction_support = 3, aggregate_novel_junction_dist = 5;
    long verbose_level = 2, cpu = 4, star_max_mate_dist = 100000, star_sjdb_overhang_min = 10;
    long star_pe_overlap_nbases_min = 12, star_chim_multimap_score_range = 3, star_chim_multimap_nmax = 20;
    long star_chim_nonchim_score_drop_min = 10;
    std::string star_pe_overlap_mmp = "0.1";   // declared =i in the Perl, so only an integer can replace it
    long star_chim_score_junction_non_gtag = -4;
    bool help = false, examine_coding_effect = false, no_filter = false, no_annotation_filter = false;
    bool no_rt_artifact_filter = false, no_single_fusion_per_breakpoint = false, version = false;
    bool star_shared_memory = false, star_load_and_exit = false, star_remove = false, star_sorted_by_coordinate = false;
    bool star_twopass = false, extract_fusion_reads = false, denovo = false, no_remove_dups = false, devel_star = false;
    bool show_full_usage = false, run_star_only = false, max_sensitivity = false, full_monty = false;
    bool skip_em = false, skip_ffpm = false;
    bool keep_intermediates = false;   // fsf only
};

std::string full_path(const std::string& p) {
    if (p.empty() || p[0] == '/') return p;
    char buf[PATH_MAX];
    if (!::getcwd(buf, sizeof buf)) die("cannot get the working directory: %s", std::strerror(errno));
    return std::string(buf) + "/" + p;
}

bool exists(const std::string& p) { struct stat st; return stat(p.c_str(), &st) == 0; }
bool nonempty(const std::string& p) { struct stat st; return stat(p.c_str(), &st) == 0 && st.st_size > 0; }
bool is_dir(const std::string& p) { struct stat st; return stat(p.c_str(), &st) == 0 && S_ISDIR(st.st_mode); }

void mkdir_p(const std::string& path) {
    for (size_t i = 1; i <= path.size(); i++)
        if (i == path.size() || path[i] == '/') {
            std::string d = path.substr(0, i);
            if (::mkdir(d.c_str(), 0755) != 0 && errno != EEXIST) die("cannot create %s: %s", d.c_str(), std::strerror(errno));
        }
}

// system($cmd) through /bin/sh: output to fsf.log, the command to cmds.txt.
int shell(const std::string& cmd) { return run_logged("/bin/sh", cmd); }

std::string capture(const std::string& cmd) {
    std::string out;
    FILE* p = ::popen(cmd.c_str(), "r");
    if (!p) return out;
    char buf[4096];
    size_t n;
    while ((n = std::fread(buf, 1, sizeof buf, p)) > 0) out.append(buf, n);
    ::pclose(p);
    return out;
}

// A subcommand of this binary, called in-process with argv-style arguments.
int call(int (*cmd)(int, char**), std::vector<std::string> args) {
    std::vector<char*> argv;
    for (std::string& a : args) argv.push_back(a.data());
    argv.push_back(nullptr);
    const auto t0 = std::chrono::steady_clock::now();
    const int rc = cmd(int(args.size()), argv.data());
    log_cmd("fsf " + shell_join(args), rc, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), "in-process");
    return rc;
}

class Steps {
public:
    explicit Steps(std::string dir) : dir_(std::move(dir)) {}
    // Runs f() unless the checkpoint exists; then creates the checkpoint. True if f() ran.
    template <class F> bool run(const std::string& checkpoint, F&& f) {
        const std::string path = checkpoint.find('/') == std::string::npos ? dir_ + "/" + checkpoint : checkpoint;
        if (exists(path)) { note("checkpoint %s exists, skipping", path.c_str()); return false; }
        f();
        int fd = ::open(path.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0644);
        if (fd < 0) die("cannot create checkpoint %s: %s", path.c_str(), std::strerror(errno));
        ::close(fd);
        return true;
    }

private:
    std::string dir_;
};

// With $FSF_MEMSTAT set, prints the process's current and peak resident memory after a step.
void memstat(const char* step) {
    static const bool on = std::getenv("FSF_MEMSTAT") != nullptr;
    if (!on) return;
    FILE* f = std::fopen("/proc/self/status", "r");
    if (!f) return;
    char line[256];
    long rss = 0, hwm = 0, anon = 0, file = 0;
    while (std::fgets(line, sizeof line, f)) {
        std::sscanf(line, "VmRSS: %ld", &rss);
        std::sscanf(line, "VmHWM: %ld", &hwm);
        std::sscanf(line, "RssAnon: %ld", &anon);
        std::sscanf(line, "RssFile: %ld", &file);
    }
    std::fclose(f);
    static const auto t0 = std::chrono::steady_clock::now();
    static auto last = t0;
    const auto now = std::chrono::steady_clock::now();
    note("[mem] %-10s +%6.2f s  rss %5ld MB (anon %5ld, file %5ld), peak %5ld MB\n", step,
                 std::chrono::duration<double>(now - last).count(), rss / 1024, anon / 1024, file / 1024, hwm / 1024);
    last = now;
}

// Data lines (all but the header) of a table file; -1 if it can't be read.
long count_rows(const std::string& path) {
    FILE* f = std::fopen(path.c_str(), "r");
    if (!f) return -1;
    long lines = 0;
    int c, last = '\n';
    while ((c = std::getc(f)) != EOF) { if (c == '\n') lines++; last = c; }
    std::fclose(f);
    if (last != '\n') lines++;
    return lines > 0 ? lines - 1 : 0;
}

// The sample's name for the header line: the R1 FASTQ's name without its read and lane
// suffixes (X_S6_L001_R1_001.fastq.gz -> X), else the output folder's name.
std::string sample_name(const std::string& left_fq, const std::string& out_dir) {
    std::string n = left_fq.substr(left_fq.rfind('/') == std::string::npos ? 0 : left_fq.rfind('/') + 1);
    if (n.empty()) {
        std::string d = out_dir;
        while (d.size() > 1 && d.back() == '/') d.pop_back();
        return d.substr(d.rfind('/') == std::string::npos ? 0 : d.rfind('/') + 1);
    }
    for (const char* ext : {".gz", ".bz2", ".fastq", ".fq"})
        if (n.size() > std::strlen(ext) && n.compare(n.size() - std::strlen(ext), std::strlen(ext), ext) == 0) n.resize(n.size() - std::strlen(ext));
    auto strip = [&](const std::regex& re) { n = std::regex_replace(n, re, ""); };
    strip(std::regex("[._]R?1(_001)?$"));
    strip(std::regex("_L[0-9]{3}$"));
    strip(std::regex("_S[0-9]+$"));
    return n.empty() ? "sample" : n;
}

const char* const kRunHelp =
    "usage: fsf run --genome-lib-dir <dir> (--left-fq <R1.fq.gz> [--right-fq <R2.fq.gz>] | -J <Chimeric.out.junction>)\n"
    "               [-O <output dir>] [--cpu <n>] [options]\n"
    "\n"
    "STAR-Fusion v1.15.1: STAR (unless -J), fusion calling, and optionally coding effect, evidence reads and\n"
    "FusionInspector. stdout shows one line per step; commands go to <output dir>/cmds.txt, details to fsf.log.\n"
    "\n"
    "Inputs and outputs:\n"
    "  --left-fq, --right-fq <fq>         reads (gzipped or not)\n"
    "  -J, --chimeric-junction <file>     start from STAR's Chimeric.out.junction instead of FASTQs\n"
    "  --genome-lib-dir <dir>             CTAT genome library (default: $CTAT_GENOME_LIB)\n"
    "  -O, --output-dir <dir>             default: STAR-Fusion_outdir\n"
    "  --cpu <n>                          threads (default: 4)\n"
    "  --sample-name <name>               name shown in the header line (default: from the R1 FASTQ)\n"
    "  --tmpdir <dir>, --out-tmp-dir <dir>  temporary folders (STAR-Fusion's, STAR's)\n"
    "  --keep-intermediates               also write star-fusion.preliminary/ as the Perl pipeline does\n"
    "\n"
    "Extra outputs:\n"
    "  --examine-coding-effect            coding effect of each fusion\n"
    "  --extract-fusion-reads             FASTQs of the evidence reads\n"
    "  --fusion-inspector inspect|validate  run FusionInspector on the calls (validate: all reads, slow)\n"
    "  --fusion-inspector-path <script>   use the original FusionInspector (default: $FSF_FUSIONINSPECTOR)\n"
    "  --misc-fi-opts '<options>'         passed to FusionInspector as given\n"
    "\n"
    "Filters (defaults as in STAR-Fusion):\n"
    "  --min-junction-reads <n> (1)  --min-sum-frags <n> (2)  --min-spanning-frags-only <n> (5)\n"
    "  --min-novel-junction-support <n> (3)  --min-alt-pct-junction <x> (10)  --aggregate-novel-junction-dist <n> (5)\n"
    "  --max-promiscuity <n> (10)  --min-pct-dom-promiscuity <x> (20)  -M, --min-pct-mm-nonspecific <n> (50)\n"
    "  --require-ldas <0|1> (1)  --min-ffpm <x> (0.1)  --no-remove-dups  --skip-em  --skip-ffpm\n"
    "  --no-filter  --no-annotation-filter  --no-rt-artifact-filter  --no-single-fusion-per-breakpoint\n"
    "  --max-sensitivity  --full-monty\n"
    "\n"
    "STAR:\n"
    "  --star-path <file>  --star-max-mate-dist <n> (100000)  --star-sjdb-overhang-min <n> (10)\n"
    "  --star-pe-overlap-nbases-min <n> (12)  --star-pe-overlap-mmp <n> (0.1)  --star-chim-multimap-score-range <n> (3)\n"
    "  --star-chim-multimap-nmax <n> (20)  --star-chim-nonchim-score-drop-min <n> (10)  --star-rg-line <line>\n"
    "  --star-twopass  --star-sorted-by-coordinate  --star-limit-bam-sort-ram <nG> (40G)\n"
    "  --star-shared-memory  --star-load-and-exit  --star-remove  --run-star-only\n"
    "\n"
    "  --version, -h/--help\n";

void write_table(const Table& t, const std::string& path) {
    TableWriter w(path, t.cols);
    for (const Row& r : t.rows) w.row(r);
}

void check_star_version(const std::string& star) {
    std::string v = capture("'" + star + "' --version");
    while (!v.empty() && (v.back() == '\n' || v.back() == '\r')) v.pop_back();
    int major = 0, minor = 0, patch = 0;
    char letter = 0;
    int n = std::sscanf(v.c_str(), "%d.%d.%d%c", &major, &minor, &patch, &letter);
    if (n < 3) die("STAR version [%s] is not supported: fsf needs STAR 2.7.8a or later "
                   "(https://github.com/alexdobin/STAR/releases)", v.c_str());
    if (n == 3 || !(letter >= 'a' && letter <= 'z')) letter = 0;
    const bool old = major < 2 || (major == 2 && minor < 7) || (major == 2 && minor == 7 && patch < 8) ||
                     (major == 2 && minor == 7 && patch == 8 && letter < 'a');
    if (old) die("STAR version [%s] is not supported: fsf needs STAR 2.7.8a or later "
                 "(https://github.com/alexdobin/STAR/releases)", v.c_str());
}

std::string which(const std::string& prog) {
    const char* path = std::getenv("PATH");
    std::string p = path ? path : "";
    size_t start = 0;
    while (start <= p.size()) {
        size_t c = p.find(':', start);
        std::string d = p.substr(start, c == std::string::npos ? std::string::npos : c - start);
        if (!d.empty() && ::access((d + "/" + prog).c_str(), X_OK) == 0) return d + "/" + prog;
        if (c == std::string::npos) break;
        start = c + 1;
    }
    return "";
}

// The genome-library files fsf reads (in place of validate_ctat_genome_lib.pl).
void validate_lib(const std::string& lib, bool need_star_index) {
    std::vector<std::string> files = {"ref_annot.gtf", "ref_annot.gtf.mini.sortu", "ref_annot.gtf.gene_spans",
                                      "ref_genome.fa", "ref_genome.fa.fai", "AnnotFilterRule.pm"};
    std::vector<std::string> missing;
    for (const std::string& f : files)
        if (!nonempty(lib + "/" + f)) missing.push_back(f);
    if (need_star_index && !is_dir(lib + "/ref_genome.fa.star.idx")) missing.push_back("ref_genome.fa.star.idx");
    const std::string prep = prep_dir(lib);
    for (const char* f : {"blast_pairs.fsf", "align_coords.fsf", "fusion_annot.fsf", "prot_info.fsf", "pfam_domains.fsf"})
        if (!nonempty(prep + "/" + f)) missing.push_back(prep + "/" + f + " (run fsf prep-lib)");
    if (!missing.empty()) {
        std::string all;
        for (const std::string& m : missing) all += "\n    " + m;
        die("genome library %s is missing:%s", lib.c_str(), all.c_str());
    }
}

std::string star_command(const Opts& o, const std::string& star, const std::string& index) {
    std::string cmd = star + " --genomeDir " + index + " " +
                      " --outReadsUnmapped None " + " --chimSegmentMin 12 " + " --chimJunctionOverhangMin 8 " +
                      " --chimOutJunctionFormat 1 " + " --alignSJDBoverhangMin " + std::to_string(o.star_sjdb_overhang_min) +
                      " " + " --alignMatesGapMax " + std::to_string(o.star_max_mate_dist) + " " + " --alignIntronMax " +
                      std::to_string(o.star_max_mate_dist) + " " + " --alignSJstitchMismatchNmax 5 -1 5 5 " +
                      " --runThreadN " + std::to_string(o.cpu) +
                      (o.out_tmp_dir.empty() ? std::string() : " --outTmpDir " + o.out_tmp_dir + " ") +
                      " --outSAMstrandField intronMotif " + " --outSAMunmapped Within " + " --alignInsertionFlush Right " +
                      " --alignSplicedMateMapLminOverLmate 0 " + " --alignSplicedMateMapLmin 30 ";
    if (o.star_sorted_by_coordinate) {
        long long gb = 0;
        if (std::sscanf(o.limit_bam_sort_ram.c_str(), "%lldG", &gb) != 1 || o.limit_bam_sort_ram.back() != 'G')
            die("--star-limit-bam-sort-ram takes a size in G (e.g. 40G), not %s", o.limit_bam_sort_ram.c_str());
        cmd += " --limitBAMsortRAM " + std::to_string(gb * 1024LL * 1024LL * 1024LL) + "  --outSAMtype BAM SortedByCoordinate ";
    } else {
        cmd += " --outSAMtype BAM Unsorted ";
    }
    const std::string reads = o.left_fq + " " + o.right_fq;
    const std::string rg = !o.rg_line.empty() ? o.rg_line : "ID:GRPundef";
    if (reads.size() > 1000) {
        const std::string params = "star_params." + std::to_string(::time(nullptr)) + "." + std::to_string(::getpid()) + ".txt";
        FILE* f = std::fopen(params.c_str(), "w");
        if (!f) die("cannot write %s", params.c_str());
        std::fprintf(f, "readFilesIn %s\noutSAMattrRGline %s\n", reads.c_str(), rg.c_str());
        std::fclose(f);
        cmd += " --parametersFiles " + params + " ";
    } else {
        cmd += " --readFilesIn " + reads + " ";
        cmd += !o.rg_line.empty() ? "--outSAMattrRGline " + o.rg_line : " --outSAMattrRGline ID:GRPundef ";
    }
    cmd += " --chimMultimapScoreRange " + std::to_string(o.star_chim_multimap_score_range) + " " +
           " --chimScoreJunctionNonGTAG " + std::to_string(o.star_chim_score_junction_non_gtag) + " " +
           " --chimMultimapNmax " + std::to_string(o.star_chim_multimap_nmax) + " " + " --chimOutType Junctions WithinBAM " +
           " --chimNonchimScoreDropMin " + std::to_string(o.star_chim_nonchim_score_drop_min) + " ";
    cmd += " --peOverlapNbasesMin " + std::to_string(o.star_pe_overlap_nbases_min) + " --peOverlapMMp " + o.star_pe_overlap_mmp + " ";
    if (o.star_shared_memory) {
        cmd += " --genomeLoad LoadAndKeep ";
    } else {
        cmd += " --genomeLoad NoSharedMemory ";
        cmd += o.star_twopass ? " --twopassMode Basic " : " --twopassMode None ";
    }
    if (o.left_fq.size() > 3 && o.left_fq.compare(o.left_fq.size() - 3, 3, ".gz") == 0) cmd += " --readFilesCommand 'gunzip -c' ";
    cmd += " --quantMode GeneCounts";
    return cmd;
}

}  // namespace

int cmd_run(int argc, char** argv) {
    Opts o;
    if (const char* g = std::getenv("CTAT_GENOME_LIB")) o.genome_lib_dir = g;
    if (const char* fi = std::getenv("FSF_FUSIONINSPECTOR")) o.fi_path = fi;
    long pe_mmp_int = -1;
    Options opt;
    opt.flag("help|h", &o.help);
    opt.str("left-fq", &o.left_fq);
    opt.str("right-fq", &o.right_fq);
    opt.str("samples-file", &o.samples_file);
    opt.str("chimeric-junction|J", &o.junctions);
    opt.integer("min-junction-reads", &o.min_junction_reads);
    opt.integer("min-sum-frags", &o.min_sum_frags);
    opt.integer("max-promiscuity", &o.max_promiscuity);
    opt.number("min-pct-dom-promiscuity", &o.min_pct_dom_prom);
    opt.integer("min-spanning-frags-only", &o.min_spanning_frags_only);
    opt.integer("min-pct-mm-nonspecific|M", &o.min_pct_mm_nonspecific);
    opt.integer("require-ldas", &o.require_ldas);
    opt.integer("min-novel-junction-support", &o.min_novel_junction_support);
    opt.number("min-alt-pct-junction", &o.min_alt_pct_junction);
    opt.integer("aggregate-novel-junction-dist", &o.aggregate_novel_junction_dist);
    opt.str("output-dir|O", &o.output_dir);
    opt.str("tmpdir", &o.tmpdir);
    opt.integer("verbose-level", &o.verbose_level);
    opt.flag("examine-coding-effect", &o.examine_coding_effect);
    opt.number("min-ffpm", &o.min_ffpm);
    opt.flag("no-filter", &o.no_filter);
    opt.flag("no-annotation-filter", &o.no_annotation_filter);
    opt.flag("no-rt-artifact-filter", &o.no_rt_artifact_filter);
    opt.flag("no-single-fusion-per-breakpoint", &o.no_single_fusion_per_breakpoint);
    opt.str("genome-lib-dir", &o.genome_lib_dir);
    opt.flag("version", &o.version);
    opt.integer("cpu", &o.cpu);
    opt.str("out-tmp-dir", &o.out_tmp_dir);
    opt.flag("star-shared-memory", &o.star_shared_memory);
    opt.flag("star-load-and-exit", &o.star_load_and_exit);
    opt.flag("star-remove", &o.star_remove);
    opt.integer("star-max-mate-dist", &o.star_max_mate_dist);
    opt.integer("star-sjdb-overhang-min", &o.star_sjdb_overhang_min);
    opt.flag("star-sorted-by-coordinate", &o.star_sorted_by_coordinate);
    opt.str("star-limit-bam-sort-ram", &o.limit_bam_sort_ram);
    opt.str("star-path", &o.star_path);
    opt.integer("star-pe-overlap-nbases-min", &o.star_pe_overlap_nbases_min);
    opt.integer("star-pe-overlap-mmp", &pe_mmp_int);
    opt.integer("star-chim-multimap-score-range", &o.star_chim_multimap_score_range);
    opt.integer("star-chim-multimap-nmax", &o.star_chim_multimap_nmax);
    opt.integer("star-chim-nonchim-score-drop-min", &o.star_chim_nonchim_score_drop_min);
    opt.str("star-rg-line", &o.rg_line);
    opt.flag("star-twopass", &o.star_twopass);
    opt.flag("extract-fusion-reads", &o.extract_fusion_reads);
    opt.str("fusion-inspector", &o.fi_mode);
    opt.flag("denovo-reconstruct", &o.denovo);
    opt.flag("no-remove-dups", &o.no_remove_dups);
    opt.flag("devel-star", &o.devel_star);
    opt.flag("show-full-usage-info", &o.show_full_usage);
    opt.flag("run-star-only", &o.run_star_only);
    opt.flag("max-sensitivity", &o.max_sensitivity);
    opt.flag("full-monty", &o.full_monty);
    opt.flag("skip-em", &o.skip_em);
    opt.flag("skip-ffpm", &o.skip_ffpm);
    opt.str("misc-fi-opts", &o.misc_fi_opts);
    opt.str("fusion-inspector-path", &o.fi_path);   // fsf only
    opt.flag("keep-intermediates", &o.keep_intermediates);   // fsf only: write star-fusion.preliminary/ as the Perl
    opt.str("sample-name", &o.sample_name);                  // fsf only: the name in the header line
    if (!opt.parse(argc, argv)) return 2;
    if (pe_mmp_int >= 0) o.star_pe_overlap_mmp = std::to_string(pe_mmp_int);

    if (o.show_full_usage || o.help) { std::fputs(kRunHelp, stdout); return 0; }
    if (o.version) { std::printf("fsf %s (STAR-Fusion %s)\n", FSF_VERSION, kVersion); return 0; }
    if (o.full_monty) {
        o.max_sensitivity = true;
        o.max_promiscuity = 1000000;
        o.min_pct_dom_prom = 1;
        o.min_alt_pct_junction = 1e-3;
        o.no_annotation_filter = true;
        o.no_rt_artifact_filter = true;
    }
    if (o.max_sensitivity) {
        o.min_junction_reads = 0;
        o.min_sum_frags = 1;
        o.require_ldas = 0;
        o.min_spanning_frags_only = 1;
        o.min_novel_junction_support = 1;
        o.min_ffpm = 0;
        o.no_single_fusion_per_breakpoint = true;
        o.skip_em = true;
        o.skip_ffpm = true;
    }
    // STAR-Fusion features fsf does not port.
    if (!o.samples_file.empty()) die("--samples-file isn't supported");
    if (o.denovo) die("--denovo-reconstruct isn't supported");
    if (o.devel_star) die("--devel-star isn't supported");

    // STAR is needed to align (no -J), for FusionInspector, and for the shared-memory commands.
    // STAR-Fusion looks for it in every run; fsf doesn't with -J alone. A --star-path given is
    // still checked.
    const bool need_star = o.junctions.empty() || !o.fi_mode.empty() || o.star_load_and_exit || o.star_remove;
    std::string star = o.star_path;
    if (!star.empty()) {
        if (!exists(star)) die("--star-path %s: no such file", star.c_str());
        const std::string dir = full_path(star.substr(0, star.rfind('/') == std::string::npos ? 0 : star.rfind('/')));
        const char* path = std::getenv("PATH");
        ::setenv("PATH", (dir + ":" + (path ? path : "")).c_str(), 1);
    } else if (need_star) {
        star = which("STAR");
        if (star.empty()) die("STAR is not on the PATH (or give --star-path)");
    }
    if (!star.empty()) check_star_version(star);
    if (!o.fi_mode.empty()) {
        if (o.fi_mode != "inspect" && o.fi_mode != "validate")
            die("--fusion-inspector takes 'inspect' or 'validate', not '%s'", o.fi_mode.c_str());
        if (o.fi_mode == "inspect") o.extract_fusion_reads = true;
    }
    if (o.extract_fusion_reads && o.left_fq.empty())
        die("--fusion-inspector and --extract-fusion-reads need --left-fq (and --right-fq for paired reads)");
    if (!opt.leftover().empty()) {
        std::string all;
        for (const std::string& a : opt.leftover()) all += (all.empty() ? "" : " ") + a;
        die("unexpected arguments: %s (see fsf run --help)", all.c_str());
    }
    if (o.genome_lib_dir.empty()) die("--genome-lib-dir is required (see fsf run --help)");
    if (!is_dir(o.genome_lib_dir)) die("--genome-lib-dir %s: no such folder", o.genome_lib_dir.c_str());
    const std::string lib = full_path(o.genome_lib_dir);
    ::setenv("CTAT_GENOME_LIB", lib.c_str(), 1);
    if (!nonempty(lib + "/AnnotFilterRule.pm"))
        die("%s/AnnotFilterRule.pm is missing: use a newer CTAT genome library", lib.c_str());
    const std::string star_index = lib + "/ref_genome.fa.star.idx";
    if (o.star_load_and_exit) {
        if (int rc = shell(star + " --genomeDir " + star_index + " --genomeLoad LoadAndExit")) die_child("STAR --genomeLoad LoadAndExit", rc);
        std::puts("loaded the genome into shared memory");
        return 0;
    }
    if (o.star_remove) {
        if (int rc = shell(star + " --genomeDir " + star_index + " --genomeLoad Remove")) die_child("STAR --genomeLoad Remove", rc);
        std::puts("removed the genome from shared memory");
        return 0;
    }
    if (o.left_fq.empty() && o.junctions.empty()) die("give --left-fq (FASTQs) or -J (a Chimeric.out.junction file); see fsf run --help");
    const std::string out_dir = full_path(o.output_dir);
    o.left_fq = full_path(o.left_fq);
    o.right_fq = full_path(o.right_fq);
    o.junctions = full_path(o.junctions);

    validate_lib(lib, o.junctions.empty());
    const AnnotRule annot_rule = load_annot_rule(lib);
    mkdir_p(out_dir);
    if (::chdir(out_dir.c_str()) != 0) die("cannot cd to %s", out_dir.c_str());
    {
        std::vector<std::string> args = {"run"};
        for (int i = 1; i < argc; i++) args.push_back(argv[i]);
        log_open(out_dir, "fsf " + shell_join(args));
    }
    const auto t_start = std::chrono::steady_clock::now();
    std::printf("fsf %s (STAR-Fusion %s)  sample %s  %ld CPUs\n", FSF_VERSION, kVersion,
                (!o.sample_name.empty() ? o.sample_name : sample_name(o.left_fq, out_dir)).c_str(), o.cpu);
    std::fflush(stdout);
    const std::string ckpt = out_dir + "/_starF_checkpoints";
    mkdir_p(ckpt);
    const std::string prelim_dir = out_dir + "/star-fusion.preliminary";
    mkdir_p(prelim_dir);
    const std::string prefix = "star-fusion";   // $out_prefix (not settable in v1.15.1)
    Steps steps(ckpt);

    // The step lines: one per part of the run, each covering one or more checkpoints.
    std::vector<std::string> names;
    const size_t kNone = size_t(-1);
    auto add_step = [&](bool on, const char* name) { if (!on) return kNone; names.push_back(name); return names.size() - 1; };
    const size_t s_star = add_step(o.junctions.empty(), "STAR alignment");
    const size_t s_call = add_step(!o.run_star_only, "fusion calling");
    const size_t s_coding = add_step(!o.run_star_only && o.examine_coding_effect, "coding effect");
    const size_t s_reads = add_step(!o.run_star_only && o.extract_fusion_reads, "evidence reads");
    const size_t s_fi = add_step(!o.run_star_only && !o.fi_mode.empty(), "FusionInspector");
    std::optional<Progress> progress(std::in_place, names);
    bool ran = false;   // some checkpoint of the current step ran
    auto begin = [&](size_t i) { ran = false; progress->start(i); note("== %s ==", names[i].c_str()); };
    auto end = [&](size_t i, const std::string& result) {
        if (ran) progress->done(i, true, result);
        else progress->skip(i, result.empty() ? "done earlier" : "done earlier   " + result);
    };
    auto step = [&](const std::string& checkpoint, auto&& f) { if (steps.run(checkpoint, f)) ran = true; };
    auto elapsed = [&] { return format_duration(std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count()); };

    std::string junctions = o.junctions;
    if (junctions.empty()) {
        junctions = "Chimeric.out.junction";
        if (!is_dir(star_index)) die("no STAR index at %s", star_index.c_str());
        const std::string cmd = star_command(o, star, star_index);
        begin(s_star);
        step("run_star_aligner.ok", [&] { if (int rc = shell(cmd)) die_child("STAR", rc); });
        end(s_star, "");
    }
    if (o.run_star_only) {
        progress.reset();
        std::printf("done in %s (--run-star-only) -> %s/Chimeric.out.junction\n", elapsed().c_str(), out_dir.c_str());
        return 0;
    }

    ReadCounts counts;
    {
        MappedFile jf = MappedFile::open_or_die(junctions.c_str());
        if (!parse_nreads_trailer(jf.view(), counts))
            die("%s has no '# Nreads' line at its end: it needs STAR 2.7.8a or later", junctions.c_str());
    }
    const long long total = counts.total;
    note("sample contains %lld rnaseq fragments", total);
    memstat("start");
    begin(s_call);

    const std::string P = prelim_dir + "/";
    const std::string cpu = std::to_string(o.cpu);
    const std::string predicted = P + prefix + ".fusion_candidates.preliminary";
    const std::string final_tsv = prefix + ".fusion_predictions.tsv";
    std::string current = predicted;
    if (!o.keep_intermediates) {
        // In memory: no star-fusion.preliminary/ files; only the final outputs are written.
        step("cp_final.ok", [&] {
            Table t;
            {
                MapResult m;
                run_map(junctions, lib, o.cpu, m);
                memstat("map");
                std::vector<char> pass;
                {
                    GeneSpans spans;
                    spans.load(lib + "/ref_annot.gtf.gene_spans");
                    PairTable blast, align;
                    blast.open(prep_dir(lib) + "/blast_pairs.fsf", PairTableKind::BlastPairs, lib);
                    align.open(prep_dir(lib) + "/align_coords.fsf", PairTableKind::AlignCoords, lib);
                    run_multimap(m, o.min_pct_mm_nonspecific, o.cpu, spans, blast, align, pass, nullptr);
                    memstat("multimap");
                }
                t = run_predict(m, pass, !o.no_remove_dups, P + prefix, false);
                memstat("predict");
            }
            if (!o.no_filter) {
                FilterParams fp;
                fp.min_novel_junction_support = o.min_novel_junction_support;
                fp.min_alt_pct_junction = o.min_alt_pct_junction;
                fp.aggregate_novel_junction_dist = o.aggregate_novel_junction_dist;
                fp.min_junction_reads = o.min_junction_reads;
                fp.min_sum_frags = o.min_sum_frags;
                fp.min_spanning_frags_only = o.min_spanning_frags_only;
                fp.require_ldas = o.require_ldas;
                fp.max_promiscuity = o.max_promiscuity;
                fp.min_pct_dom_prom = long(o.min_pct_dom_prom);
                fp.no_single_fusion_per_breakpoint = o.no_single_fusion_per_breakpoint;
                fp.skip_em = o.skip_em;
                fp.annot_rule = annot_rule;
                t = run_filter_table(t, fp, lib, P + prefix, false);
                memstat("filter");
                clean_table(t);
            }
            if (total > 0 && !o.skip_ffpm) { t = add_ffpm(std::move(t), double(total)); clean_table(t); }
            memstat("ffpm");
            {
                FastaIndex g;
                g.open(lib + "/ref_genome.fa");
                t = add_splice_info(std::move(t), g);
                clean_table(t);
            }
            memstat("splice");
            {
                PairTable annot, blast;
                annot.open(prep_dir(lib) + "/fusion_annot.fsf", PairTableKind::FusionAnnot, lib);
                blast.open(prep_dir(lib) + "/blast_pairs.fsf", PairTableKind::BlastPairs, lib);
                t = FusionAnnotator(annot, blast).annotate_table(std::move(t));
                clean_table(t);
            }
            memstat("annotate");
            if (!o.no_annotation_filter) {
                Table pass, fail;
                annotation_filter(t, pass, fail, annot_rule);
                t = std::move(pass);
            }
            if (!o.no_rt_artifact_filter) {
                Table pass, filtered;
                rt_artifact_filter(t, pass, filtered, annot_rule);
                note("filter_likely_RT_artifacts: (pass: %zu, filtered: %zu)", pass.rows.size(), filtered.rows.size());
                t = std::move(pass);
            }
            if (total > 0 && !o.skip_ffpm && o.min_ffpm > 0) t = min_ffpm_filter(t, o.min_ffpm);
            write_table(t, final_tsv);
            memstat("final");
        });
    } else {
    step(prefix + ".map_chim_to_genes.ok", [&] {
        if (call(cmd_map, {"map", "--genome-lib-dir", lib, "-J", junctions, "-O", P + "star-fusion.junction_breakpts_to_genes.txt", "--cpu", cpu}))
            die("fsf map failed");
    });
    step(prefix + ".handle_multimappers.ok", [&] {
        if (call(cmd_multimap, {"multimap", "-J", P + "star-fusion.junction_breakpts_to_genes.txt", "--genome-lib-dir", lib,
                                "--filt-file", P + "star-fusion.junction_breakpts_to_genes.txt.fail", "-M",
                                std::to_string(o.min_pct_mm_nonspecific), "--cpu", cpu, "--pass-file",
                                P + "star-fusion.junction_breakpts_to_genes.txt.pass"}))
            die("fsf multimap failed");
    });
    step(prefix + ".STAR-Fusion.predict.ok", [&] {
        std::vector<std::string> a = {"predict", "-J", P + "star-fusion.junction_breakpts_to_genes.txt.pass", "-O", P + prefix};
        if (o.no_remove_dups) a.push_back("--no-remove-dups");
        if (call(cmd_predict, a)) die("fsf predict failed");
    });
    if (!o.no_filter) {
        step("STAR-Fusion.filter.ok", [&] {
            std::vector<std::string> a = {"filter", "--fusion-preds", current, "-J", junctions, "--tmpdir", o.tmpdir,
                                          "--min-junction-reads", std::to_string(o.min_junction_reads),
                                          "--min-sum-frags", std::to_string(o.min_sum_frags),
                                          "--require-ldas", std::to_string(o.require_ldas),
                                          "--max-promiscuity", std::to_string(o.max_promiscuity),
                                          "--min-pct-dom-promiscuity", perl_number(o.min_pct_dom_prom),
                                          "--min-novel-junction-support", std::to_string(o.min_novel_junction_support),
                                          "--min-alt-pct-junction", perl_number(o.min_alt_pct_junction),
                                          "--aggregate-novel-junction-dist", std::to_string(o.aggregate_novel_junction_dist),
                                          "--min-spanning-frags-only", std::to_string(o.min_spanning_frags_only),
                                          "--genome-lib-dir", lib, "--out-prefix", P + prefix};
            if (o.no_single_fusion_per_breakpoint) a.push_back("--no-single-fusion-per-breakpoint");
            if (o.skip_em) a.push_back("--skip-em");
            if (call(cmd_filter, a)) die("fsf filter failed");
        });
        current = P + prefix + ".fusion_candidates.preliminary.filtered";
    }
    if (total > 0 && !o.skip_ffpm) {
        const std::string in = current;
        step("FFPM.ok", [&] { write_table(add_ffpm(read_table(in), double(total)), in + ".FFPM"); });
        current += ".FFPM";
    }
    const std::string with_splice = predicted + ".wSpliceInfo";
    {
        const std::string in = current;
        step("predicted_fusions_with_splice_info.ok", [&] {
            FastaIndex g;
            g.open(lib + "/ref_genome.fa");
            write_table(add_splice_info(read_table(in), g), with_splice);
        });
    }
    const std::string annotated = with_splice + ".wAnnot";
    step("fusion_annotator.ok", [&] {
        PairTable annot, blast;
        annot.open(prep_dir(lib) + "/fusion_annot.fsf", PairTableKind::FusionAnnot, lib);
        blast.open(prep_dir(lib) + "/blast_pairs.fsf", PairTableKind::BlastPairs, lib);
        write_table(FusionAnnotator(annot, blast).annotate_table(read_table(with_splice)), annotated);
    });
    current = annotated;
    if (!o.no_annotation_filter) {
        step("annot_filter.ok", [&] {
            Table pass, fail;
            annotation_filter(read_table(annotated), pass, fail, annot_rule);
            write_table(pass, annotated + ".annot_filter.pass");
            write_table(fail, annotated + ".annot_filter.fail");
        });
        current = annotated + ".annot_filter.pass";
    }
    if (!o.no_rt_artifact_filter) {
        const std::string in = current;
        step("RTartifact_filter.ok", [&] {
            Table pass, filtered;
            rt_artifact_filter(read_table(in), pass, filtered, annot_rule);
            write_table(pass, in + ".RTartifact.pass");
            write_table(filtered, in + ".RTartifact.filtered");
            note("filter_likely_RT_artifacts: (pass: %zu, filtered: %zu)", pass.rows.size(), filtered.rows.size());
        });
        current += ".RTartifact.pass";
    }
    if (total > 0 && !o.skip_ffpm && o.min_ffpm > 0) {
        const std::string in = current, min_text = perl_number(o.min_ffpm);
        step("FFPM_filter.ok", [&] { write_table(min_ffpm_filter(read_table(in), o.min_ffpm), in + ".minFFPM." + min_text + ".pass"); });
        current += ".minFFPM." + min_text + ".pass";
    }
    {
        const std::string in = current;
        step("cp_final.ok", [&] { write_table(read_table(in), final_tsv); });
    }
    }   // keep_intermediates
    std::string abridged = prefix + ".fusion_predictions.abridged.tsv";
    step("abridged_final", [&] { write_table(exclude_columns(read_table(final_tsv), {"JunctionReads", "SpanningFrags"}), abridged); });
    {
        const long n = count_rows(out_dir + "/" + final_tsv);
        end(s_call, std::to_string(n) + (n == 1 ? " fusion" : " fusions") + " from " + with_commas(total) + " fragments");
    }
    if (o.examine_coding_effect) {
        const std::string coding = prefix + ".fusion_predictions.abridged.coding_effect.tsv";
        begin(s_coding);
        step("coding_eff.ok", [&] {
            PairTable prot, pfam;
            prot.open(prep_dir(lib) + "/prot_info.fsf", PairTableKind::KeyValue, lib);
            pfam.open(prep_dir(lib) + "/pfam_domains.fsf", PairTableKind::KeyValue, lib);
            write_table(add_coding_effect(read_table(abridged), prot, &pfam), coding);
        });
        end(s_coding, "");
        abridged = coding;
        memstat("coding");
    }
    if (o.extract_fusion_reads) {
        begin(s_reads);
        step("extract_fusion_reads.ok", [&] { extract_evidence_reads(read_table(final_tsv), o.left_fq, o.right_fq, prefix); });
        end(s_reads, "");
    }

    if (!o.fi_mode.empty()) {
        std::string program = o.fi_path;
        if (program.empty()) {
            char self[PATH_MAX];
            const ssize_t n = ::readlink("/proc/self/exe", self, sizeof self - 1);
            if (n <= 0) die("cannot find the fsf executable (/proc/self/exe): %s", std::strerror(errno));
            std::string exe(self, size_t(n));
            // Replaced on disk while running (an upgrade): the kernel appends " (deleted)".
            if (exe.size() > 10 && exe.compare(exe.size() - 10, 10, " (deleted)") == 0) exe.resize(exe.size() - 10);
            program = shell_quote(exe) + " inspect";
        }
        // fsf inspect takes fsf's option names; the original FusionInspector script its own.
        const bool original = !o.fi_path.empty();
        auto opt_name = [&](const char* fsf_name, const char* fi_name) { return std::string(original ? fi_name : fsf_name); };
        std::string cmd = program + " --fusions " + abridged + "  " + opt_name("--out-prefix", "--out_prefix") + " finspector " +
                          " " + opt_name("--min-junction-reads", "--min_junction_reads") + " " + std::to_string(o.min_junction_reads) + " " +
                          " " + opt_name("--min-novel-junction-support", "--min_novel_junction_support") + " " + std::to_string(o.min_novel_junction_support) + " " +
                          " " + opt_name("--min-spanning-frags-only", "--min_spanning_frags_only") + " " + std::to_string(o.min_spanning_frags_only) + " " +
                          " " + opt_name("--max-mate-dist", "--max_mate_dist") + " " + std::to_string(o.star_max_mate_dist) + " " + " --vis " +
                          " " + opt_name("--max-promiscuity", "--max_promiscuity") + " " + std::to_string(o.max_promiscuity) + " " +
                          " " + opt_name("--output-dir", "--output_dir") + " " + out_dir + "/FusionInspector-" + o.fi_mode + " " +
                          " " + opt_name("--genome-lib-dir", "--genome_lib_dir") + " " + lib + " " + " " + opt_name("--cpu", "--CPU") + " " + cpu + " ";
        if (o.fi_mode == "inspect") {
            cmd += " " + opt_name("--only-fusion-reads", "--only_fusion_reads") + " " + opt_name("--fusion-contigs-only", "--fusion_contigs_only") +
                   "  " + opt_name("--left-fq", "--left_fq") + " " + prefix + ".fusion_evidence_reads_1.fq";
            if (!o.right_fq.empty()) cmd += " " + opt_name("--right-fq", "--right_fq") + " " + prefix + ".fusion_evidence_reads_2.fq ";
            cmd += " " + opt_name("--no-ffpm", "--no_FFPM") + " ";
        } else {
            cmd += " " + opt_name("--left-fq", "--left_fq") + " " + o.left_fq;
            if (!o.right_fq.empty()) cmd += " " + opt_name("--right-fq", "--right_fq") + " " + o.right_fq + " ";
        }
        cmd += " --annotate ";
        if (o.examine_coding_effect) cmd += " " + opt_name("--examine-coding-effect", "--examine_coding_effect") + " ";
        if (o.no_remove_dups) cmd += " " + opt_name("--no-remove-dups", "--no_remove_dups") + " ";
        if (!o.misc_fi_opts.empty()) cmd += " " + o.misc_fi_opts + " ";
        begin(s_fi);
        step(out_dir + "/_fi_" + o.fi_mode + "_" + std::to_string(cmd.size()) + ".ok", [&] {
            if (int rc = shell(cmd)) die_child("FusionInspector", rc);
        });
        const long n = count_rows(out_dir + "/FusionInspector-" + o.fi_mode + "/finspector.FusionInspector.fusions.abridged.tsv");
        end(s_fi, n < 0 ? "" : std::to_string(n) + (n == 1 ? " fusion" : " fusions"));
    }
    progress.reset();
    log_show_child_warnings();
    if (o.no_filter) warn("--no-filter: the results are not filtered for likely false positives");
    std::printf("done in %s -> %s/%s\n", elapsed().c_str(), out_dir.c_str(), (o.no_filter ? current : abridged).c_str());
    std::printf("  commands: cmds.txt   log: fsf.log\n");
    return 0;
}

}  // namespace fsf
