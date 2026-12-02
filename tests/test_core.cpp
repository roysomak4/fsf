// Unit tests for src/core. A tiny runner: no framework dependency.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

#include "core/annot_rule.hpp"
#include "core/cigar.hpp"
#include "core/sha256.hpp"
#include "core/common.hpp"
#include "core/exon_index.hpp"
#include "core/intern.hpp"
#include "core/junction.hpp"
#include "core/gene_spans.hpp"
#include "core/json_out.hpp"
#include "core/log.hpp"
#include "core/json_scan.hpp"
#include "core/pair_table.hpp"
#include "cli/options.hpp"

using namespace fsf;

static int g_fail = 0, g_pass = 0;
#define CHECK(cond)                                                                \
    do {                                                                           \
        if (cond) g_pass++;                                                        \
        else { g_fail++; std::fprintf(stderr, "%s:%d: CHECK(%s) failed\n", __FILE__, __LINE__, #cond); } \
    } while (0)

static void test_split() {
    sv f[8];
    CHECK(split_tabs("", f, 8) == 0);
    CHECK(split_tabs("a\tb\tc", f, 8) == 3 && f[2] == "c");
    CHECK(split_tabs("a\tb\t\t", f, 8) == 2);           // trailing empties dropped
    CHECK(split_tabs("\t\ta", f, 8) == 3 && f[0].empty() && f[2] == "a");  // leading kept
    CHECK(split_tabs("\t\t", f, 8) == 0);
    CHECK(split_tabs("a\t\tb", f, 8) == 3 && f[1].empty());
    CHECK(split_tabs("1\t2\t3\t4\t5", f, 2) == 5 && f[1] == "2");   // count beyond cap
}

static void test_parse_i64() {
    int64_t v = 0;
    CHECK(parse_i64("123", v) && v == 123);
    CHECK(parse_i64("-5", v) && v == -5);
    CHECK(parse_i64("+7", v) && v == 7);
    CHECK(!parse_i64("", v));
    CHECK(!parse_i64("-", v));
    CHECK(!parse_i64("12a", v));
    CHECK(!parse_i64("99999999999999999999", v));
}

static void test_cigar() {
    std::vector<AlignedBlock> b;
    CHECK(parse_chimeric_cigar(100, "10M5N20M3S", b) == CigarStatus::Ok);
    CHECK(b.size() == 2);
    CHECK(b[0].genome_lend == 100 && b[0].genome_rend == 109 && b[0].read_lend == 1 && b[0].read_rend == 10);
    CHECK(b[1].genome_lend == 115 && b[1].genome_rend == 134 && b[1].read_lend == 11 && b[1].read_rend == 30);
    // Soft clip first, deletion, insertion, and STAR's mate gap 'p'.
    CHECK(parse_chimeric_cigar(1, "5S10M2D3M1I4M40p76M", b) == CigarStatus::Ok && b.size() == 4);
    CHECK(b[0].read_lend == 6 && b[1].genome_lend == 13 && b[2].read_lend == 20 && b[3].genome_lend == 60);
    // A negative gap: Perl's /(\d+)([A-Zp])/g skips the '-', so -12p moves the genome forward by 12.
    CHECK(parse_chimeric_cigar(1, "10M-12p10M", b) == CigarStatus::Ok && b.size() == 2 && b[1].genome_lend == 23);
    // Characters that aren't part of a token are skipped; '=' isn't in [A-Zp].
    CHECK(parse_chimeric_cigar(1, "3=10M", b) == CigarStatus::Ok && b.size() == 1 && b[0].genome_rend == 10);
    char bad = 0;
    CHECK(parse_chimeric_cigar(1, "10M5X", b, &bad) == CigarStatus::BadOp && bad == 'X');
    CHECK(parse_chimeric_cigar(1, "", b) == CigarStatus::Ok && b.empty());
}

static void test_junction() {
    const std::string hdr = "chr_donorA\tbrkpt_donorA\tstrand_donorA\tchr_acceptorB\tbrkpt_acceptorB\tstrand_acceptorB\t"
                            "junction_type\trepeat_left_lenA\trepeat_right_lenB\tread_name\tstart_alnA\tcigar_alnA\t"
                            "start_alnB\tcigar_alnB\tnum_chim_aln\tmax_poss_aln_score\tnon_chim_aln_score\tthis_chim_aln_score\t"
                            "bestall_chim_aln_score\tPEmerged_bool\treadgrp\n";
    CHECK(check_junction_header(hdr + "x\n") == nullptr);
    CHECK(check_junction_header("chr1\t1\n") != nullptr);
    CHECK(check_junction_header("chr_donorA\tb\n") != nullptr);
    CHECK(check_junction_header("") != nullptr);

    ReadCounts rc;
    CHECK(parse_nreads_trailer(hdr + "# Nreads 16670848\tNreadsUnique 16172545\tNreadsMulti 224047\n", rc));
    CHECK(rc.total == 16670848 && rc.unique == 16172545 && rc.multi == 224047);
    CHECK(parse_nreads_trailer("x\n# Nreads 5\tNreadsUnique 4\tNreadsMulti 1", rc) && rc.total == 5);   // no final newline
    CHECK(!parse_nreads_trailer("# Nreads 5\tNreadsUnique 4\tNreadsMulti 1\n\n", rc));   // tail -n1 is the empty line
    CHECK(!parse_nreads_trailer("# Nreads 5 NreadsUnique 4\n", rc));

    sv f[kJunctionCols];
    std::string line = "chr22\t36320293\t+\tchr9\t130660042\t-\t0\t0\t1\tREAD1\t36318271\t55M1214N96M584N73M20S\t"
                       "130660022\t20M224S\t1\t244\t227\t238\t238\t1\tGRPundef";
    CHECK(classify_junction_line(line, f) == LineKind::Data);
    JunctionCore j;
    CHECK(parse_junction_core(f, j));
    CHECK(j.a.breakpoint == 36320292 && j.b.breakpoint == 130660041 && j.read_name == "READ1" && j.b.cigar == "20M224S");
    CHECK(classify_junction_line("# comment", f) == LineKind::Comment);
    CHECK(classify_junction_line(sv(hdr).substr(0, hdr.size() - 1), f) == LineKind::Header);
    CHECK(classify_junction_line(line + "\t", f) == LineKind::Data);        // trailing empty field dropped
    CHECK(classify_junction_line(line + "\textra", f) == LineKind::WrongFields);
    std::string empty_last = line.substr(0, line.rfind('\t') + 1);         // 21st field empty -> 20 fields
    CHECK(classify_junction_line(empty_last, f) == LineKind::WrongFields);
}

static void test_gene_id() {
    std::vector<char> buf;
    CHECK(perl_gene_id("gene_id \"DDX11L1^ENSG00000223972.5\"", buf) == "DDX11L1^ENSG00000223972.5");
    CHECK(perl_gene_id("gene_id \"A\"; transcript_id \"T\";", buf) == "A;");    // \S+ keeps the ';'
    CHECK(perl_gene_id("transcript_id \"T\";", buf) == "NA");
    CHECK(perl_gene_id("gene_id  gene_id 'B'", buf) == "B");                   // first occurrence has no \S
    CHECK(perl_gene_id("xgene_id C", buf) == "C");                              // regex isn't anchored
}

static void test_intern() {
    Interner in;
    uint32_t b = in.intern("b"), a = in.intern("a"), a2 = in.intern("a"), z = in.intern("Z");
    CHECK(a == a2 && a != b && in.size() == 3 && in.name(b) == "b");
    CHECK(in.find("q") == Interner::npos);
    auto r = in.byte_order_ranks();
    CHECK(r[z] < r[a] && r[a] < r[b]);   // byte order: 'Z' < 'a' < 'b'
}

static void test_exon_index() {
    char path[] = "/tmp/fsf_test_gtf_XXXXXX";
    int fd = mkstemp(path);
    const char* gtf =
        "chr1\tH\texon\t100\t200\t.\t+\t.\tgene_id \"G1\"\n"
        "chr1\tH\texon\t100\t200\t.\t+\t.\tgene_id \"G1\"\n"      // duplicate token
        "chr1\tH\texon\t300\t301\t.\t+\t.\tgene_id \"G2\"\n"      // rend - lend == 1: not inserted
        "chr1\tH\texon\t150\t400\t.\t-\t.\tgene_id \"G3\"\n"
        "chr1\tH\tCDS\t100\t200\t.\t+\t.\tgene_id \"G1\"\n"       // not an exon
        "chr2\tH\texon\t10\t20\t.\t+\t.\tgene_id \"G4\"\n";
    ssize_t w = write(fd, gtf, std::string(gtf).size());
    (void)w;
    close(fd);
    ExonIndex idx;
    idx.load(path);
    unlink(path);
    CHECK(idx.stats.exon_lines == 5 && idx.stats.duplicates == 1 && idx.stats.too_short == 1 && idx.stats.inserted == 3);
    const ChrExons* c1 = idx.chr("chr1");
    CHECK(c1 && idx.chr("chr3") == nullptr);
    auto count = [&](const ChrExons* c, int64_t l, int64_t r) { int n = 0; c->for_each_overlap(l, r, [&](const Exon&) { n++; }); return n; };
    CHECK(count(c1, 90, 100) == 0);    // touching the start does not overlap: [90,100) vs [100,200)
    CHECK(count(c1, 90, 101) == 1);
    CHECK(count(c1, 200, 250) == 1);   // [200,250) overlaps G3 [150,400) only; G1 ends at 200
    CHECK(count(c1, 199, 250) == 2);
    CHECK(count(c1, 400, 500) == 0);
    CHECK(count(c1, 1, 1000) == 2);

    // Randomised check of the implicit tree against brute force.
    ChrExons c;
    uint32_t s = 12345;
    auto rnd = [&]() { s = s * 1103515245u + 12345u; return int32_t((s >> 8) % 100000); };
    for (uint32_t i = 0; i < 5000; i++) { int32_t l = rnd(); c.ex.push_back({l, l + 2 + rnd() % 3000, 0, i, 0, '+', {}, {}, {}}); }
    c.build();
    bool ok = true;
    for (int q = 0; q < 2000 && ok; q++) {
        int64_t l = rnd(), r = l + rnd() % 5000;
        int brute = 0;
        for (const Exon& e : c.ex) brute += (e.lend < r && e.rend > l);
        int got = 0;
        int32_t prev_lend = INT32_MIN;
        bool ordered = true;
        c.for_each_overlap(l, r, [&](const Exon& e) { got++; ordered &= e.lend >= prev_lend; prev_lend = e.lend; });
        ok = got == brute && ordered;
    }
    CHECK(ok);
}


static void test_json() {
    std::vector<std::string> ids;
    size_t n = 0;
    CHECK(json_gene_ids("[]", ids, n) && n == 0);
    CHECK(json_gene_ids("[{\"delta\":1,\"gene_id\":\"A^X\",\"exon\":{\"gene\":\"no\",\"lend\":\"5\"}},{\"gene_id\":\"B\\\"q\"}]", ids, n));
    CHECK(n == 2 && ids[0] == "A^X" && ids[1] == "B\"q");
    CHECK(json_gene_ids("[{\"x\":[1,2,{\"gene_id\":\"inner\"}]}]", ids, n) && n == 1 && ids[0].empty());
    CHECK(!json_gene_ids("[{\"gene_id\":\"A\"}", ids, n));
    CHECK(!json_gene_ids(".", ids, n));
    OutBuf o(-1);
    put_json_string(o, sv("a\"b\\c\n\x01", 7));
    CHECK(o.raw() == "\"a\\\"b\\\\c\\n\\u0001\"");
}

static void test_perl_number() {
    CHECK(perl_number(100) == "100");
    CHECK(perl_number(200.0 / 3) == "66.6666666666667");
    CHECK(perl_number(0.5) == "0.5");
}

static void test_pair_table() {
    char dir[] = "/tmp/fsf_test_pairs_XXXXXX";
    CHECK(mkdtemp(dir) != nullptr);
    std::string path = std::string(dir) + "/t.fsf";
    {
        PairTableBuilder b;
        b.put("GENE2", "GENE1", "v21");
        b.put("GENE1", "GENE2", "v12");
        b.put("GENE1", "GENE3", "old");
        b.put("GENE1", "GENE3", "v13");   // a later store replaces the value
        b.write(path, PairTableKind::BlastPairs, "none", 0);
    }
    PairTable t;
    t.open(path, PairTableKind::BlastPairs, dir);
    sv v;
    CHECK(t.size() == 3);
    CHECK(t.find("GENE1", "GENE3", v) && v == "v13");
    CHECK(t.find("GENE2", "GENE1", v) && v == "v21");
    CHECK(!t.find("GENE3", "GENE1", v));
    CHECK(!t.find("GENE9", "GENE1", v));
    unlink(path.c_str());
    rmdir(dir);
}

static void test_options() {
    std::string j, o;
    long cpu = 1;
    bool d = false;
    Options opt;
    opt.str("chimeric-junction|J", &j);
    opt.str("output-filename|O", &o);
    opt.integer("cpu", &cpu);
    opt.flag("d", &d);
    const char* argv[] = {"map", "-J", "in.txt", "--cpu=4", "x", "-dOout.txt"};
    CHECK(opt.parse(6, const_cast<char**>(argv)));
    CHECK(j == "in.txt" && cpu == 4 && d && o == "out.txt");
    CHECK(opt.leftover().size() == 1 && opt.leftover()[0] == "x");
    // Unknown options, and the old STAR-Fusion spellings, are errors (the latter with a hint).
    for (const char* bad : {"--unknown", "--CPU", "--chimeric_junction", "--Chimeric-Junction", "-z"}) {
        Options b;
        long c2 = 1;
        std::string j2;
        b.integer("cpu", &c2);
        b.str("chimeric-junction|J", &j2);
        const char* a[] = {"map", bad, "1"};
        CHECK(!b.parse(3, const_cast<char**>(a)));
    }
    double pct = 10;
    Options o2;
    o2.number("min-alt-pct-junction", &pct);
    const char* a2[] = {"filter", "--min-alt-pct-junction", "7.5"};
    CHECK(o2.parse(3, const_cast<char**>(a2)) && pct == 7.5 && o2.leftover().empty());
    const char* a3[] = {"filter", "--min-alt-pct-junction", "x"};
    CHECK(!o2.parse(3, const_cast<char**>(a3)));
    const char* a4[] = {"filter", "--min-alt-pct-junction"};
    CHECK(!o2.parse(2, const_cast<char**>(a4)));
}

static void test_log_format() {
    CHECK(format_duration(0) == "0.0s");
    CHECK(format_duration(4.14) == "4.1s");
    CHECK(format_duration(59.9) == "59.9s");
    CHECK(format_duration(60) == "1m 00s");
    CHECK(format_duration(362) == "6m 02s");
    CHECK(format_duration(3599.4) == "59m 59s");
    CHECK(format_duration(3780) == "1h 03m");
    CHECK(with_commas(0) == "0");
    CHECK(with_commas(999) == "999");
    CHECK(with_commas(1000) == "1,000");
    CHECK(with_commas(11166553) == "11,166,553");
    CHECK(with_commas(-1234567) == "-1,234,567");
    CHECK(shell_quote("a/b.fq.gz") == "a/b.fq.gz");
    CHECK(shell_quote("x y") == "'x y'");
    CHECK(shell_quote("it's") == "'it'\\''s'");
    CHECK(shell_join({"run", "-O", "my out"}) == "run -O 'my out'");
}

// log_open, note, warn (shown once), log_cmd and run_logged in a scratch folder.
static void test_log_files() {
    char tmpl[] = "/tmp/fsf_log_test.XXXXXX";
    if (!mkdtemp(tmpl)) { CHECK(false); return; }
    const std::string dir = tmpl;
    log_open(dir, "fsf run -J x");
    CHECK(log_is_open() && log_owner());
    note("-plain note\n");
    warn("same warning");
    warn("same warning");
    log_cmd("fsf map -J x", 0, 1.5, "in-process");
    CHECK(run_logged("/bin/sh", "echo child-output; echo 'warning: from a child' >&2") == 0);
    CHECK(run_logged("/bin/sh", "exit 3") == 3);
    auto slurp = [](const std::string& path) {
        std::string t;
        if (FILE* f = std::fopen(path.c_str(), "r")) {
            char buf[4096];
            size_t n;
            while ((n = std::fread(buf, 1, sizeof buf, f)) > 0) t.append(buf, n);
            std::fclose(f);
        }
        return t;
    };
    const std::string log = slurp(dir + "/fsf.log"), cmds = slurp(dir + "/cmds.txt");
    auto count = [](const std::string& t, const std::string& w) {
        size_t n = 0;
        for (size_t at = t.find(w); at != std::string::npos; at = t.find(w, at + 1)) n++;
        return n;
    };
    CHECK(count(log, "-plain note\n") == 1);
    CHECK(count(log, "warning: same warning\n") == 2);   // logged each time, shown once
    CHECK(count(log, "child-output\n") == 1 && count(log, "warning: from a child\n") == 1);
    CHECK(count(cmds, "fsf run -J x\n") == 1);
    CHECK(count(cmds, "in-process\nfsf map -J x\n") == 1);
    CHECK(count(cmds, "\necho child-output; echo 'warning: from a child' >&2\n# exit 0  ") == 1);
    CHECK(count(cmds, "\nexit 3\n# exit 3  ") == 1);
    CHECK(log_tail(1) == "$ exit 3");
    for (const char* f : {"/fsf.log", "/cmds.txt"}) ::unlink((dir + f).c_str());
    ::rmdir(dir.c_str());
}

static void test_map_hits() {
    MapHitScratch sc;
    const char* js = "[{\"delta\":0,\"sense_or_antisense\":\"sense\",\"pt_align\":81996846,\"gene_id\":\"ASPSCR1^ENSG1\","
                     "\"chr\":\"chr17\",\"exon\":{\"lend\":\"5\",\"orient\":\"+\",\"chr\":\"chr17\"},\"pt_exon\":\"6\",\"anchor_length\":30},"
                     "{\"delta\":12,\"sense_or_antisense\":\"antisense\",\"pt_align\":\"49034251\",\"gene_id\":\"T\\\"FE3\","
                     "\"chr\":\"chrX\",\"exon\":{\"orient\":\"-\"},\"anchor_length\":7}]";
    CHECK(json_map_hits(js, sc));
    CHECK(sc.hits.size() == 2);
    CHECK(sc.hits[0].gene_id == "ASPSCR1^ENSG1" && sc.hits[0].pt_align == "81996846" && sc.hits[0].exon_orient == "+");
    CHECK(sc.hits[0].delta == 0 && sc.hits[0].anchor_length == 30 && sc.hits[0].sense == "sense");
    CHECK(sc.hits[1].gene_id == "T\"FE3" && sc.hits[1].pt_align == "49034251" && sc.hits[1].delta == 12);
    CHECK(!json_map_hits("[{\"delta\":1", sc));
}


static void test_sha256() {
    CHECK(sha256_hex("") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
    CHECK(sha256_hex("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    CHECK(sha256_hex("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq") ==
          "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");
    std::string m(1000000, 'a');
    Sha256 h;   // in uneven pieces, across block edges
    for (size_t i = 0; i < m.size(); i += 777) h.update(m.data() + i, std::min<size_t>(777, m.size() - i));
    CHECK(h.hex() == "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");
}

static void test_annot_rule() {
    CHECK(glob_match("IGH*--CRLF2", "IGH--CRLF2"));
    CHECK(glob_match("IGH*--CRLF2", "IGHG1--CRLF2"));
    CHECK(!glob_match("IGH*--CRLF2", "IGHG1--CRLF2X"));
    CHECK(!glob_match("IGH*--CRLF2", "XIGH--CRLF2"));
    CHECK(glob_match("CRLF2--IGH*", "CRLF2--IGHM"));
    CHECK(glob_match("*DUX4*", "IGH--DUX4"));
    CHECK(!glob_match("A*B*C", "AxxBxx"));

    const std::string head = "package AnnotFilterRule;\nuse strict;\nuse warnings;\n";
    const std::string none = "sub examine_fusion_prediction {\n  my ($fusion_result_row) = @_;\n  # comment 'x' \"y\"\n  return(0);\n}\n";
    const std::string exc0 = "sub fusion_has_junction_reads_exception {\n my ($fusion) = @_;\n return(0);\n}\n1; #EOM\n";
    const std::string exc = "sub fusion_has_junction_reads_exception {\n my ($fusion) = @_;\n"
                            " if ($fusion =~ /^IGH.*--CRLF2$/ ||\n $fusion =~ /^CRLF2--IGH/ || $fusion =~ /DUX4/) { return(1); }\n"
                            " return(0);\n}\n1;\n";
    AnnotRule r;
    std::string why;
    CHECK(annot_rule_from_perl(head + none + exc0, r, why));
    CHECK(r.free_pass_tags.empty() && !r.reject_mitochondrial && r.junction_read_exceptions.empty());
    CHECK(annot_rule_from_perl(head + none + exc, r, why));
    CHECK(r.junction_read_exceptions == std::vector<std::string>({"IGH*--CRLF2", "CRLF2--IGH*", "*DUX4*"}));
    CHECK(!annot_rule_from_perl(head + none + "sub fusion_has_junction_reads_exception { my ($fusion) = @_; if ($fusion =~ /^IG[HK]/) { return(1); } return(0); }\n1;", r, why));
    CHECK(why.find("regex") != std::string::npos);
    CHECK(!annot_rule_from_perl(head + "sub examine_fusion_prediction { my ($r) = @_; return(0); }\n" + exc0, r, why));
    // A '#' inside a string is not a comment; whitespace inside strings counts.
    CHECK(normalized_perl("x = '#a b'; # c\n y") == "x='#a b';y");
    CHECK(normalized_perl("my $a = qw(A\n   B);") == "my$a=qw(A B);");

    AnnotRule h;
    h.free_pass_tags = {"Mitelman", "Cosmic"};
    h.red_herring_tags = {"BodyMap", "GTEx_recurrent_StarF2019"};
    h.reject_mitochondrial = h.reject_ig_pairs = true;
    h.reject_name_contains = {"HLA"};
    h.junction_read_exceptions = {"IGH*--CRLF2"};
    CHECK(annot_rule_reject_reason(h, "A--B", "[\"BodyMap\",\"Cosmic\"]", "chrM:1:+", "chr1:2:+") == "");
    CHECK(annot_rule_reject_reason(h, "HLA-A--IGHM", "[\"BodyMap\"]", "chrM:1:+", "chr1:2:+") ==
          "possible red herring as found in: BodyMap; involves a mitochondrial gene; involves HLA gene");
    CHECK(annot_rule_reject_reason(h, "IGK--IGL", "0", "chr2:1:+", "chr22:2:+") == "immunoglobulin gene rearrangement");
    CHECK(annot_rule_reject_reason(h, "IGK--", ".", "chr2:1:+", "chr22:2:+") == "");
    CHECK(annot_rule_reject_reason(AnnotRule(), "HLA-A--IGK", "[\"BodyMap\"]", "chrM:1:+", "chrM:2:+") == "");
    CHECK(annot_rule_junction_exception(h, "IGHG1--CRLF2") && !annot_rule_junction_exception(h, "CRLF2--IGHG1"));

    const std::string text = annot_rule_config_text(h, "/lib/AnnotFilterRule.pm", std::string(64, 'a'));
    AnnotRuleConfig c = parse_annot_rule_config(text, "t.conf");
    CHECK(!c.edited && c.source_sha256 == std::string(64, 'a'));
    CHECK(c.rule.free_pass_tags == h.free_pass_tags && c.rule.red_herring_tags == h.red_herring_tags);
    CHECK(c.rule.reject_mitochondrial && c.rule.reject_ig_pairs && c.rule.reject_name_contains == h.reject_name_contains);
    CHECK(c.rule.junction_read_exceptions == h.junction_read_exceptions);
    std::string edited = text;
    edited.replace(edited.find("BodyMap"), 7, "BodyMap Greger_Normal");
    c = parse_annot_rule_config(edited, "t.conf");
    CHECK(c.edited && c.rule.red_herring_tags.size() == 3);
    c = parse_annot_rule_config("format = 1\nreject_ig_pairs = yes\n", "t.conf");
    CHECK(c.edited && c.rule.reject_ig_pairs && c.rule.free_pass_tags.empty());
    c = parse_annot_rule_config(text + "# a comment after the checksum\n", "t.conf");
    CHECK(!c.edited);
}

int main() {
    test_split();
    test_parse_i64();
    test_cigar();
    test_junction();
    test_gene_id();
    test_intern();
    test_exon_index();
    test_json();
    test_map_hits();
    test_perl_number();
    test_pair_table();
    test_options();
    test_log_format();
    test_sha256();
    test_annot_rule();
    test_log_files();   // last: it opens the log for this process
    std::printf("%d passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
