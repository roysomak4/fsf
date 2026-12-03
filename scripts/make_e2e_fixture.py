#!/usr/bin/env python3
"""Rebuilds the end-to-end test data in tests/e2e/ from a full sample and a full CTAT library.

usage: scripts/make_e2e_fixture.py --fsf <fsf> --lib <ctat_genome_lib_build_dir> \
           --junction <Chimeric.out.junction> --known <known_breakpoints.tsv> --work <scratch dir> \
           [--prep-dir <fsf prep dir>] [--cap 100] [--base-rate 0.01]

Needs perl with DB_File (to write the two small Berkeley DB tables). Steps:
 1. Runs fsf on the full sample and library, keeping intermediates.
 2. Picks reads: every read that touches a gene of a final call is a candidate. The evidence reads
    of each final call are kept at a rate of min(1, cap / support); the other candidates at
    base-rate. The choice uses crc32 of the read name, so it is repeatable. Reads are renamed
    r0000001, r0000002, ... in file order. The STAR command line is dropped and the # Nreads line
    is scaled by base-rate, so FFPM stays comparable.
 3. Runs fsf on that slice with the full library, then cuts the library down to what the run
    reads: exons, spans, BLAST pairs and alignment coordinates of the genes the reads touch;
    annotations the candidates look up; GTF lines and protein/Pfam entries of the final-call
    genes; and 81-base genome windows around every candidate breakpoint.
 4. Writes expected/ with tests/e2e/run_e2e.py --update, then checks that the small library gives
    the same outputs as the full one (the read-to-gene mapping files may differ in which of two
    tied exons is reported, because the exon index's tie order depends on every exon loaded).
"""
import argparse, gzip, os, re, shutil, subprocess, sys, zlib

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
E2E = os.path.join(ROOT, "tests", "e2e")
PRE = "star-fusion.preliminary"
MAP = os.path.join(PRE, "star-fusion.junction_breakpts_to_genes.txt")
GENE_ID = re.compile(r'"gene_id":"[^"]*\^([^"]+)"')
GENE_NAME_ID = re.compile(r'"gene_id":"([^"]+)"')
GTF_GENE_ID = re.compile(r'gene_id "([^"]*)"')
GTF_TRANSCRIPT_ID = re.compile(r'transcript_id "([^"]*)"')
WINDOW = 40


def fsf_run(a, junction, out):
    shutil.rmtree(out, ignore_errors=True)
    env = dict(os.environ)
    if a.prep_dir:
        env["FSF_PREP_DIR"] = a.prep_dir
    subprocess.run([a.fsf, "run", "--genome-lib-dir", a.lib, "-J", junction, "-O", out, "--cpu", "8",
                    "--examine-coding-effect", "--keep-intermediates"], env=env, check=True,
                   stdout=subprocess.DEVNULL, cwd=a.work)


def rows(path):
    with open(path) as f:
        hdr = next(f).rstrip("\n").split("\t")
        for line in f:
            yield dict(zip(hdr, line.rstrip("\n").split("\t")))


def final_genes(run):
    ids, names = set(), set()
    for r in rows(os.path.join(run, "star-fusion.fusion_predictions.abridged.tsv")):
        for g in (r["LeftGene"], r["RightGene"]):
            name, gid = g.rsplit("^", 1)
            ids.add(gid)
            names.add(name)
    return ids, names


def touched_genes(run):
    """Gene ids every junction read was assigned to, and the reads touching a given id set."""
    ids, by_read = set(), {}
    with open(os.path.join(run, MAP)) as f:
        for line in f:
            found = set(GENE_ID.findall(line))
            ids |= found
            by_read.setdefault(line.split("\t", 10)[9], set()).update(found)
    return ids, by_read


def pick_reads(a, full):
    fin_ids, _ = final_genes(full)
    _, by_read = touched_genes(full)
    rate = {}
    for r in rows(os.path.join(full, "star-fusion.fusion_predictions.tsv")):
        reads = [n for n in r["JunctionReads"].split(",") + r["SpanningFrags"].split(",") if n and n != "."]
        for n in reads:
            rate[n] = max(rate.get(n, 0.0), min(1.0, a.cap / len(reads)))
    for n, genes in by_read.items():
        if genes & fin_ids and n not in rate:
            rate[n] = a.base_rate
    names, kept = {}, 0
    out = os.path.join(a.work, "Chimeric.out.junction")
    with open(a.junction) as f, open(out, "w") as o:
        for line in f:
            if line.startswith("chr_donorA"):
                o.write(line)
            elif line.startswith("# Nreads"):
                x = dict(kv.split(" ") for kv in line[2:].rstrip("\n").split("\t"))
                scaled = [round(int(x[k]) * a.base_rate) for k in ("Nreads", "NreadsUnique", "NreadsMulti")]
                o.write("# STAR (command line removed)\n# Nreads %d\tNreadsUnique %d\tNreadsMulti %d\n" % tuple(scaled))
            elif not line.startswith("#"):
                x = line.split("\t")
                r = rate.get(x[9])
                if r and zlib.crc32(x[9].encode()) < int(r * 2**32):
                    x[9] = names.setdefault(x[9], "r%07d" % (len(names) + 1))
                    o.write("\t".join(x))
                    kept += 1
    print(f"slice: {kept} junction lines, {len(names)} reads", file=sys.stderr)
    return out


def gz_write(name, lines):
    with gzip.GzipFile(os.path.join(E2E, "lib", name + ".gz"), "wb", compresslevel=9, mtime=0) as o:
        for l in lines:
            o.write(l.encode())


def filtered(path, keep, opener=open):
    with opener(path, "rt") as f:
        for line in f:
            if keep(line):
                yield line


def cut_library(a, run):
    lib, out = a.lib, os.path.join(E2E, "lib")
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    ids, _ = touched_genes(run)
    fin_ids, fin_names = final_genes(run)
    names = set()
    spans = []
    for line in open(os.path.join(lib, "ref_annot.gtf.gene_spans")):
        x = line.rstrip("\n").split("\t")
        if x[0] in ids:
            spans.append(line)
            names.add(x[5] if len(x) > 5 and x[5] not in ("", "0", ".") else x[0])
    gz_write("ref_annot.gtf.gene_spans", spans)

    def gene_of(line):
        m = GTF_GENE_ID.search(line)
        return m.group(1).rsplit("^", 1)[-1] if m else None

    transcripts = set()

    def final_gtf(line):
        if gene_of(line) in fin_ids:
            t = GTF_TRANSCRIPT_ID.search(line)
            if t:
                transcripts.add(t.group(1))
            return True
        return False

    gz_write("ref_annot.gtf", filtered(os.path.join(lib, "ref_annot.gtf"), final_gtf))
    gz_write("ref_annot.gtf.mini.sortu", filtered(os.path.join(lib, "ref_annot.gtf.mini.sortu"), lambda l: gene_of(l) in ids))
    pair = lambda l: (lambda x: x[0] in names and x[2] in names)(l.split("\t", 3))
    # The multimap filter looks up alignment coordinates for each left-gene x right-gene pair of a
    # junction line (columns 22 and 23 of the read-to-gene mapping), by gene name.
    linked = set()
    with open(os.path.join(run, MAP)) as f:
        for line in f:
            x = line.rstrip("\n").split("\t")
            left = {g.rsplit("^", 1)[0] for g in GENE_NAME_ID.findall(x[21])} if len(x) > 21 else set()
            right = {g.rsplit("^", 1)[0] for g in GENE_NAME_ID.findall(x[22])} if len(x) > 22 else set()
            linked.update((min(l, r), max(l, r)) for l in left for r in right)
    gz_write("trans.blast.align_coords.align_coords.dat",
             filtered(os.path.join(lib, "trans.blast.align_coords.align_coords.dat"),
                      lambda l: (lambda x: (min(x[0], x[2]), max(x[0], x[2])) in linked)(l.split("\t", 3))))
    with gzip.GzipFile(os.path.join(out, "blast_pairs.dat.gz"), "wb", compresslevel=9, mtime=0) as o:
        for l in filtered(os.path.join(lib, "blast_pairs.dat.gz"), lambda l: l.startswith("#") or pair(l), gzip.open):
            o.write(l.encode())

    # FusionAnnotator looks up each gene of a candidate's name, and each left--right pair.
    cand = list(rows(os.path.join(run, PRE, "star-fusion.fusion_candidates.preliminary")))
    keys = set()
    for r in cand:
        parts = re.split(r"--|::", r["#FusionName"].rsplit("|", 1)[-1])
        left, right = parts[0].split(","), (parts[1].split(",") if len(parts) > 1 else [])
        keys.update(left + right)
        keys.update(f"{x}--{y}" for x in left for y in right)
    with gzip.GzipFile(os.path.join(out, "fusion_annot_lib.gz"), "wb", compresslevel=9, mtime=0) as o:
        for l in filtered(os.path.join(lib, "fusion_annot_lib.gz"), lambda l: l.split("\t", 1)[0] in keys, gzip.open):
            o.write(l.encode())

    perl = r'''
use DB_File; use Fcntl;
my ($src, $dst, $keys) = @ARGV;
tie my %s, "DB_File", $src, O_RDONLY, 0444, $DB_BTREE or die "$src: $!";
unlink $dst; tie my %d, "DB_File", $dst, O_RDWR|O_CREAT, 0644, $DB_BTREE or die "$dst: $!";
open my $k, "<", $keys or die;
while (<$k>) { chomp; $d{$_} = $s{$_} if exists $s{$_} }
untie %d;
'''
    for db, wanted in (("ref_annot.prot_info.dbm", fin_names | fin_ids), ("pfam_domains.dbm", transcripts)):
        keyfile, tmp = os.path.join(a.work, "keys.txt"), os.path.join(a.work, db)
        open(keyfile, "w").write("".join(k + "\n" for k in sorted(wanted)))
        subprocess.run(["perl", "-e", perl, os.path.join(lib, db), tmp, keyfile], check=True)
        with open(tmp, "rb") as i, gzip.GzipFile(os.path.join(out, db + ".gz"), "wb", compresslevel=9, mtime=0) as o:
            shutil.copyfileobj(i, o)
    shutil.copyfile(os.path.join(lib, "AnnotFilterRule.pm"), os.path.join(out, "AnnotFilterRule.pm"))

    # Genome: 81-base windows around every candidate breakpoint (splice-info reads 17 of them).
    fai = {}
    for line in open(os.path.join(lib, "ref_genome.fa.fai")):
        c, n, off, lb, lw = line.split("\t")[:5]
        fai[c] = tuple(int(v) for v in (n, off, lb, lw))
    wins = set()
    for r in cand:
        for bp in (r["LeftBreakpoint"], r["RightBreakpoint"]):
            c, pos = bp.split(":")[:2]
            wins.add((c, max(1, int(pos) - WINDOW), min(fai[c][0], int(pos) + WINDOW)))
    with open(os.path.join(lib, "ref_genome.fa"), "rb") as fa, \
         gzip.GzipFile(os.path.join(E2E, "data", "genome_windows.tsv.gz"), "wb", compresslevel=9, mtime=0) as o:
        for c, s, e in sorted(wins):
            n, off, lb, lw = fai[c]
            first = off + (s - 1) // lb * lw + (s - 1) % lb
            last = off + (e - 1) // lb * lw + (e - 1) % lb
            fa.seek(first)
            seq = fa.read(last - first + 1).replace(b"\n", b"").decode()
            o.write(f"{c}\t{s}\t{seq}\n".encode())
    chroms = sorted({c for c, _, _ in wins}, key=lambda c: fai[c][1])
    with open(os.path.join(E2E, "data", "chrom_sizes.tsv"), "w") as o:
        for c in chroms:
            o.write(f"{c}\t{fai[c][0]}\n")
    print(f"library: {len(ids)} genes, {len(fin_ids)} in final calls, {len(wins)} genome windows", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for opt in ("--fsf", "--lib", "--junction", "--known", "--work"):
        ap.add_argument(opt, required=True)
    ap.add_argument("--prep-dir", help="fsf prep dir of --lib (default: <lib>/fsf_prep)")
    ap.add_argument("--cap", type=int, default=100)
    ap.add_argument("--base-rate", type=float, default=0.01)
    a = ap.parse_args()
    a.fsf, a.lib, a.work = (os.path.abspath(p) for p in (a.fsf, a.lib, a.work))
    os.makedirs(a.work, exist_ok=True)
    os.makedirs(os.path.join(E2E, "data"), exist_ok=True)

    full = os.path.join(a.work, "full")
    fsf_run(a, os.path.abspath(a.junction), full)
    junction = pick_reads(a, full)
    with open(junction, "rb") as i, gzip.GzipFile(os.path.join(E2E, "data", "Chimeric.out.junction.gz"), "wb",
                                                 compresslevel=9, mtime=0) as o:
        shutil.copyfileobj(i, o)
    with open(a.known) as i, open(os.path.join(E2E, "data", "known_breakpoints.tsv"), "w") as o:
        for line in i:
            o.write("\t".join(line.split()) + "\n" if line.startswith("#") else line)

    sliced = os.path.join(a.work, "slice_full_lib")
    fsf_run(a, junction, sliced)
    cut_library(a, sliced)

    test = os.path.join(a.work, "e2e")
    subprocess.run([sys.executable, os.path.join(E2E, "run_e2e.py"), "--fsf", a.fsf, "--work", test, "--update"], check=True)
    # The small library must give what the full one gives.
    small = os.path.join(test, "keep")
    bad = []
    for root, _, files in os.walk(sliced):
        for n in files:
            p = os.path.join(root, n)
            rel = os.path.relpath(p, sliced)
            if n in ("cmds.txt", "fsf.log") or "_starF_checkpoints" in rel or os.path.islink(p):
                continue
            if not os.path.isfile(os.path.join(small, rel)) or open(p, "rb").read() != open(os.path.join(small, rel), "rb").read():
                bad.append(rel)
    tie_only = [r for r in bad if r.startswith(MAP)]
    other = [r for r in bad if not r.startswith(MAP)]
    print(f"small vs full library: {len(bad)} file(s) differ ({len(tie_only)} read-to-gene mapping files)", file=sys.stderr)
    if other:
        sys.exit("FAIL: small library changes: " + ", ".join(other))


if __name__ == "__main__":
    main()
