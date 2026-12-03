#!/usr/bin/env python3
"""End-to-end test: fsf prep-lib and fsf run -J on a slice of the Fusion RM sample.

usage: run_e2e.py --fsf <fsf binary> --work <scratch dir> [--update]

1. Unpacks the small genome library in lib/ into <work>/lib and writes a sparse ref_genome.fa
   from data/genome_windows.tsv.gz (real chromosome sizes and line layout; only the stored
   windows hold sequence, everything else reads back as NUL bytes).
2. Runs fsf prep-lib on it.
3. Runs fsf run -J data/Chimeric.out.junction.gz --examine-coding-effect twice:
     keep: --keep-intermediates --cpu 4   (the step-by-step path; every output is compared)
     mem:  --cpu 1                        (the in-memory path; the final outputs are compared)
4. Compares the outputs with expected/: byte for byte, or by SHA-256 for the files listed in
   expected/SHA256SUMS. Also prints how many of the sample's known breakpoints were found.

--update rewrites expected/ from the keep run. Use it only after a change in behaviour that
was decided on; scripts/make_e2e_fixture.py calls it when it rebuilds the data.
"""
import argparse, difflib, gzip, hashlib, os, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA, LIB, EXPECTED = (os.path.join(HERE, d) for d in ("data", "lib", "expected"))
SUMS = "SHA256SUMS"
# Large outputs (read-to-gene mappings) are checked by SHA-256 instead of stored.
LARGE = tuple("star-fusion.preliminary/star-fusion.junction_breakpts_to_genes.txt" + s for s in ("", ".pass", ".fail"))
FINAL = ("star-fusion.fusion_predictions.tsv", "star-fusion.fusion_predictions.abridged.tsv",
         "star-fusion.fusion_predictions.abridged.coding_effect.tsv")
SKIP = ("cmds.txt", "fsf.log")
LINE_BASES = 60


def build_genome(lib):
    """Sparse ref_genome.fa + .fai: real lengths, 60-base lines, sequence only in the windows."""
    sizes = [l.split("\t")[:2] for l in open(os.path.join(DATA, "chrom_sizes.tsv")) if l.strip()]
    starts, off = {}, 0
    fa_path = os.path.join(lib, "ref_genome.fa")
    with open(fa_path + ".fai", "w") as fai:
        for chrom, n in sizes:
            n, hdr = int(n), len(chrom) + 2
            starts[chrom] = (n, off + hdr)
            fai.write(f"{chrom}\t{n}\t{off + hdr}\t{LINE_BASES}\t{LINE_BASES + 1}\n")
            off += hdr + (n + LINE_BASES - 1) // LINE_BASES * (LINE_BASES + 1)
    with open(fa_path, "wb") as fa:
        fa.truncate(off)
        for chrom, (n, start) in starts.items():
            fa.seek(start - len(chrom) - 2)
            fa.write(f">{chrom}\n".encode())
        with gzip.open(os.path.join(DATA, "genome_windows.tsv.gz"), "rt") as w:
            for line in w:
                chrom, first, seq = line.rstrip("\n").split("\t")
                n, start = starts[chrom]
                pos = int(first) - 1
                while seq:   # write up to the end of the current line, then its newline
                    take = min(len(seq), LINE_BASES - pos % LINE_BASES)
                    fa.seek(start + pos // LINE_BASES * (LINE_BASES + 1) + pos % LINE_BASES)
                    fa.write(seq[:take].encode())
                    pos += take
                    if pos % LINE_BASES == 0 or pos == n:
                        fa.write(b"\n")
                    seq = seq[take:]


def build_lib(fsf, work):
    lib = os.path.join(work, "lib")
    shutil.rmtree(lib, ignore_errors=True)
    os.makedirs(lib)
    for name in sorted(os.listdir(LIB)):
        src = os.path.join(LIB, name)
        # blast_pairs.dat.gz and fusion_annot_lib.gz are gzipped in a CTAT library too.
        if name.endswith(".gz") and name not in ("blast_pairs.dat.gz", "fusion_annot_lib.gz"):
            with gzip.open(src, "rb") as i, open(os.path.join(lib, name[:-3]), "wb") as o:
                shutil.copyfileobj(i, o)
        else:
            shutil.copy(src, lib)
    build_genome(lib)
    run([fsf, "prep-lib", "--genome-lib-dir", lib], os.path.join(work, "prep-lib.out"), work)
    return lib


def run(cmd, log, cwd):
    with open(log, "w") as out:
        rc = subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, cwd=cwd).returncode
    if rc != 0:
        sys.stdout.write(open(log).read())
        sys.exit(f"FAIL: {' '.join(cmd)} exited with {rc} (log: {log})")


def star_stub(work):
    """fsf run checks for STAR and its version even with -J (as STAR-Fusion does); -J never runs it."""
    star = os.path.join(work, "bin", "STAR")
    os.makedirs(os.path.dirname(star), exist_ok=True)
    with open(star, "w") as f:
        f.write("#!/bin/sh\necho 2.7.11b\n")
    os.chmod(star, 0o755)
    return star


def run_fsf(fsf, lib, junction, work, name, extra):
    out = os.path.join(work, name)
    shutil.rmtree(out, ignore_errors=True)
    run([fsf, "run", "--genome-lib-dir", lib, "-J", junction, "-O", out, "--examine-coding-effect",
         "--star-path", star_stub(work)] + extra, out + ".out", work)
    return out


def outputs(out):
    """Relative paths of a run's result files: no logs, checkpoints or symlinks."""
    files = []
    for root, dirs, names in os.walk(out):
        dirs[:] = [d for d in dirs if d != "_starF_checkpoints"]
        for n in names:
            p = os.path.join(root, n)
            if n not in SKIP and not os.path.islink(p):
                files.append(os.path.relpath(p, out))
    return sorted(files)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def expected_sums():
    sums = {}
    for line in open(os.path.join(EXPECTED, SUMS)):
        digest, path = line.rstrip("\n").split("  ", 1)
        sums[path] = digest
    return sums


def show_diff(want, got, rel):
    a = open(want, errors="replace").read().splitlines()
    b = open(got, errors="replace").read().splitlines()
    lines = list(difflib.unified_diff(a, b, "expected/" + rel, rel, n=0, lineterm=""))
    for l in lines[:20]:
        print("    " + l[:200])
    if len(lines) > 20:
        print(f"    ... {len(lines) - 20} more diff lines")


def compare(out, files, label):
    sums = expected_sums()
    bad = 0
    for rel in files:
        got = os.path.join(out, rel)
        if not os.path.isfile(got):
            print(f"  {label}: MISSING {rel}")
            bad += 1
        elif rel in sums:
            if sha256(got) != sums[rel]:
                print(f"  {label}: DIFF {rel} (SHA-256; rebuild locally to see the change)")
                bad += 1
        elif open(got, "rb").read() != open(os.path.join(EXPECTED, rel), "rb").read():
            print(f"  {label}: DIFF {rel}")
            show_diff(os.path.join(EXPECTED, rel), got, rel)
            bad += 1
    return bad


def known_found(out):
    known = [l.rstrip("\n").split("\t") for l in open(os.path.join(DATA, "known_breakpoints.tsv")) if not l.startswith("#")]
    with open(os.path.join(out, "star-fusion.fusion_predictions.abridged.tsv")) as f:
        hdr = next(f).rstrip("\n").split("\t")
        li, ri = hdr.index("LeftBreakpoint"), hdr.index("RightBreakpoint")
        got = {(x[li].rsplit(":", 1)[0], x[ri].rsplit(":", 1)[0]) for x in (l.rstrip("\n").split("\t") for l in f)}
    return sum((k[1], k[2]) in got for k in known), len(known)


def update(out):
    shutil.rmtree(EXPECTED, ignore_errors=True)
    os.makedirs(EXPECTED)
    with open(os.path.join(EXPECTED, SUMS), "w") as sums:
        for rel in outputs(out):
            if rel in LARGE:
                sums.write(f"{sha256(os.path.join(out, rel))}  {rel}\n")
            else:
                os.makedirs(os.path.dirname(os.path.join(EXPECTED, rel)), exist_ok=True)
                shutil.copy(os.path.join(out, rel), os.path.join(EXPECTED, rel))
    print(f"wrote {EXPECTED}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fsf", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--update", action="store_true")
    a = ap.parse_args()
    fsf, work = os.path.abspath(a.fsf), os.path.abspath(a.work)
    os.makedirs(work, exist_ok=True)
    junction = os.path.join(work, "Chimeric.out.junction")
    with gzip.open(os.path.join(DATA, "Chimeric.out.junction.gz"), "rb") as i, open(junction, "wb") as o:
        shutil.copyfileobj(i, o)
    lib = build_lib(fsf, work)

    keep = run_fsf(fsf, lib, junction, work, "keep", ["--keep-intermediates", "--cpu", "4"])
    if a.update:
        update(keep)
        return
    mem = run_fsf(fsf, lib, junction, work, "mem", ["--cpu", "1"])

    want = sorted([p for p in outputs(EXPECTED) if p != SUMS] + list(expected_sums()))
    bad = compare(keep, want, "keep")
    extra = sorted(set(outputs(keep)) - set(want))
    for rel in extra:
        print(f"  keep: UNEXPECTED {rel}")
    bad += len(extra) + compare(mem, FINAL, "mem")
    found, total = known_found(keep)
    print(f"{len(want)} outputs compared (keep), {len(FINAL)} (mem); {found}/{total} known breakpoints found")
    if bad:
        sys.exit(f"FAIL: {bad} difference(s). If the change in behaviour is intended, run with --update and review the diff.")
    print("PASS")


if __name__ == "__main__":
    main()
