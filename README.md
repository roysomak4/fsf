# fsf: STAR-Fusion and FusionInspector in C++

`fsf` is a C++20 rewrite of [STAR-Fusion](https://github.com/STAR-Fusion/STAR-Fusion) **v1.15.1**, including its FusionInspector step and HTML report, as one static binary.

- **Drop-in.** `fsf run` takes STAR-Fusion's command-line options and writes the same output files. STAR is the only other program it needs; Perl, Python, samtools, bgzip and tabix are not used.
- **Same results.** Given the same STAR output, `fsf` reproduces the Perl pipeline file for file. That includes the STAR-Fusion tables, the evidence reads and FusionInspector's whole output folder, HTML report included. A few lists that the Perl writes in random (hash) order are compared as sets. See [Performance and validation](#performance-and-validation).
- **Faster.** On the Fusion RM sample (11.2 M read pairs, 16 threads), FASTQ to calls takes 444 s against 923 s for the Perl pipeline. STAR's alignment is about 400 s of each run; everything after STAR takes 40 s instead of 520 s.

Contents: [Quick start with Docker](#quick-start-with-docker) · [Running your samples](#running-your-samples) · [Installing without Docker](#installing-without-docker) · [Reference](#reference) · [Performance and validation](#performance-and-validation) · [For developers](#for-developers) · [Licence](#licence)

---

## Quick start with Docker

These steps take a new Linux server to its first fusion calls. Follow them in order.

### 1. Check the server

| Need | Why |
| --- | --- |
| Linux, x86-64 or arm64 | `fsf` and STAR are static Linux binaries. |
| **48 GB of RAM or more** (64 GB is comfortable) | STAR loads a 29 GB genome index; a run peaks at about 33 GB. |
| **About 100 GB of free disk** for the setup | 33.5 GB to download the genome library, 48 GB once unpacked, 3 GB of `fsf` tables. You can delete the download afterwards. |
| Docker | To build and run the image. Install it from [docs.docker.com](https://docs.docker.com/engine/install/). |

On x86-64, check whether the CPU has AVX2. Most servers from 2015 on do:

```bash
grep -q avx2 /proc/cpuinfo && echo "AVX2: yes, build the default image" || echo "AVX2: no, build with X86_LEVEL=v2"
```

### 2. Build the image

```bash
git clone <this repository> fsf && cd fsf
docker build -f docker/fsf.Dockerfile -t fsf:latest .
# CPUs without AVX2 (older Xeons such as E5-2690 v2):
#   docker build -f docker/fsf.Dockerfile --build-arg X86_LEVEL=v2 -t fsf:latest .
docker run --rm fsf:latest fsf --version
docker run --rm fsf:latest STAR --version
```

The image is Ubuntu 24.04 with static builds of `fsf` and STAR. STAR comes from [roysomak4/STAR](https://github.com/roysomak4/STAR) (branch `master`, pinned commit in the Dockerfile): STAR 2.7.11b with performance changes that cut STAR's time by about a quarter with the same alignments. `STAR --version` still prints 2.7.11b; the commit is in `/usr/share/doc/star/STAR_COMMIT`. Both programs are compiled from source for the chosen CPU level, in separate build stages. The image is about 160 MB, and building it takes a few minutes. On an arm64 server the same command builds an arm64 image.

#### One image for amd64 and arm64 (registry)

To push one tag that works on both architectures, build a multi-arch image with `docker buildx`. Docker then pulls the right variant on each server, so the `docker run` commands below stay the same everywhere. The Dockerfile reads the target architecture from buildx (`TARGETARCH`), so it needs no changes. The amd64 variant is built for `X86_LEVEL=v3` (AVX2). Servers without AVX2 need their own tag (see the end of this section).

First log in to your registry (`docker login <registry>`). Then use one of two methods.

**A. Native build on each architecture, then merge (recommended).** Each server compiles its own variant at full speed, and the final command joins them under one tag. You need one amd64 server and one arm64 server, each with a clone of this repository:

```bash
# on the amd64 server
docker buildx build -f docker/fsf.Dockerfile --platform linux/amd64 \
    -t <registry>/fsf:1.0-amd64 --push .
# on the arm64 server
docker buildx build -f docker/fsf.Dockerfile --platform linux/arm64 \
    -t <registry>/fsf:1.0-arm64 --push .
# on either server: one tag pointing to both
docker buildx imagetools create -t <registry>/fsf:1.0 -t <registry>/fsf:latest \
    <registry>/fsf:1.0-amd64 <registry>/fsf:1.0-arm64
docker buildx imagetools inspect <registry>/fsf:1.0     # lists linux/amd64 and linux/arm64
```

**B. Both architectures from one server, using QEMU emulation.** This is simpler, but the other architecture's half runs under emulation and compiling STAR and `fsf` that way can take an hour or more. Install the emulators once; this needs root and registers them with the host kernel until the next reboot. Then create a builder that can produce multi-arch images:

```bash
docker run --privileged --rm tonistiigi/binfmt --install all
docker buildx create --name fsf-multi --driver docker-container --use
docker buildx build -f docker/fsf.Dockerfile --platform linux/amd64,linux/arm64 \
    -t <registry>/fsf:1.0 -t <registry>/fsf:latest --push .
```

The default `docker` builder can't hold a multi-arch image, so `--push` sends the result straight to the registry. To test one variant locally, build it with `--platform linux/arm64 --load` (one platform only).

**Servers and CPUs.** Pull the image with `docker pull <registry>/fsf:1.0` and use `<registry>/fsf:1.0` in place of `fsf:latest` in the commands below. To check which variant a server got, run `docker run --rm <registry>/fsf:1.0 uname -m` (`x86_64` or `aarch64`). x86 servers without AVX2 (see step 1) can't run the v3 variant. Give them a separate amd64-only tag built with `--build-arg X86_LEVEL=v2`, for example `<registry>/fsf:1.0-v2`, using method A's first command.

### 3. Download the genome library

`fsf` uses the CTAT genome library that STAR-Fusion uses: the genome, its STAR index, gene annotations and the fusion annotation databases. Use the GRCh38 GENCODE v37 "plug-n-play" library. It is the newest one Broad provides for STAR-Fusion and the one `fsf` was validated with. The commands below put it in `/data/ref`; any folder works.

```bash
mkdir -p /data/ref && cd /data/ref
URL=https://data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB
wget $URL/GRCh38_gencode_v44_CTAT_lib_Oct292023.plug-n-play.tar.gz          # 36 GB
tar xzf GRCh38_gencode_v44_CTAT_lib_Oct292023.plug-n-play.tar.gz            # 48 GB; takes a while
rm GRCh38_gencode_v44_CTAT_lib_Oct292023.plug-n-play.tar.gz                 # optional
```

The library is the folder `ctat_genome_lib_build_dir` inside the unpacked folder. That is what `--genome-lib-dir` points to. Keep its path in a variable for the next steps:

```bash
export CTAT_LIB=/<path-to-ref>/GRCh38_gencode_v44_CTAT_lib_Oct292023.plug-n-play.tar.gz/ctat_genome_lib_build_dir
ls $CTAT_LIB/ref_genome.fa.star.idx/SA    # should exist
```

### 4. Build the fsf tables (once per library)

The original STAR-Fusion reads some of the library's databases through Perl modules. `fsf` reads them from tables it builds once. This takes about half a minute (the tables are built in parallel) and writes 3 GB:

```bash
mkdir -p $CTAT_LIB/fsf_prep
# without container
fsf prep-lib --genome-lib-dir $CTAT_LIB --out-dir $CTAT_LIB/fsf_prep
# using docker container
docker run --rm -u $(id -u):$(id -g) \
    -v $CTAT_LIB:/ref:ro -v $CTAT_LIB/fsf_prep:/ref_prep \
    fsf:latest fsf prep-lib --genome-lib-dir /ref --out-dir /ref_prep
```

On a terminal, `prep-lib` shows a line per table with a spinner and elapsed time, and a green check when the table is done; its details go to `prep-lib.log` in the tables' folder. Docker gives it a terminal only with `-t` (`docker run --rm -t ...`); add it when you watch the run, not when the output goes to a log, which then gets plain lines. `NO_COLOR=1` turns colour off.

Every later run finds these tables through the `FSF_PREP_DIR` environment variable. Rebuild them if you change the library. If a library file they were built from has changed size, `fsf` stops and asks you to run `fsf prep-lib` again.

> If the library folder is writable, you can skip `--out-dir` and `FSF_PREP_DIR`: `fsf prep-lib --genome-lib-dir <lib>` writes the tables to `<lib>/fsf_prep`, where `fsf` looks by default.

#### The annotation filter rule

The library's `AnnotFilterRule.pm` decides which fusions the annotation filter removes (for example, fusions also seen in normal tissue) and which may pass without junction reads. It is Perl code, which `fsf` can't run, so `fsf prep-lib` translates it into `annot_filter_rule.conf` in the same folder as the tables, and every run reads only that file. Open it to see what the rule does: the free-pass and red-herring tags, the chrM, HLA and immunoglobulin checks, and the junction-read exceptions.

- **New CTAT release:** rerun `fsf prep-lib` (or just `fsf prep-lib --genome-lib-dir <lib> --out-dir <dir> --only annot_rule`, which takes a second). New tags and exception patterns are picked up from the file, with no change to `fsf`.
- **Stale file:** the config records the SHA-256 of the `.pm` it was made from. If the library's rule has changed since, `fsf run` stops and asks you to rerun `prep-lib`.
- **Your own rule:** you can edit the config. `fsf` notes on each run that it is hand-edited, and `prep-lib` keeps it rather than replacing it (`--force` replaces it).
- **A rule `prep-lib` can't translate** (new logic, not just new lists): `prep-lib` writes `annot_filter_rule.conf.draft`, which rejects nothing, and says why. Set the draft to what the Perl rule does and rename it to `annot_filter_rule.conf`.

### 5. Test run

STAR-Fusion's own test reads (about 250 KB per file) make a quick end-to-end check:

```bash
mkdir -p /data/fsf_test && cd /data/fsf_test
for f in reads_1.fq.gz reads_2.fq.gz; do
    wget https://raw.githubusercontent.com/STAR-Fusion/STAR-Fusion/STAR-Fusion-v1.15.1/testing/$f
done
docker run --rm -u $(id -u):$(id -g) \
    -v $CTAT_LIB:/ref:ro -v /data/ref/fsf_prep:/ref_prep:ro -e FSF_PREP_DIR=/ref_prep \
    -v $PWD:/data -w /data \
    fsf:latest fsf run --left-fq reads_1.fq.gz --right-fq reads_2.fq.gz --genome-lib-dir /ref \
        --cpu 8 -O out --fusion-inspector inspect --examine-coding-effect
```

This takes about 5 minutes, almost all of it STAR loading its index. Afterwards:

- `out/star-fusion.fusion_predictions.abridged.tsv` lists about 30 fusions, starting with THRA--THRA1/BTR, RPS6KB1--SNF8, TOB1--SYNRG, ACACA--STAC2 and VAPB--IKZF3. These are the known fusions in the test reads (from the BT474 and MCF7 cell lines).
- `out/FusionInspector-inspect/finspector.fusion_inspector_web.html` is the report. Open it in a browser.

---

## Running your samples

Use the same command, with your own FASTQs and output folder:

```bash
docker run --rm -u $(id -u):$(id -g) \
    -v $CTAT_LIB:/ref:ro -v /data/ref/fsf_prep:/ref_prep:ro -e FSF_PREP_DIR=/ref_prep \
    -v /path/to/sample:/data -w /data \
    fsf:latest fsf run --left-fq sample_R1.fastq.gz --right-fq sample_R2.fastq.gz \
        --genome-lib-dir /ref --cpu 16 -O StarFusionOut \
        --fusion-inspector inspect --examine-coding-effect
```

- **Options.** `fsf run --help` lists them. They are STAR-Fusion v1.15.1's options, spelled in lower case with dashes: `--left_fq` is `--left-fq`, `--genome_lib_dir` is `--genome-lib-dir`, `--CPU` is `--cpu`, `--FusionInspector` is `--fusion-inspector`, `--STAR_max_mate_dist` is `--star-max-mate-dist`. The old spellings are errors that name the new one (`error: unknown option --genome_lib_dir (use --genome-lib-dir)`), as are unknown options. If you are moving from STAR-Fusion **v1.11** or older, also drop `--STAR_onepass`: one-pass alignment is now the default, so results don't change.
- **What it prints.** One line per step with its time, warnings and errors, and the output file at the end:
  ```
  fsf 1.0.0 (STAR-Fusion 1.15.1)  sample FusionRM  16 CPUs
    STAR alignment     6m 02s
    fusion calling       4.1s   53 fusions from 11,166,553 fragments
    coding effect        0.2s
    evidence reads       3.0s
    FusionInspector      9.5s   49 fusions
  done in 6m 19s -> /data/StarFusionOut/star-fusion.fusion_predictions.abridged.coding_effect.tsv
    commands: cmds.txt   log: fsf.log
  ```

  Every command it ran (STAR, FusionInspector's steps) is in `cmds.txt` in the `-O` folder, with its time and exit status; everything else (STAR's messages, step details) is in `fsf.log`. When a step fails, `fsf` prints the error and the last lines of that step's output. `--sample-name` sets the name in the first line (default: from the R1 FASTQ's name).
- **Read trimming** is not part of STAR-Fusion. If your pipeline trims reads (for example with fastp), do that first, as before.
- **Starting from a STAR junction file.** If you already have STAR's `Chimeric.out.junction`, use `-J Chimeric.out.junction` and STAR is skipped. Add the FASTQs as well if you want the evidence reads or FusionInspector.
- **Several samples at once.** Each run loads its own copy of the 29 GB STAR index, so plan for 33 GB of RAM per concurrent run.
- **Resuming.** Each step leaves a checkpoint in the output folder (`_starF_checkpoints/`, and `FusionInspector-inspect/chckpts_dir/`). Run the same command again after a failure and it continues where it stopped.

### Output files

In the `-O` folder, as STAR-Fusion writes them:

| File | Contents |
| --- | --- |
| `star-fusion.fusion_predictions.tsv` | Fusion calls with their supporting read names |
| `star-fusion.fusion_predictions.abridged.tsv` | The same without the read names |
| `star-fusion.fusion_predictions.abridged.coding_effect.tsv` | With the predicted coding effect (`--examine-coding-effect`) |
| `star-fusion.fusion_evidence_reads_{1,2}.fq` | The reads supporting the calls (`--fusion-inspector`, `--extract-fusion-reads`) |
| `FusionInspector-inspect/finspector.FusionInspector.fusions.abridged.tsv` | FusionInspector's calls, from reads realigned to the fusion contigs |
| `FusionInspector-inspect/finspector.fusion_inspector_web.html` | Interactive report (IGV.js); open in a browser |
| `Aligned.out.bam`, `Chimeric.out.junction`, `Log.final.out`, `SJ.out.tab` | STAR's outputs |
| `cmds.txt`, `fsf.log` | The commands run, and the run's details (see above) |

---

## Installing without Docker

You need the `fsf` binary, STAR on the `PATH`, the genome library (step 3 above) and the `fsf` tables (step 4).

**1. Get `fsf`.** Build the three static binaries with Docker on any machine, then copy the one you need to the server:

```bash
scripts/build_dist.sh
# dist/fsf-linux-amd64-v3   x86-64 with AVX2 (AMD EPYC, Intel since Haswell)
# dist/fsf-linux-amd64-v2   older x86-64 without AVX2
# dist/fsf-linux-arm64      arm64
# dist/SHA256SUMS
sudo install -m 0755 dist/fsf-linux-amd64-v3 /usr/local/bin/fsf
```

Or build natively on the server. On Ubuntu 24.04:

```bash
sudo apt-get install -y g++ cmake make git
cmake --preset release-amd64-v3 && cmake --build --preset release-amd64-v3    # or release-amd64-v2, release-arm64
sudo install -m 0755 build/release-amd64-v3/fsf /usr/local/bin/fsf
```

Each amd64 binary checks the CPU when it starts and stops with a message if an instruction set it needs is missing.

**2. Install STAR 2.7.8a or newer.** On x86-64 with AVX2, the official static binary works:

```bash
wget https://github.com/alexdobin/STAR/releases/download/2.7.11b/STAR_2.7.11b.zip
unzip STAR_2.7.11b.zip && sudo install -m 0755 STAR_2.7.11b/Linux_x86_64_static/STAR /usr/local/bin/STAR
```

Without AVX2, or on arm64, or for the faster STAR the Docker image uses, compile it as the Dockerfile does:

```bash
sudo apt-get install -y g++ make git xxd zlib1g-dev
git clone https://github.com/roysomak4/STAR.git && git -C STAR checkout e3d23ca92798eeb7d066202fe082b651f7503094
make -C STAR/source -j STARstatic CXXFLAGS_SIMD="-mavx2"   # no AVX2: CXXFLAGS_SIMD="-msse4.2"; arm64: CXXFLAGS_SIMD=""
sudo install -m 0755 STAR/source/STAR /usr/local/bin/STAR
```

**3. Build the tables and run:**

```bash
fsf prep-lib --genome-lib-dir $CTAT_LIB --out-dir /data/ref/fsf_prep
export FSF_PREP_DIR=/data/ref/fsf_prep
fsf run --left-fq R1.fq.gz --right-fq R2.fq.gz --genome-lib-dir $CTAT_LIB --cpu 16 -O out \
    --fusion-inspector inspect --examine-coding-effect
```

---

## Reference

### Environment variables

| Variable | Meaning |
| --- | --- |
| `FSF_PREP_DIR` | Folder of the tables from `fsf prep-lib`. Default: `<genome_lib_dir>/fsf_prep`. |
| `CTAT_GENOME_LIB` | Default for `--genome-lib-dir`, as in STAR-Fusion. |
| `FSF_FUSIONINSPECTOR` | Path to the original FusionInspector script, to run it instead of the built-in one (for comparisons). |
| `FSF_MEMSTAT=1` | Prints time and memory for each `fsf run` step. |

### FusionInspector

Both modes run `fsf inspect`, the built-in FusionInspector, and write the same files and HTML report as FusionInspector 2.10.0:

- `--fusion-inspector inspect` realigns the evidence reads to the fusion contigs (seconds). Output: `FusionInspector-inspect/`.
- `--fusion-inspector validate` aligns all reads to the genome with the fusion contigs added, so it also finds evidence the first pass missed and reports `FFPM`. It is a second STAR run over every read and needs the library's STAR index and STAR's memory again. Output: `FusionInspector-validate/`.

`fsf inspect` can also be run on its own with FusionInspector's options (`fsf inspect --help`). FusionInspector's Trinity, samples-file and COSMIC-like options are not built in; to use them, install the original FusionInspector and point `FSF_FUSIONINSPECTOR` (or `--fusion-inspector-path`) at its `FusionInspector` script.

### Not supported

`fsf run` stops with a message for `--samples-file` (single-cell), `--denovo-reconstruct` (Trinity) and `--devel-star`. The library's `AnnotFilterRule.pm` is applied through the config `fsf prep-lib` makes from it (see "The annotation filter rule" above); a rule beyond what the config can express needs a change to `fsf`.

### Other commands

`fsf --help` lists every command. Besides `run`, `inspect` and `prep-lib`, each stage of the pipeline is a command of its own, as a drop-in for the original script (for example `fsf filter` for `STAR-Fusion.filter`, `fsf fi-html` for igv-reports' `create_report`). They are mostly useful for checking one stage at a time.

---

## Performance and validation

### Speed

The Fusion RM sample is RNA from the [Anchor Molecular Multiplexed RNA Fusion Panel](https://anchormolecular.com/catalog-products/liquid-biopsy-and-oncology/rna-fusion-control/), a reference material with 50 known fusions (51 breakpoint entries), sequenced to 11.2 M read pairs after fastp. Times are wall clock against STAR-Fusion v1.15.1 (Perl) on the same arm64 machine, 8 threads unless noted.

| Step | STAR-Fusion v1.15.1 (Perl) | fsf | Speed-up |
| --- | --- | --- | --- |
| Map chimeric reads to genes | 142 s, 6.5 GB | 1.9 s, 0.24 GB | 75× |
| Multimap filter | 53 s, 0.08 GB | 2.0 s, 0.57 GB | 26× |
| Fusion prediction | 12.0 s, 0.4 GB | 2.1 s, 0.14 GB | 5.7× |
| Filters (EM, BLAST, promiscuity) | 7.7 s, 0.5 GB | 1.0 s, 0.32 GB | 7.7× |
| Whole pipeline from `Chimeric.out.junction` | 213 s, 6.6 GB | 3.7 s, 1.05 GB | 57× |
| FASTQs to calls with FusionInspector, 16 threads | 923 s | 444 s | 2.1× |

In the last row STAR's alignment is about 400 s of each run; everything after STAR takes 40 s in fsf against about 520 s in the Perl and Python pipeline. On a small control sample (139 k read pairs, from Arriba's test data), the whole run with FusionInspector from the junction file takes 10.4 s against 35.9 s. FusionInspector's validate mode, which realigns all reads with STAR, takes under 800 s against 1,376 s on the Fusion RM sample; STAR is about 675 s of that.

The Docker image builds STAR from [roysomak4/STAR](https://github.com/roysomak4/STAR), STAR 2.7.11b with performance changes. On the Fusion RM sample (arm64, 12 threads) it cuts STAR's time by 26% (2m 02s against 2m 44s) and the whole `fsf run` by 22%, with the same alignments and the same calls.

On x86-64 servers with AVX2, at 16 threads, a sample takes about 6 minutes from FASTQs to FusionInspector's report (8 minutes at 8 threads). The full validation set of 15 samples, run 7 at a time at 8 threads each, finishes in 21.5 minutes. Before the rewrite, STAR-Fusion v1.11.0 took 231.5 minutes for the Fusion RM sample alone.

### How results were checked

Each stage was ported one at a time and compared with the v1.15.1 Perl or Python program it replaces, on the same input, before the next stage started:

- **Byte for byte** wherever the original's output order is defined. Given the same `Chimeric.out.junction`, `fsf run` reproduces all 26 STAR-Fusion files (22 byte-identical, 4 identical as sets) and all 124 files of FusionInspector's output folder, HTML report included. The evidence FASTQs are byte-identical.
- **As sets** where the original's order comes from Perl hash order or Python set order, which changes from run to run. fsf uses a fixed, documented order in those places (for example, first-seen order or GTF order), and ties in sorts are broken by a written rule.
- **At printed precision** for EM read estimates and FFPM.
- **Calls.** From FASTQs, fsf and the Perl pipeline call the same 53 fusions with the same breakpoints on the Fusion RM sample. Both find the same 46 of the 51 known breakpoints; the other 5 are excluded by STAR-Fusion's own rules (intragenic events, paralog filtering, minimum isoform support). FusionInspector calls the same 49 fusions in both.

Two runs of multithreaded STAR write `Chimeric.out.junction` in different orders, and STAR-Fusion's duplicate removal keeps the first read it sees. Read counts can therefore differ by a few reads between any two runs, with the Perl pipeline as with fsf. Comparisons start from the same STAR output for that reason.

**Intended differences from STAR-Fusion v1.15.1:**

- Options are lower case with dashes (`--genome-lib-dir`, `--cpu`); the old spellings are rejected with a hint.
- A thread boundary falling inside a junction file's first column could make STAR-Fusion's mapping step read part of a line as a line of its own and drop a read's support, depending on `--CPU`. fsf assigns each line to one thread, so its output is the same at every thread count and equals the Perl's at `--CPU 1`.
- Where the Perl picks between tied gene loci in hash order, fsf takes the first locus in GTF order.
- The HTML report's embedded gzip data carry no timestamp, and its BAM slices keep the input BAM's header.
- With `-J` and without `--fusion-inspector`, fsf doesn't need STAR. STAR-Fusion looks for STAR and checks its version in every run.

## For developers

### Build

```bash
cmake --preset release-arm64 && cmake --build --preset release-arm64   # or release-amd64-v3 / -v2
ctest --preset release-arm64
cmake --preset debug-arm64 && cmake --build --preset debug-arm64       # AddressSanitizer + UBSan
scripts/build_dist.sh                                                  # all three static release binaries, in docker/build.Dockerfile
```

Requirements: GCC 13 or newer and CMake 3.25 or newer. Everything else is vendored. Rebuilding a commit in the build container gives byte-identical binaries.

### Layout

| Path | Contents |
| --- | --- |
| `src/cli/` | `fsf` entry point, command table, start-up CPU check |
| `src/core/` | Shared code: memory-mapped input, Perl-compatible parsing, exon interval index, pair tables, Berkeley DB reader, annotation rule config, JSON, FASTA index, buffered output, `prep-lib`'s status lines |
| `src/stages/` | `run.cpp` (the STAR-Fusion driver) and the STAR-Fusion stages; `inspect.cpp` (the FusionInspector driver) and its steps (`fi_contigs`, `fi_star`, `fi_reads`, `fi_calls`, `fi_tracks`, `fi_report`); `prep_lib.cpp` |
| `tests/` | Unit tests for `src/core` |
| `cmake/` | Toolchains, target detection, static-link check, `dist` superbuild, file embedding |
| `docker/` | `fsf.Dockerfile` (fsf + STAR runtime image), `build.Dockerfile` (release build container) |
| `scripts/` | `build_dist.sh`: the three static release binaries, built in `docker/build.Dockerfile` |
| `third_party/` | Vendored code, each with its licence: `ankerl::unordered_dense` 4.4.0 (MIT), zlib 1.3.1 (zlib), htslib 1.21 (MIT/BSD), igv-reports 1.8.0's fusion report template (MIT), FusionInspector 2.10.0's `tracks.json` (BSD-3) |

## Licence

`fsf` is released under the BSD 3-Clause licence: see [LICENSE](LICENSE).

STAR-Fusion and FusionInspector are © the Broad Institute (BSD-3 licence); `fsf` reimplements their behaviour. STAR is © Alexander Dobin (MIT licence). The vendored code in `third_party/` keeps its own licences, listed above.
