# fsf: fast STAR-Fusion

[![CI](https://github.com/roysomak4/fsf/actions/workflows/ci.yml/badge.svg?branch=test)](https://github.com/roysomak4/fsf/actions/workflows/ci.yml?query=branch%3Atest)
[![Release](https://img.shields.io/github/v/release/roysomak4/fsf)](https://github.com/roysomak4/fsf/releases/latest)
[![Licence](https://img.shields.io/badge/licence-BSD--3--Clause-blue)](LICENSE)

`fsf` is a C++ rewrite of the popular [STAR-Fusion](https://github.com/STAR-Fusion/STAR-Fusion) v1.15.1 and FusionInspector software that is orders of magnitude faster for identification of gene fusions from short-read RNA-seq data aligned using the STAR aligner.

How it works: [the fsf algorithm, step by step](https://roysomak4.github.io/fsf/algorithm.html), an illustrated walk through each stage with links into the code.

Contents: [Quick start](#quick-start) · [More about running fsf](#more-about-running-fsf) · [Other servers and installs](#other-servers-and-installs) · [The genome library](#the-genome-library) · [Reference](#reference) · [Performance and validation](#performance-and-validation) · [For developers](#for-developers) · [Licence](#licence)

---

## Quick start

These steps take a Linux server from nothing to fusion calls, using the ready-made Docker image. Copy each command as it is. The only things you choose are the folder for the files (step 1) and, at the end, your own FASTQs. Apart from downloading the genome library, the steps take about 10 minutes.

The commands are for an **x86-64 (amd64) server whose CPU has AVX2**, which covers most servers from 2015 on. For other servers, see [Other servers and installs](#other-servers-and-installs).

### 1. Check the server

| You need | How to check |
| --- | --- |
| An x86-64 CPU with AVX2 | `uname -m` prints `x86_64`, and `grep -c avx2 /proc/cpuinfo` prints a number above 0 |
| 64 GB of RAM (48 GB at least) | `free -g`: the `total` column of the `Mem:` line. STAR loads a 29 GB genome index. |
| About 100 GB of free disk | `df -h <folder>`: the `Avail` column |
| Docker | `docker run --rm hello-world` prints "Hello from Docker!" |

If Docker isn't installed, see [docs.docker.com/engine/install](https://docs.docker.com/engine/install/). If `docker` says "permission denied", ask the server's administrator to add you to the `docker` group (then log out and back in).

Pick a folder with 100 GB free for everything that follows, and keep its path in a variable:

```bash
export FSF_DIR=/path/to/a/big/disk/fsf     # change this path
mkdir -p $FSF_DIR
```

> Variables set with `export` last until you close the terminal. If you continue in a new terminal, run the `export` lines again (this one, and `CTAT_LIB` in step 3).

### 2. Get fsf

```bash
docker pull ghcr.io/roysomak4/fsf:1.0.0
docker run --rm ghcr.io/roysomak4/fsf:1.0.0 fsf --version
```

The second command prints `fsf 1.0.0 (v1.0.0) linux-amd64-v3`. The image (about 160 MB) holds `fsf` and STAR, so there is nothing else to install.

### 3. Download the genome library (once)

`fsf` uses the same genome library as STAR-Fusion: the CTAT library for GRCh38 with GENCODE v44 annotation, from the Broad Institute. It is a 39 GB download that unpacks to about 48 GB. This is the slow step: depending on the network, the download can take several hours.

```bash
mkdir -p $FSF_DIR/ref && cd $FSF_DIR/ref
wget -c https://data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB/GRCh38_gencode_v44_CTAT_lib_Oct292023.plug-n-play.tar.gz
tar xzf GRCh38_gencode_v44_CTAT_lib_Oct292023.plug-n-play.tar.gz
rm GRCh38_gencode_v44_CTAT_lib_Oct292023.plug-n-play.tar.gz     # frees 39 GB
```

If the download stops, run the same `wget -c` command again: it continues where it stopped.

The library is the folder `ctat_genome_lib_build_dir` inside the unpacked folder. Keep its path in a variable and check it:

```bash
export CTAT_LIB=$FSF_DIR/ref/GRCh38_gencode_v44_CTAT_lib_Oct292023.plug-n-play/ctat_genome_lib_build_dir
ls $CTAT_LIB/ref_genome.fa.star.idx/SA     # prints the path back; "No such file" means the path is wrong
```

### 4. Prepare the library for fsf (once)

`fsf` reads some of the library's databases from tables it builds once. This takes about a minute, writes 3 GB to `$CTAT_LIB/fsf_prep`, and needs 5 GB of RAM:

```bash
docker run --rm -u $(id -u):$(id -g) -v $CTAT_LIB:/ref \
    ghcr.io/roysomak4/fsf:1.0.0 fsf prep-lib --genome-lib-dir /ref
```

The parts of this `docker run` command recur in every step below:

| Part | Meaning |
| --- | --- |
| `--rm` | Remove the container when the command ends. |
| `-u $(id -u):$(id -g)` | Run as you, so that the files written belong to you. |
| `-v $CTAT_LIB:/ref` | Make the library folder visible inside the container as `/ref`. Add `:ro` (read-only) where nothing needs to be written to it. |
| `ghcr.io/roysomak4/fsf:1.0.0` | The image. Then comes the `fsf` command to run inside it. |

### 5. Test run

STAR-Fusion's test reads (two files of 250 KB) check the whole setup:

```bash
mkdir -p $FSF_DIR/test && cd $FSF_DIR/test
wget https://raw.githubusercontent.com/STAR-Fusion/STAR-Fusion/STAR-Fusion-v1.15.1/testing/reads_1.fq.gz
wget https://raw.githubusercontent.com/STAR-Fusion/STAR-Fusion/STAR-Fusion-v1.15.1/testing/reads_2.fq.gz

docker run --rm -u $(id -u):$(id -g) -v $CTAT_LIB:/ref:ro -v $PWD:/data -w /data \
    ghcr.io/roysomak4/fsf:1.0.0 fsf run \
        --left-fq reads_1.fq.gz --right-fq reads_2.fq.gz --genome-lib-dir /ref \
        --cpu 8 -O test_out --examine-coding-effect --fusion-inspector inspect
```

`-v $PWD:/data -w /data` makes the current folder the working folder inside the container, so `fsf` finds the FASTQs there and writes `test_out` next to them.

The run takes about 6 minutes, most of it STAR loading its index. `fsf` prints one line per step and, at the end, the path of the results:

```
fsf 1.0.0 (STAR-Fusion 1.15.1)  sample reads  8 CPUs
  STAR alignment     5m 35s
  fusion calling       8.6s   33 fusions from 5,026 fragments
warning: coding effect: no protein entry for ENSG00000235300.4 (its coding-effect columns are left as .)
warning: coding effect: no protein entry for ENSG00000231901.1 (its coding-effect columns are left as .)
  coding effect        3.8s
  evidence reads       0.0s
  FusionInspector      5.3s   33 fusions
done in 5m 53s -> /data/test_out/star-fusion.fusion_predictions.abridged.coding_effect.tsv
  commands: cmds.txt   log: fsf.log
```

The two warnings are expected: those genes have no protein in the library, so their coding-effect columns are left empty. Then:

- `test_out/star-fusion.fusion_predictions.abridged.coding_effect.tsv` lists 33 fusions, starting with THRA--SKAP1-AS2, RPS6KB1--SNF8, TOB1--SYNRG, ACACA--STAC2 and VAPB--IKZF3. These are known fusions of the BT474 and MCF7 cell lines that the test reads come from.
- `test_out/FusionInspector-inspect/finspector.fusion_inspector_web.html` is the interactive report. Copy it to your computer and open it in a web browser.

### 6. Run your own sample

Use the same command with your FASTQs. Set `SAMPLE_DIR` to the folder that holds them; the output folder goes there too:

```bash
export SAMPLE_DIR=/path/to/sample     # change this path
cd $SAMPLE_DIR

docker run --rm -u $(id -u):$(id -g) -v $CTAT_LIB:/ref:ro -v $SAMPLE_DIR:/data -w /data \
    ghcr.io/roysomak4/fsf:1.0.0 fsf run \
        --left-fq sample_R1.fastq.gz --right-fq sample_R2.fastq.gz --genome-lib-dir /ref \
        --cpu 16 -O sample_fsf --examine-coding-effect --fusion-inspector inspect
```

Change `sample_R1.fastq.gz` and `sample_R2.fastq.gz` to your file names, `sample_fsf` to a name for the output folder, and `--cpu` to the number of CPU cores to use (`nproc` prints how many the server has). The FASTQs must be inside `SAMPLE_DIR`, since the container sees only that folder and the library. Trim the reads first if your pipeline does that.

A sample of about 11 million read pairs takes about 6 minutes at 16 threads on an x86-64 server. The results, in `sample_fsf/`:

| File | Contents |
| --- | --- |
| `star-fusion.fusion_predictions.abridged.coding_effect.tsv` | **The fusion calls**, one per line: genes, breakpoints, supporting reads (`JunctionReadCount`, `SpanningFragCount`), expression (`FFPM`), annotations and the predicted effect on the protein |
| `FusionInspector-inspect/finspector.fusion_inspector_web.html` | Interactive report of the calls, with the reads shown on the fusion transcripts |
| `FusionInspector-inspect/finspector.FusionInspector.fusions.abridged.tsv` | FusionInspector's calls, after realigning the reads to the fusion transcripts |

The full list of output files is in [Output files](#output-files).

---

## More about running fsf

### Options

`fsf run --help` lists every option. They are STAR-Fusion v1.15.1's options, spelled in lower case with dashes:

| STAR-Fusion | fsf |
| --- | --- |
| `--left_fq`, `--right_fq` | `--left-fq`, `--right-fq` |
| `--genome_lib_dir` | `--genome-lib-dir` |
| `--CPU` | `--cpu` |
| `--FusionInspector` | `--fusion-inspector` |
| `--STAR_max_mate_dist` | `--star-max-mate-dist` |

The old spellings are errors that name the new one (`error: unknown option --genome_lib_dir (use --genome-lib-dir)`), as are unknown options. If you are moving from STAR-Fusion **v1.11** or older, also drop `--STAR_onepass`: one-pass alignment is now the default, so results don't change.

### What it prints

One line per step with its time, then warnings and errors, and the main output file at the end:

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

Every command it ran (STAR, FusionInspector's steps) is in `cmds.txt` in the `-O` folder, with its time and exit status. Everything else (STAR's messages, step details) is in `fsf.log`. When a step fails, `fsf` prints the error and the last lines of that step's output. `--sample-name` sets the name in the first line (default: from the R1 FASTQ's name).

### Other ways to run

- **From a STAR junction file.** If you already have STAR's `Chimeric.out.junction`, use `-J Chimeric.out.junction` and STAR is skipped. Add the FASTQs as well if you want the evidence reads or FusionInspector.
- **Several samples at once.** Each run loads its own copy of the 29 GB STAR index, so plan for 33 GB of RAM per run at the same time.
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

## Other servers and installs

### Choosing the image

| Server | Image | Notes |
| --- | --- | --- |
| x86-64 with AVX2 | `ghcr.io/roysomak4/fsf:1.0.0` | The quick start's image. |
| x86-64 without AVX2 (older Xeons such as E5-2690 v2) | `ghcr.io/roysomak4/fsf:1.0.0-v2` | Same commands, with this image name. |
| arm64 (for example AWS Graviton) | `ghcr.io/roysomak4/fsf:1.0.0` | Docker pulls the arm64 build of the same tag. |

`:latest` and `:latest-v2` follow the newest release. Naming a version keeps results reproducible. Each amd64 build of `fsf` checks the CPU when it starts and stops with a message if an instruction set it needs is missing.

STAR in the image comes from [roysomak4/STAR](https://github.com/roysomak4/STAR) (branch `master`, commit pinned in `docker/fsf.Dockerfile`): STAR 2.7.11b with performance changes that cut STAR's time by about a quarter with the same alignments. `STAR --version` prints 2.7.11b. The commit is in `/usr/share/doc/star/STAR_COMMIT` in the image.

### Without Docker

You need the `fsf` binary, STAR on the `PATH`, the genome library and the `fsf` tables.

**1. Get `fsf`.** Download the static binary for your CPU from the [latest release](https://github.com/roysomak4/fsf/releases/latest) and check it against `SHA256SUMS`:

| File | CPU |
| --- | --- |
| `fsf-linux-amd64-v3` | x86-64 with AVX2 |
| `fsf-linux-amd64-v2` | x86-64 without AVX2 |
| `fsf-linux-arm64` | arm64 |

```bash
wget https://github.com/roysomak4/fsf/releases/download/v1.0.0/fsf-linux-amd64-v3
wget https://github.com/roysomak4/fsf/releases/download/v1.0.0/SHA256SUMS
sha256sum -c --ignore-missing SHA256SUMS
sudo install -m 0755 fsf-linux-amd64-v3 /usr/local/bin/fsf
```

**2. Install STAR 2.7.8a or newer.** On x86-64 with AVX2, STAR's official static binary works:

```bash
wget https://github.com/alexdobin/STAR/releases/download/2.7.11b/STAR_2.7.11b.zip
unzip STAR_2.7.11b.zip && sudo install -m 0755 STAR_2.7.11b/Linux_x86_64_static/STAR /usr/local/bin/STAR
```

Without AVX2, on arm64, or for the faster STAR the Docker image uses, compile it as the Dockerfile does:

```bash
sudo apt-get install -y g++ make git xxd zlib1g-dev
git clone https://github.com/roysomak4/STAR.git && git -C STAR checkout e3d23ca92798eeb7d066202fe082b651f7503094
make -C STAR/source -j STARstatic CXXFLAGS_SIMD="-mavx2"   # no AVX2: CXXFLAGS_SIMD="-msse4.2"; arm64: CXXFLAGS_SIMD=""
sudo install -m 0755 STAR/source/STAR /usr/local/bin/STAR
```

STAR is not needed for `fsf run -J` without `--fusion-inspector`.

**3. Build the tables and run:**

```bash
fsf prep-lib --genome-lib-dir $CTAT_LIB
fsf run --left-fq R1.fq.gz --right-fq R2.fq.gz --genome-lib-dir $CTAT_LIB --cpu 16 -O out \
    --examine-coding-effect --fusion-inspector inspect
```

### Building fsf from source

On Ubuntu 24.04 (GCC 13 or newer, CMake 3.25 or newer):

```bash
sudo apt-get install -y g++ cmake make git
git clone https://github.com/roysomak4/fsf.git && cd fsf
cmake --preset release-amd64-v3 && cmake --build --preset release-amd64-v3    # or release-amd64-v2, release-arm64
sudo install -m 0755 build/release-amd64-v3/fsf /usr/local/bin/fsf
```

`scripts/build_dist.sh` builds all three release binaries in a Docker build container, on an amd64 or an arm64 machine. Rebuilding a release tag that way gives the same files as the release.

### Building the Docker image

From a clone of this repository:

```bash
docker build -f docker/fsf.Dockerfile -t fsf:latest .
docker build -f docker/fsf.Dockerfile --build-arg X86_LEVEL=v2 -t fsf:latest-v2 .     # x86-64 without AVX2
```

Both `fsf` and STAR are compiled from source for the chosen CPU level, in separate build stages. Building takes a few minutes. On an arm64 server the first command builds an arm64 image.

**One tag for amd64 and arm64.** To push a multi-arch image to your own registry (after `docker login <registry>`), there are two ways.

A. Build natively on each architecture, then join the two (recommended). You need one amd64 and one arm64 server, each with a clone of this repository:

```bash
# on the amd64 server
docker buildx build -f docker/fsf.Dockerfile --platform linux/amd64 -t <registry>/fsf:1.0-amd64 --push .
# on the arm64 server
docker buildx build -f docker/fsf.Dockerfile --platform linux/arm64 -t <registry>/fsf:1.0-arm64 --push .
# on either server: one tag pointing to both
docker buildx imagetools create -t <registry>/fsf:1.0 <registry>/fsf:1.0-amd64 <registry>/fsf:1.0-arm64
docker buildx imagetools inspect <registry>/fsf:1.0     # lists linux/amd64 and linux/arm64
```

B. Build both on one server with QEMU emulation. This is simpler, but the other architecture's half is compiled under emulation, which can take an hour or more. Installing the emulators needs root, and they stay registered until the next reboot:

```bash
docker run --privileged --rm tonistiigi/binfmt --install all
docker buildx create --name fsf-multi --driver docker-container --use
docker buildx build -f docker/fsf.Dockerfile --platform linux/amd64,linux/arm64 -t <registry>/fsf:1.0 --push .
```

The default `docker` builder can't hold a multi-arch image, so `--push` sends the result straight to the registry. To test one variant locally, build it with `--platform linux/arm64 --load` (one platform only).

---

## The genome library

### The fsf tables

The original STAR-Fusion reads some of the library's databases through Perl modules. `fsf prep-lib` converts them once into tables that `fsf` reads directly. The tables are built in parallel and take 3 GB.

By default they go to `<library>/fsf_prep`, where `fsf run` looks for them. If the library folder can't be written to (a shared library, for example), write them elsewhere and tell `fsf run` where they are with `FSF_PREP_DIR`:

```bash
docker run --rm -u $(id -u):$(id -g) -v $CTAT_LIB:/ref:ro -v /path/to/fsf_prep:/ref_prep \
    ghcr.io/roysomak4/fsf:1.0.0 fsf prep-lib --genome-lib-dir /ref --out-dir /ref_prep
# then add to each fsf run:  -v /path/to/fsf_prep:/ref_prep:ro -e FSF_PREP_DIR=/ref_prep
```

Rebuild the tables when the library changes. If a library file they were built from has changed size, `fsf` stops and asks you to run `fsf prep-lib` again.

On a terminal, `prep-lib` shows a line per table with a spinner and its elapsed time, and its details go to `prep-lib.log` in the tables' folder. Docker gives it a terminal only with `-t` (`docker run --rm -t ...`). `NO_COLOR=1` turns colour off.

### The annotation filter rule

The library's `AnnotFilterRule.pm` decides which fusions the annotation filter removes (for example, fusions also seen in normal tissue) and which may pass without junction reads. It is Perl code, which `fsf` can't run, so `fsf prep-lib` translates it into `annot_filter_rule.conf` in the tables' folder, and every run reads only that file. Open it to see what the rule does: the free-pass and red-herring tags, the chrM, HLA and immunoglobulin checks, and the junction-read exceptions.

- **New CTAT release:** rerun `fsf prep-lib`, or just `fsf prep-lib --genome-lib-dir <lib> --only annot_rule`, which takes a second. New tags and exception patterns are picked up from the file, with no change to `fsf`.
- **Stale file:** the config records the SHA-256 of the `.pm` it was made from. If the library's rule has changed since, `fsf run` stops and asks you to rerun `prep-lib`.
- **Your own rule:** you can edit the config. `fsf` notes on each run that it is hand-edited, and `prep-lib` keeps it rather than replacing it (`--force` replaces it).
- **A rule `prep-lib` can't translate** (new logic, not just new lists): `prep-lib` writes `annot_filter_rule.conf.draft`, which rejects nothing, and says why. Set the draft to what the Perl rule does and rename it to `annot_filter_rule.conf`.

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

`fsf run` stops with a message for `--samples-file` (single-cell), `--denovo-reconstruct` (Trinity) and `--devel-star`. The library's `AnnotFilterRule.pm` is applied through the config `fsf prep-lib` makes from it (see [The annotation filter rule](#the-annotation-filter-rule)); a rule beyond what the config can express needs a change to `fsf`.

### Other commands

`fsf --help` lists every command. Besides `run`, `inspect` and `prep-lib`, each stage of the pipeline is a command of its own, as a drop-in for the original script (for example `fsf filter` for `STAR-Fusion.filter`, `fsf fi-html` for igv-reports' `create_report`). They are mostly useful for checking one stage at a time.

---

## Performance and validation

`fsf` is one static binary. STAR is the only other program it runs; Perl, Python, samtools, bgzip and tabix are not used.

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

The Docker image's STAR, from [roysomak4/STAR](https://github.com/roysomak4/STAR), cuts STAR's time on the Fusion RM sample by 26% (2m 02s against 2m 44s, arm64, 12 threads) and the whole `fsf run` by 22%, with the same alignments and the same calls.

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

---

## For developers

### Build and test

```bash
cmake --preset release-arm64 && cmake --build --preset release-arm64   # or release-amd64-v3 / -v2
ctest --preset release-arm64                                           # unit tests and the end-to-end test
cmake --preset debug-arm64 && cmake --build --preset debug-arm64       # AddressSanitizer + UBSan
scripts/ci.sh release-arm64                                            # what CI runs, in docker/build.Dockerfile
scripts/build_dist.sh                                                  # all three static release binaries
```

Requirements: GCC 13 or newer and CMake 3.25 or newer. Everything else is vendored. Rebuilding a commit in the build container gives byte-identical binaries. The end-to-end test runs `fsf prep-lib` and `fsf run` on a slice of the Fusion RM sample; see [tests/e2e/README.md](tests/e2e/README.md).

### Layout

| Path | Contents |
| --- | --- |
| `src/cli/` | `fsf` entry point, command table, start-up CPU check |
| `src/core/` | Shared code: memory-mapped input, Perl-compatible parsing, exon interval index, pair tables, Berkeley DB reader, annotation rule config, JSON, FASTA index, buffered output, `prep-lib`'s status lines |
| `src/stages/` | `run.cpp` (the STAR-Fusion driver) and the STAR-Fusion stages; `inspect.cpp` (the FusionInspector driver) and its steps (`fi_contigs`, `fi_star`, `fi_reads`, `fi_calls`, `fi_tracks`, `fi_report`); `prep_lib.cpp` |
| `tests/` | Unit tests for `src/core`; `e2e/`, the end-to-end test and its data |
| `cmake/` | Toolchains, target detection, static-link check, `dist` superbuild, file embedding |
| `docker/` | `fsf.Dockerfile` (fsf + STAR runtime image), `build.Dockerfile` (build container for CI and releases) |
| `scripts/` | `ci.sh` (one CI job), `build_dist.sh` (release binaries), `release_notes.sh` (draft release notes), `make_e2e_fixture.py` (rebuilds the end-to-end test data) |
| `.github/workflows/` | `ci.yml` (build and test every preset), `release.yml` and `release-latest.yml` (binaries, images and the draft release for a `v*` tag) |
| `third_party/` | Vendored code, each with its licence: `ankerl::unordered_dense` 4.4.0 (MIT), zlib 1.3.1 (zlib), htslib 1.21 (MIT/BSD), igv-reports 1.8.0's fusion report template (MIT), FusionInspector 2.10.0's `tracks.json` (BSD-3) |

## AI tooling usage

[Claude Code](https://claude.com/product/claude-code) was used for the following items in this repository

1. Security vulnerability scans
2. Code sanitization checks
3. Automated tests using Github actions
4. Help files and documentation generation

## Licence

`fsf` is released under the BSD 3-Clause licence: see [LICENSE](LICENSE).

STAR-Fusion and FusionInspector are © the Broad Institute (BSD-3 licence); `fsf` reimplements their behaviour. STAR is © Alexander Dobin (MIT licence). The vendored code in `third_party/` keeps its own licences, listed above.
