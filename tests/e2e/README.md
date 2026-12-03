# End-to-end test

`run_e2e.py` runs `fsf prep-lib` and `fsf run -J` on a slice of the Fusion RM sample and
compares every output with `expected/`. `ctest` runs it as the `e2e` test, and CI runs it in
every job, including the ASan/UBSan build. It needs Python 3 and about 60 MB of disk, and takes
under 1 s in a release build.

```
python3 tests/e2e/run_e2e.py --fsf build/release-arm64/fsf --work /tmp/fsf-e2e
```

## What it runs

1. Unpacks `lib/` into `<work>/lib` and writes a sparse `ref_genome.fa`, then runs
   `fsf prep-lib` on it.
2. Runs `fsf run -J data/Chimeric.out.junction.gz --examine-coding-effect` twice:

   | Run | Options | Compared |
   | --- | --- | --- |
   | `keep` | `--keep-intermediates --cpu 4` | all 25 outputs |
   | `mem` | `--cpu 1` | the 3 final outputs |

3. Compares the outputs byte for byte with `expected/`, except the 3 read-to-gene mapping files
   (45 MB), which are compared by SHA-256 (`expected/SHA256SUMS`). It also prints how many of
   the 51 known breakpoints were found (46).

`fsf run` checks that STAR exists, and its version, even with `-J`, as STAR-Fusion does. The
test gives it a stand-in `STAR` that only prints a version; `-J` never runs it.

## Data

**Sample.** The Fusion RM sample is the Anchor Molecular Multiplexed RNA Fusion Panel
(https://anchormolecular.com/catalog-products/liquid-biopsy-and-oncology/rna-fusion-control/),
sequenced 2×150 and aligned with STAR 2.7.11b (11,157,141 read pairs). On the full sample and
the full library, fsf calls 53 fusions and finds 46 of the 51 known breakpoints in
`data/known_breakpoints.tsv`. The other 5 are missed by STAR-Fusion's own rules.

`data/Chimeric.out.junction.gz` holds 36,117 of the sample's 5,023,369 junction lines (21,837
reads):

- Up to about 100 evidence reads of each of the 53 final calls (all of them for weaker calls).
- 1% of the other reads that touch a gene of a final call, including duplicates of evidence reads.
- Reads are chosen by crc32 of the read name, and renamed `r0000001`, `r0000002`, ... in file
  order. The STAR command line is removed, and the `# Nreads` line is scaled to 1% so that FFPM
  stays comparable.

On this slice, fsf calls the same 53 fusions with the same breakpoints, and finds the same 46
known breakpoints.

**Library.** `lib/` is cut from the CTAT genome library for GENCODE v44 (GRCh38) down to what a
run on this slice reads:

| File | Contents |
| --- | --- |
| `ref_annot.gtf.mini.sortu`, `ref_annot.gtf.gene_spans` | the 1,485 genes the junction reads touch |
| `ref_annot.gtf`, `ref_annot.prot_info.dbm`, `pfam_domains.dbm` | the 65 genes of the final calls |
| `trans.blast.align_coords.align_coords.dat` | gene pairs the multimap filter looks up |
| `blast_pairs.dat.gz` | pairs among the 1,485 genes |
| `fusion_annot_lib.gz` | entries the candidates look up |
| `AnnotFilterRule.pm` | unchanged |

The two `.dbm` files are Berkeley DB B-trees, as in the full library. `data/genome_windows.tsv.gz`
holds 81 bases of GRCh38 around every candidate breakpoint, and `data/chrom_sizes.tsv` the real
chromosome lengths. `run_e2e.py` builds a sparse `ref_genome.fa` from them: 2.9 GB apparent,
about 2 MB on disk. Only the splice-info step reads the genome, 17 bases at each breakpoint.

The small library gives the same outputs as the full one, except in the read-to-gene mapping
files. There, a read whose position ties between two overlapping exons of the same gene can
report the other exon, because the exon index rebuilds Set::IntervalTree's tree shape from all
exons on a chromosome. The genes and every later output are the same.

## Rebuilding

Only after a change in behaviour that was decided on:

```
python3 tests/e2e/run_e2e.py --fsf <fsf> --work <dir> --update
```

To rebuild the data from the full sample (needs the full CTAT library and perl with DB_File):

```
python3 scripts/make_e2e_fixture.py --fsf <fsf> --lib <ctat_genome_lib_build_dir> \
    --junction <Chimeric.out.junction> --known <known breakpoints> --work <dir> \
    [--prep-dir <fsf prep dir>]
```

It also checks that the small library gives the full library's outputs. Review the diff of
`expected/` before committing.
