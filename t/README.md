# Tests

The tests run MitoSAlt on small read sets with known deletions and check what it reports.
They use only Perl's own test tools (`Test::More`, `prove`).

## Running

From the repository root, in the environment from `environment.yml` (see the main README):

```bash
prove t/
```

Tests that need tools you do not have are skipped, not failed.

To list every check of one file, including the `TODO` checks:

```bash
prove -v t/20-idel.t
```

Each run happens in a temporary folder that is removed afterwards. To keep the folders and
look at the outputs (`indel/`, `log/`, `tab/`), set `KEEP=1`; each kept folder is printed:

```bash
KEEP=1 prove -v t/30-full.t
```

| File | Checks | Needs | Time |
|---|---|---|---|
| `00-compile.t` | Both scripts compile; `--version` | Perl | 1 s |
| `05-configs.t` | The shipped human and mouse configs name the same tools | Perl | 1 s |
| `06-setup.t` | `setup.sh` options: steps chosen by options, environment and `--interactive`; file names as in the shipped configs; wrong options stop with exit code 1 | Perl | 1 s |
| `10-config.t` | Bad input or configuration stops with exit code 1 and a clear message | Perl | 1 s |
| `12-dbdir.t` | With the optional key `dbdir` or option `--dbdir`, relative database paths are read from it and absolute paths are used as given; a `dbdir` that is not a directory stops with exit code 1 | Perl | 1 s |
| `15-exit-codes.t` | A failed step stops with exit code 2; input without usable MT alignments with exit code 3 | bedtools, Rscript | 2 s |
| `20-idel.t` | Deletion calling from stored LAST alignments, for every scenario below | bedtools; R with Biostrings, plotrix, RColorBrewer | 20 s |
| `22-settings.t` | How `hplimit` and `mismap_threshold` filter; `evalue_threshold` is read as `mismap_threshold` and `sizelimit` is ignored, each with a warning | bedtools; R packages as above | 5 s |
| `23-outputs.t` | The `sample` column, the fragment lengths in `.breakpoint`, the header-only TSV of a sample without events, and `delplot.R` arguments in the old order | bedtools; R packages as above | 4 s |
| `25-cluster-ids.t` | Two events whose cluster numbers join to the same ID stay separate | bedtools; R packages as above | 3 s |
| `26-three-fragments.t` | Reads aligned in three pieces across position 1: breakpoints and `split_distance_threshold` | bedtools; R packages as above | 15 s |
| `27-overlapping-mates.t` | Both mates are kept when they align at the same place | bedtools; R packages as above | 3 s |
| `31-setup-genome.t` | `setup.sh` installs a small genome: files, printed configuration, symlink, gzip with trailing data, wrong MT contig | samtools, faSize, faSomeRecords, lastdb, hisat2-build | 5 s |
| `30-full.t` | Full run from FASTQ (`nu_mt`, `o_mt`, `i_del`), paired and single end; exit code 3 for reads that match nothing | all MitoSAlt tools and R packages, plus `hisat2-build` and `lastdb` | 15 s |

`30-full.t` uses the MT genome on its own in place of nuclear + MT, so no genome index is needed.

### In a container

Any image with the tools from `environment.yml` can run the tests; mount the repository into it,
and the tests run the scripts from the repository. For example, the BioContainers image of the
[Bioconda package](https://bioconda.github.io/recipes/mitosalt/README.html), whose page lists the
image tags:

```bash
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo -w /repo \
  quay.io/biocontainers/mitosalt:<tag> prove t/
```

Its tool versions are set by the Bioconda recipe and can differ from `environment.yml`.

## Test data

Everything is in `data/`:

| File | What it is |
|---|---|
| `hg002_base_R1/R2.fq.gz` | 11,000 real read pairs (about 200x MT coverage) |
| `hg002_mt.fa` | The MT sequence of HG002: rCRS with its 12 SNVs |
| `rCRS.fa` | The MT reference MitoSAlt aligns to |
| `scenarios.tsv` | The events in each scenario, and what MitoSAlt should call |
| `alignments/<scenario>.tab.gz` | LAST alignments of each scenario, input for the tests that skip alignment |
| `make_fixtures.pl` | Makes the scenario reads |

The reads come from a whole-genome run of the public reference sample HG002 (NA24385,
Genome in a Bottle): Illumina 2x151 bp, insert size 427 +/- 100 bp. Reads aligned to MT,
with their mates, were subsampled to about 200x and renamed (`r000001/1`). In the whole
sample (about 20,000x MT coverage) MitoSAlt finds no deletions, so any event it reports in a
scenario comes from what was added.

## Scenarios

Each scenario replaces part of the real reads with simulated reads from altered molecules.
The simulated reads carry the HG002 SNVs, real quality strings, and sequencing errors at the
rate those qualities give. The percentage is the share of molecules carrying the event.

| Scenario | Added | MitoSAlt calls | Why it is there |
|---|---|---|---|
| `neg` | nothing | nothing | No false events from real reads |
| `single` | deletion 8483-13459, 20% | del 8470-13446 | The common 4,977 bp deletion. Called 13 bp to the left because it sits between two copies of a 13 bp repeat |
| `multi` | 5 deletions, 8-15% | 5 deletions | Separate events stay separate |
| `close50` | deletion 3200-3249 (50 bp), 20% | del 3200-3249 | Breakpoints closer than a read length |
| `close120` | deletion 3200-3319 (120 bp), 20% | del 3200-3319 | Same, at the size where reads no longer span both breakpoints |
| `wrap` | deletion 16400-150, across position 1 | dup 151-16399 | An event containing the heavy-strand origin (OriH) is reported as a duplication of the rest of the genome |
| `dup` | tandem duplication 2000-3000, 15% | dup 1999-2999 | Duplications |
| `big` | deletion 5800-16000 (10.2 kb), 15% | del 5800-16000 | Larger than 10 kb but outside both origins |
| `origin_left` | deletion 16300-16500, 20% | dup 16501-16299 | Next to position 1: reads across the deletion and position 1 align in three pieces |
| `origin_right` | deletion 100-300, 20% | dup 301-99 | Same, on the other side of position 1 |

`single_se.tab.gz` is `single` run with `MitoSAlt_SE.pl` on read 1 only.

Simulated pairs have an insert of at least the read length plus 30 bp, so their mates never align at the same place. In the HG002 base reads, 0.3% of pairs do.

### Tolerances

- Calls from the stored alignments must match within 2 bp, and within 5 bp in the full run.
- Heteroplasmy must be within 6 percentage points of the added share. At 200x an event has
  10-30 supporting reads, so values move by a few points from sampling alone.

## TODO checks

A `TODO` check describes how MitoSAlt should behave but does not yet. It fails today without
failing the suite:

```perl
local $TODO = 'heteroplasmy off for events next to position 1'
  if $scenario =~ /^origin_/;
```

When the behaviour is fixed, `prove` reports `TODO passed`, and the `TODO` line can be removed.

| TODO | Where | Today |
|---|---|---|
| `heteroplasmy off for events next to position 1` | `origin_left`, `origin_right` in `20-idel.t` | Heteroplasmy is 27% and 13% for 20% added |

## Making the data again

The reads for each scenario are rebuilt from the stored base reads in a few seconds:

```bash
perl t/data/make_fixtures.pl inject --base t/data/hg002_base --mt t/data/hg002_mt.fa \
  --scenarios t/data/scenarios.tsv --outdir reads
```

With the same Perl, the output is the same on every run. To add a scenario, add its rows to
`scenarios.tsv`, make its reads, run MitoSAlt with `o_mt = yes` on them, copy
`tab/<scenario>.tab.gz` into `data/alignments/`, and fill in the `call` columns from the result.
