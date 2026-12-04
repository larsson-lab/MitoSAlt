# Tests

The tests run MitoSAlt on small read sets with known deletions and check what it reports.
They use only Perl's own test tools (`Test::More`, `prove`).

## Running

From the repository root:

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
| `10-config.t` | Bad input or configuration stops with exit code 1 and a clear message | Perl | 1 s |
| `15-exit-codes.t` | A failed step stops with exit code 2; input without usable MT alignments with exit code 3 | bedtools, Rscript | 2 s |
| `20-idel.t` | Deletion calling from stored LAST alignments, for every scenario below | bedtools; R with Biostrings, plotrix, RColorBrewer | 20 s |
| `22-settings.t` | How `hplimit` and `evalue_threshold` filter today | bedtools; R packages as above | 5 s |
| `23-outputs.t` | The `sample` column and the fragment lengths in `.breakpoint` | bedtools; R packages as above | 2 s |
| `25-cluster-ids.t` | Two events whose cluster numbers join to the same ID stay separate | bedtools; R packages as above | 3 s |
| `30-full.t` | Full run from FASTQ (`nu_mt`, `o_mt`, `i_del`), paired and single end; exit code 3 for reads that match nothing | all MitoSAlt tools and R packages, plus `hisat2-build` and `lastdb` | 15 s |

`30-full.t` uses the MT genome on its own in place of nuclear + MT, so no genome index is needed.

### In a container

The Bioconda image of MitoSAlt has every tool the tests need. The MitoSAlt version in the image
does not matter: mount the repository into it, and the tests run the scripts from the repository:

```bash
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo -w /repo \
  quay.io/biocontainers/mitosalt:1.1.1--hdfd78af_4 prove t/
```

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
| `big` | deletion 5800-16000 (10.2 kb), 15% | del 5800-16000 | Larger than `sizelimit` but outside both origins |

`single_se.tab.gz` is `single` run with `MitoSAlt_SE.pl` on read 1 only.

### Tolerances

- Calls from the stored alignments must match within 2 bp, and within 5 bp in the full run.
- Heteroplasmy must be within 6 percentage points of the added share. At 200x an event has
  10-30 supporting reads, so values move by a few points from sampling alone.

## TODO checks

A `TODO` check describes how MitoSAlt should behave but does not yet. It fails today without
failing the suite:

```perl
local $TODO = 'reference reads undercounted when both breakpoints lie within one read'
  if $scenario eq 'close50';
```

When the behaviour is fixed, `prove` reports `TODO passed`, and the `TODO` line can be removed.

| TODO | Where | Today |
|---|---|---|
| `reference reads undercounted when both breakpoints lie within one read` | `close50` in `20-idel.t` | Heteroplasmy is 26% for 20% added |
| `cluster IDs collide` | `25-cluster-ids.t` | Start/end clusters (46, 122) and (461, 22) both get the ID `cluster46122`, so two events are merged into one false event |
| `sample column holds indel/<sample>` | `23-outputs.t` | `indel/single` instead of `single` |
| `.breakpoint lengths are from the three fragments` | `23-outputs.t` | For a read split in three, columns 6-7 are 40 and 50 (the first two fragments), not 50 and 61 (the two kept) |
| `config_mouse.txt has old LAST paths` | `05-configs.t` | `bin/last/src/lastal` instead of `bin/last/bin/lastal` |

Some checks describe current behaviour that may change on purpose. If it does, update the check:

- `15-exit-codes.t` expects exit 2 when the last line of the tab file is not an alignment. If
  read names are detected from the first alignment row instead, that case should run normally.
- `22-settings.t` expects `hplimit` to be a percentage (30 drops a 20% event) and
  `evalue_threshold` to be compared with the LAST `mismap` value.
- `20-idel.t` expects the 10.2 kb deletion in `big` to stay a deletion, since `sizelimit` is not
  used today.

## Making the data again

The reads for each scenario are rebuilt from the stored base reads in a few seconds:

```bash
perl t/data/make_fixtures.pl inject --base t/data/hg002_base --mt t/data/hg002_mt.fa \
  --scenarios t/data/scenarios.tsv --outdir reads
```

With the same Perl, the output is the same on every run. To add a scenario, add its rows to
`scenarios.tsv`, make its reads, run MitoSAlt with `o_mt = yes` on them, copy
`tab/<scenario>.tab.gz` into `data/alignments/`, and fill in the `call` columns from the result.
