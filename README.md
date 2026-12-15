```
███╗   ███╗██╗████████╗ ██████╗ ███████╗ █████╗ ██╗  ████████╗
████╗ ████║██║╚══██╔══╝██╔═══██╗██╔════╝██╔══██╗██║  ╚══██╔══╝
██╔████╔██║██║   ██║   ██║   ██║███████╗███████║██║     ██║
██║╚██╔╝██║██║   ██║   ██║   ██║╚════██║██╔══██║██║     ██║
██║ ╚═╝ ██║██║   ██║   ╚██████╔╝███████║██║  ██║███████╗██║
```

Written by Swaraj Basu, Xie Xie

## Citation

MitoSAlt is free to use. If its use leads to a publication, please cite:

> Basu S, Xie X, Uhler JP, Hedberg-Oldfors C, Milenkovic D, Baris OR, Kimoloi S, Matic S, Stewart JB, Larsson NG, Wiesner RJ, Oldfors A, Gustafsson CM, Falkenberg M, Larsson E. Accurate mapping of mitochondrial DNA deletions and duplications using deep sequencing. *PLoS Genet* 16(12): e1009242 (2020). https://doi.org/10.1371/journal.pgen.1009242

## License

The MitoSAlt package is open source and licensed under MIT License.

## Objective

MitoSAlt is a Perl script written to identify breakpoints supporting deletions and duplications in the human and mouse mitochondrial genome. The pipeline can be applied on mitochondrial genomes of other species as well as any circular genome.

## Installation

MitoSAlt runs on Linux and requires Perl, R and several external tools, listed with the versions MitoSAlt is tested with in `environment.yml`.

The recommended way to run MitoSAlt is in a container, for example using the public BioContainers image of the [Bioconda package](https://bioconda.github.io/recipes/mitosalt/README.html), pinned to an image tag from the package page, or an image of your own with the tools from `environment.yml`. For a newer MitoSAlt version that is not yet on Bioconda, run a checkout of this repository (the latest release tag, or `devel`) in the image:

```bash
git clone https://github.com/larsson-lab/MitoSAlt.git && cd MitoSAlt && git checkout <release tag or devel>
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/mitosalt -w /mitosalt \
  quay.io/biocontainers/mitosalt:<image tag> <command>
```

Here `<command>` is any command below, such as `./setup.sh` or `perl MitoSAlt.pl ...`, and input files outside the repository need their own mount.

For an installation on the system, a package manager such as conda, micromamba or pixi is the easiest way: it resolves all dependencies from `environment.yml`:

```bash
conda env create -f environment.yml
conda activate mitosalt
```

Installing the tools manually on the system is the least recommended way: building them from source needs further dependencies, such as a C/C++ compiler and development headers. Put them on `PATH`, or set their paths in the `#TOOLS` section of the configuration file.

The reference genomes and their indexes are installed in the MitoSAlt directory by the `setup.sh` script. In the repository, in the container or with the tools installed, run:

```bash
./setup.sh
```

The installer is non-interactive by default and installs both reference genomes and their indexes. It detects the number of online CPUs and preserves existing analysis directories. Genome and index steps are rerun when selected.

```bash
./setup.sh --dry-run                 # inspect the plan without installing
./setup.sh --threads 8 --species human
./setup.sh --species mouse
./setup.sh --skip HINDEX --skip MINDEX
THREADS=4 ./setup.sh
./setup.sh --interactive             # Enter accepts each displayed default
./setup.sh --help
```

Individual installation steps can be disabled with environment variables (e.g. `HINDEX=no`) or `--skip STEP`. Skipped prerequisites must already be in `genome/`. The setup thread count does not change the runtime configuration files. Setup logs are appended to `log/setup.log`.

## Configuration

`MitoSAlt.pl` reads a configuration file with:

- `#TOOLS`: the tools to run. By default these are tool names, found in `PATH` when the environment is active.
- `#DATABASES`: the reference sequences and indexes in `genome/`.
- The MT features, scoring and filtering parameters and steps, each explained in a comment in the file.

Relative database paths (`hsindex`, `faindex`, `lastindex`, `mtfaindex`, `gsize`, `MT_fasta`) are read from the working directory. From 1.1.3, the optional key `dbdir` sets the directory they are read from instead, so the references can be kept in one place and MitoSAlt run from any directory. Absolute paths are used as given. If `dbdir` is set but is not a directory, the run stops with exit code 1. The value is written to the run log. `dbdir` is not in the shipped configuration files; add it when needed:

```
dbdir = /path/to/mitosalt   #DIRECTORY THAT HOLDS genome/ (OPTIONAL, DEFAULT THE WORKING DIRECTORY)
```

The version is in the `VERSION` file and is printed by `perl MitoSAlt.pl --version`.

### Supported species

`config_human.txt` (hg19, 1000 Genomes) and `config_mouse.txt` (GRCm38.p6) come with MitoSAlt and point to the files `setup.sh` installs in `genome/`.

### Adding a species

MitoSAlt can be used on the MT genome of other species, or on any circular genome. Start from a copy of a shipped configuration file:

1. Put two FASTA files in `genome/`: the nuclear + MT genome, and the MT genome alone.
2. Build the indexes:

   ```bash
   hisat2-build -p <threads> genome/<nuclear+MT>.fasta genome/<tag>   # hsindex
   samtools faidx genome/<nuclear+MT>.fasta                           # faindex
   lastdb -uNEAR genome/<MT tag> genome/<MT>.fasta                    # lastindex
   samtools faidx genome/<MT>.fasta                                   # mtfaindex
   ```

3. Write the `gsize` file: the nuclear contigs and their lengths, one per line, without the MT contig, e.g. from `faSize -detailed genome/<nuclear+MT>.fasta`.
4. In the configuration file, set the `#DATABASES` entries (and `MT_fasta`) to these files, and the MT features:
   - `refchr`: the name of the MT contig in the nuclear + MT FASTA
   - `msize`: the length of the MT genome
   - `orihs`, `orihe`, `orils`, `orile`: start and end of the heavy and light strand origins; 0 if unknown

## Running

```bash
perl MitoSAlt.pl <config_file> <fastq file 1> <fastq file 2> <study name>          # paired end
perl MitoSAlt.pl --single-end <config_file> <fastq file> <study name>               # single end
```

`--se` is short for `--single-end`. `MitoSAlt_SE.pl` still works and runs `MitoSAlt.pl --single-end`.

The study name is the prefix of the output files in `bam`, `bw`, `indel`, `log`, `plot` and `tab`.

### Steps

The `#STEPS` section of the configuration file turns the steps on (`yes`) or off (`no`):

| Step | Description |
|---|---|
| `nu_mt` | Aligns the reads to the nuclear + MT genome with HISAT2 and extracts the reads of possible MT origin |
| `o_mt` | Remaps those reads to the MT genome alone with LAST; results in BAM, bigWig and tabular format. Without `nu_mt`, needs `enriched = yes` and maps the input reads directly |
| `i_del` | Finds split reads with a gapped alignment on the MT genome, which can span a deletion or duplication, and clusters them |
| `cn_mt` | Estimates MT DNA copy number; needs `nu_mt` and `o_mt`, and does not work on MT-enriched samples |

### MT-enriched samples

With `enriched = yes`, the reads are taken to be enriched for MT DNA, and `nu_mt` and `cn_mt` must be `no`. In this mode BBMap `reformat` runs with a 100 GB Java heap; set the optional key `javamem = <GB>` to change it.

### New parameters for an earlier run

To call deletions and duplications again with other parameters, such as the heteroplasmy threshold or the clustering distance, without aligning again:

1. Back up the `indel`, `plot` and `log` files of the earlier run; they are overwritten.
2. Change the parameters under `#SCORING AND FILTERING FEATURES`.
3. Set `nu_mt` and `o_mt` to `no`.
4. Run with the same study name.

MitoSAlt then reuses the LAST alignments in `tab/<study name>.tab.gz`.

## Output

Every file name starts with the study name:

| File | Step | Description |
|---|---|---|
| `bam/<study name>.bam` | `o_mt` | Reads aligned to the MT genome |
| `bw/<study name>.bw` | `o_mt` | MT read coverage |
| `tab/<study name>.tab.gz` | `o_mt` | LAST alignments in tabular format, the input of `i_del` |
| `indel/<study name>.count.txt` | `nu_mt` | Reads per contig in the nuclear + MT alignment (`samtools idxstats`) |
| `indel/<study name>.cnmt.txt` | `cn_mt` | Mean MT coverage and mean coverage of random nuclear regions, for the MT copy number |
| `indel/<study name>.bed` | `i_del` | Breakpoints of the split reads |
| `indel/<study name>.breakpoint` | `i_del` | One split read per line |
| `indel/<study name>.cluster` | `i_del` | Split reads grouped into events |
| `indel/<study name>.tsv` | `i_del` | The final deletions and duplications |
| `plot/<study name>.pdf` | `i_del` | Circular plot of the final events, coloured by heteroplasmy |
| `log/<study name>.log`, `log/<study name>.summary.tsv` | all | See [Exit codes and run summary](#exit-codes-and-run-summary) |

### `.breakpoint`

Columns: chromosome, read name, size, start, end, fragment 1 length, fragment 2 length, whether the paired read maps within `paired_distance`, distance to the paired read, inverse mapping.

The last column tells whether the fragments map in inverse orientation, the first fragment at a higher coordinate than the second. This identifies duplications.

### `.cluster`

Columns: cluster ID, read names in the cluster, breakpoint starts, breakpoint ends, length of the fragment at the start, length of the fragment at the end, reads supporting the breakpoint, wild-type reads overlapping the breakpoints, estimated heteroplasmy.

### `.tsv`

`delplot.R` keeps the clusters whose heteroplasmy reaches `hplimit`, classifies each as a deletion or duplication, looks for repeats at its breakpoints and writes the `.tsv` and the plot. Heteroplasmy is the percentage of reads with the event among the reads with the event and the wild-type reads at its breakpoints; `hplimit` is a percentage too, so the default 0.01 means 0.01%. A header-only `.tsv` means no event passed the filters.

| Column | Description |
|---|---|
| `sample` | Name of sample |
| `cluster.id` | Name of cluster grouping a set of reads with gapped alignments in a single deletion/duplication |
| `alt.reads` | Number of reads supporting breakpoints within cluster |
| `ref.reads` | Number of wild-type reads overlapping all the breakpoints within a cluster |
| `heteroplasmy` | Estimated heteroplasmy, in percent |
| `del.start.range` | Range of start positions for all the breakpoints falling within a cluster (used to plot the deletions/duplications) |
| `del.end.range` | Range of end positions for all the breakpoints falling within a cluster (used to plot the deletions/duplications) |
| `del.size` | Size of deletion if the reads represent a deletion |
| `final.event` | Classification of the structural alteration as a deletion or duplication |
| `final.start` | Start position based on classification |
| `final.end` | End position based on classification |
| `final.size` | Size of the deletion/duplication based on the final classification |
| `seq1` | Sequence at the 5' breakpoint |
| `seq2` | Sequence at the 3' breakpoint |
| `seq` | Repeat sequence detected |

## Exit codes and run summary

| Exit code | Description |
|---|---|
| 0 | Finished |
| 1 | Invalid input or configuration |
| 2 | A pipeline step failed |
| 3 | No MT reads or alignments left after a step (input or reference problem) |

Each run writes two files in `log/`:

- `<study name>.log`: the full log, overwritten by the next run with the same study name.
- `<study name>.summary.tsv`: one `key<TAB>value` per line. It is written as `status running` at the start and replaced when the run ends. Keys for steps that did not run are left out.

| Key | Description |
|---|---|
| `status` | `running`, `ok` or `failed` |
| `exit_code` | The exit code |
| `message` | The error, for failed runs |
| `version` | MitoSAlt version |
| `sample` | The study name |
| `mt_reads` | Reads on the MT contig in the nuclear + MT alignment |
| `mt_alignments` | Alignments in the MT BAM |
| `mt_mean_depth` | Mean coverage of the MT contig, to judge whether a run without events had enough coverage |
| `split_reads` | Lines in `.breakpoint` |
| `three_piece_reads_skipped` | Reads aligned in three pieces that were skipped because their two pieces at position 1 are not next to each other in the read |
| `clusters` | Lines in `.cluster` |
| `events_reported` | Rows in `.tsv` |
| `warnings` | Perl warnings during the run |

A run succeeded only if the exit code is 0 and the summary says `status ok`. A summary left at `status running` means the process was killed, e.g. by the out-of-memory killer.
