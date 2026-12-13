```
███╗   ███╗██╗████████╗ ██████╗ ███████╗ █████╗ ██╗  ████████╗
████╗ ████║██║╚══██╔══╝██╔═══██╗██╔════╝██╔══██╗██║  ╚══██╔══╝
██╔████╔██║██║   ██║   ██║   ██║███████╗███████║██║     ██║
██║╚██╔╝██║██║   ██║   ██║   ██║╚════██║██╔══██║██║     ██║
██║ ╚═╝ ██║██║   ██║   ╚██████╔╝███████║██║  ██║███████╗██║
```

Written by Swaraj Basu, Xie Xie
Last updated May 24, 2021

## Citation

MitoSAlt is free to use. If its use leads to a publication, please cite it!

## License

The MitoSAlt package is open source and licensed under MIT License.

## Release updates

Improved detection of split reads which span the origin of replication as well as contain a deletion/duplication.

## Objective

MitoSAlt is a PERL script written to identify breakpoints supporting deletions and duplications in the human and mouse mitochondrial genome. The pipeline can be applied on mitochondrial genomes of other species as well as any circular genome.

## Installation

MitoSAlt runs on a linux distribution and requires Perl and R which are usually preinstalled. MitoSAlt uses several external softwares which are seamlessly installed in the MitoSAlt directory by running the `setup.sh` script.

Clone this repository and run:

```bash
./setup.sh
```

The installer is non-interactive by default and installs both reference genomes, their indexes, tools and R packages. It detects the number of online CPUs and preserves existing analysis directories. Existing tool directories are reused; genome and index steps are rerun when selected. The prebuilt tools (sambamba and the UCSC utilities) require Linux x86-64; HISAT2, LAST, samtools and bedtools are compiled and need a C/C++ compiler, `make`, Python 3 and the zlib, bzip2, lzma, ncurses and curl headers. BBMap needs Java. The R packages are plotrix and RColorBrewer from CRAN, and Biostrings from Bioconductor; BiocManager installs the Biostrings release that matches the installed R. Biostrings is compiled from source and needs a C compiler and the zlib headers (`zlib1g-dev` on Debian/Ubuntu, `zlib-devel` on RHEL/Fedora). With `--skip BIOSTRINGS`, install it yourself, e.g. `apt install r-bioc-biostrings` or `BiocManager::install("Biostrings")`.

```bash
./setup.sh --dry-run                 # inspect the plan without installing
./setup.sh --threads 8 --species human
./setup.sh --species mouse
./setup.sh --species none            # tools and R packages only
./setup.sh --skip HINDEX --skip MINDEX
THREADS=4 ./setup.sh
./setup.sh --interactive             # Enter accepts each displayed default
./setup.sh --help
```

Individual installation steps can be disabled with environment variables (e.g. `HISAT=no`) or `--skip STEP`. Skipped prerequisites must already be installed in the expected locations. The setup thread count does not change the runtime configuration files. Setup logs are appended to `setup.log`.

If the system GCC compiler version is older than 4.7 then there might be issues compiling samtools and last. Please upgrade your GCC to a newer version. For example in CentOS 6, a workaround can be running the following commands

```bash
cat /etc/centos-release
gcc --version
sudo yum install centos-release-scl
sudo yum install devtoolset-3-toolchain
```

and then before running the `setup.sh` script run the following command and check the updated GCC version

```bash
scl enable devtoolset-3 bash
gcc --version
```

### Tool versions

`setup.sh` installs these versions:

| Tool | Version |
|---|---|
| HISAT2 | 2.2.3 |
| LAST | 1650 |
| BBMap | 39.26 |
| bedtools | 2.31.1 |
| samtools | 1.21 |
| sambamba | 1.0.1 |
| UCSC `bedGraphToBigWig`, `faSomeRecords`, `faSize` | v369 |
| plotrix | 3.8-4 |
| RColorBrewer | 1.1-3 |
| Biostrings | the Bioconductor release for the installed R |

The tests in `t/` run with the Bioconda image `quay.io/biocontainers/mitosalt:1.1.1--hdfd78af_4`: LAST 1608, HISAT2 2.2.3, BBMap 39.26, bedtools 2.31.1, samtools 1.21, sambamba 1.0.1, and R 4.3.3 with Biostrings 2.70.1, plotrix 3.8.4 and RColorBrewer 1.1.3.

`mismap_threshold` is compared with the `mismap` value that `last-split` writes for each alignment; LAST 1542, 1608 and 1650 all write it.

## Configuration

The main MitoSAlt script is `MitoSAlt.pl` (`MitoSAlt_SE.pl` for single end sequencing). The previous names `MitoSAlt1.1.1.pl` and `MitoSAlt_SE1.1.1.pl` were removed in 1.1.2. The version is in the `VERSION` file and is printed by `perl MitoSAlt.pl --version`. It is dependent on a configuration file (`config_<organism>.txt`) to obtain the path of all programs it will use along with the parameters to classify deletions and duplications. The software paths are set by default to the `bin` directory in the MitoSAlt folder (where `setup.sh` installs all programs) and the `genome` directory for the human/mouse nuclear and mitochondrial genome. MitoSAlt has pre-defined configuration files for the human and mouse genomes. If the end user wants to test the software on sequencing data from another organism then the nuclear+mitochondria genome and only the mitochondria genome as separate fasta format files must be kept in the `genome` directory followed by indexing using the commands below:

```bash
# For hsindex in the configuration file
bin/hisat2/hisat2-build -p <threads> genome/<Nuclear + mitochondria fasta file> genome/<tag for index>

# For lastindex in the configuration file
bin/last/bin/lastdb -uNEAR genome/<mitochondria fasta file> genome/<tag for index>

# For faindex in the configuration file
bin/samtools/samtools faidx genome/<Nuclear + mitochondria fasta file>

# For mtfaindex in the configuration file
bin/samtools/samtools faidx genome/<mitochondria fasta file>
```

Relative database paths (`hsindex`, `faindex`, `lastindex`, `mtfaindex`, `gsize`, `MT_fasta`) are read from the working directory. From 1.1.3, the optional key `dbdir` sets the directory they are read from instead, so the references can be kept in one place and MitoSAlt run from any directory. Absolute paths are used as given. If `dbdir` is set but is not a directory, the run stops with exit code 1. The value is written to the run log. `dbdir` is not in the shipped configuration files; add it when needed:

```
dbdir = /path/to/mitosalt   #DIRECTORY THAT HOLDS genome/ (OPTIONAL, DEFAULT THE WORKING DIRECTORY)
```

The genome size must be updated for the new organism. Further the parameters `orihs`, `orihe`, `orils` and `orile` representing the start/end of the heavy and the light strand origin need to be specified. The values can be 0 if it is not known for the organism to be used.

## Running

The `MitoSAlt.pl` script takes as input the configuration file, a pair of files in fastq format (paired end sequencing) and a name specific to each run, used for the output. For each run the raw fastq files are aligned to the nuclear + mitochondrial genome, followed by extraction of the potential reads of mitochondrial origin, which are remapped on the mitochondria genome, and the results as stored in bam, bigwig and tabular format. The mapped reads in tabular format are further analyzed by the script to identify reads supporting gapped alignment on the mitochondrial genome which might represent a potential deletion and duplication. For example a default run would look like:

```bash
perl MitoSAlt.pl <config_file> <fastq file 1> <fastq file 2> <study name>
```

The configuration file has a "steps" section which can be used to identify deletions/duplications from the same output file using different parameters. If a job is run with a study name "testrun", then the user gets the output files with "testrun" as prefix in `bam`, `bw`, `indel`, `log` and `tab` directories. If for the same dataset the end user wants the output at a different heteroplasmy threshold or clustering distance etc, then

- edit the configuration file to introduce the new parameters under the header "SCORING AND FILTERING FEATURES"
- change the `nu_mt`, and `o_mt` parameters changed to `no` in the configuration file.
- back up files generated in previous runs with the tag "testrun" in `indel`, `plot` and `log` folders in a different folder
- run `MitoSAlt.pl` pipeline again

Here the script will use the LAST aligned output file `tab/testrun.tab.gz` generated in the previous run along with the updated parameters to generate new results.

If the `enriched` step is `yes` in the configuration file, then the pipeline assumes that the reads are enriched for MtDNA and hence the `nu_mt` and `cn_mt` steps should be disabled with a `no`. In this mode BBMap `reformat` runs with a 100 GB Java heap; set the optional key `javamem = <GB>` to change it.

## Output

The MitoSAlt outputs consists of bam and bigwig files (`bam`, `bw` directory) for visualization of reads coverage along with location of breakpoints in bed format and a `.breakpoint` file (`indel` directory) which catalogs the breakpoint positions as

chromosome, read name, size, start, end, fragment1 length, fragment2 length, whether paired read maps within threshold distance, distance to paired read, read mapping inverse.

The last column tells whether the split read fragments are mapped in inverse orientation where the first fragment maps at a higher coordinate in the genome than the second. This is useful to identify duplications later. A tabular file clustering breakpoints representative of a given deletion or duplication (`.cluster` in `indel` directory) is also generated with the following columns

clusterid, read names in cluster, breakpoint starts, breakpoint ends, length fragment mapping to start position, length fragment mapping to end position, number of reads supporting breakpoint, number of wildtype reads overlapping breakpoints, estimated heteroplasmy.

The output is passed to a R script `delplot.R` which filters the predicted deletions/duplications based on their estimated heteroplasmy (percentage of mutated reads among mutated and WT reads at a given breakpoint; threshold `hplimit`, also a percentage, so the default 0.01 means 0.01%) and the final filtered data in tabular format (`indel` directory, `.tsv` suffix) along with a circular plot of the predicted deletions and duplications with a color code to represent the estimated heteroplasmy. The script also identifies potential repeat sequences at the boundary of breakpoint positions.

The final output `.tsv` file (`indel` directory) contains the following columns

| Column | Description |
|---|---|
| `sample` | Name of sample |
| `cluster.id` | Name of cluster grouping a set of reads with gapped alignments in a single deletion/duplication |
| `alt.reads` | Number of reads supporting breakpoints within cluster |
| `ref.reads` | Number of wildtype reads overlapping all the breakpoints within a cluster |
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

| Exit code | Meaning |
|---|---|
| 0 | Finished |
| 1 | Invalid input or configuration |
| 2 | A pipeline step failed |
| 3 | No MT reads or alignments left after a step (input or reference problem) |

A header-only `.tsv` file means no deletions/duplications passed the filters. Each run writes its full log to `log/<study name>.log` (overwritten by the next run with the same study name) and `log/<study name>.summary.tsv` with the status and read, cluster and event counts. See [CHANGELOG.md](CHANGELOG.md) for details.

A run succeeded only if the exit code is 0 and the summary says `status ok`. A summary left at `status running` means the process was killed, e.g. by the out-of-memory killer.
