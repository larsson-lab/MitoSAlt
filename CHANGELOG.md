# Changelog

## Unreleased

### Changed
- `setup.sh` downloads the human genome from the 1000 Genomes site instead of Dropbox; the sequence is the same.

### Added
- `setup.sh` installs any genome with `--fasta`, `--mt` and `--name`. `--preset hg19_g1k|mm10` is the same as `--species human|mouse`.
- `--dbdir` for `MitoSAlt.pl` (overrides the configuration key) and `setup.sh`.

## 1.1.3

### Changed
- Tools and R packages are installed with conda from `environment.yml` instead of by `setup.sh`. `setup.sh` now only downloads the reference genomes and builds their indexes.
- The shipped configurations call the tools by name from `PATH` instead of from `bin/`. Existing installations made by an older `setup.sh` need their own configuration with the `bin/` paths.
- UCSC tools 469 instead of v369.
- Single-end reads run with `MitoSAlt.pl --single-end` (or `--se`). `MitoSAlt_SE.pl` is kept and runs `MitoSAlt.pl --single-end`, so paired and single end share one script.
- Single-end runs keep `tmp_<study name>.bg` when `rmtmp = no`, as paired-end runs do.

### Added
- Tests run in GitHub Actions on every push and pull request.
- Optional configuration key `dbdir`: relative database paths (`hsindex`, `faindex`, `lastindex`, `mtfaindex`, `gsize`, `MT_fasta`) are read from this directory instead of the working directory. Absolute paths are used as given; a `dbdir` that is not a directory stops the run with exit code 1. Empty or missing keeps the current behaviour. Not in the shipped configuration files yet.

### Fixed
- **Changes results:** when both mates of a pair align at the same place (fragments shorter than a read), both are kept. The duplicate check ignored the mate, so mate 2 was dropped.
- **Changes results:** reference reads are counted at each breakpoint separately. A read spanning both breakpoints of an event shorter than a read used to count only at the start, so `ref.reads` was about halved and heteroplasmy overestimated (a simulated 50 bp deletion at 20%: 26.2% before, 19.9% now).
- A rerun with the same study name after a failed run no longer stops at `samtools merge` because `tmp_final_<study name>.bam` exists. The rerun overwrites the temporary files of the failed run and lists them in a warning.
- `split_distance_threshold` now also applies to reads aligned in three pieces across position 1, which used a fixed 5.
- Reads aligned in three pieces across position 1, where one kept piece lies inside the other, get the breakpoints of the mirrored case. Before, the breakpoints and size were computed with the formula for the opposite nesting.
- Reads aligned in three pieces whose two pieces at position 1 are not next to each other in the read are skipped; the log and `three_piece_reads_skipped` in the run summary give their number. Before, their breakpoints depended on the read processed before them and could change from run to run.
- `o_mt = yes` with `nu_mt = no` and `enriched = no` stops with exit 1: no step mapped the reads, and `i_del` used an existing `tab/<study name>.tab.gz`. The STEPS error names each broken rule.
- Runs with only `i_del` no longer need the FASTQ files to exist.
- When copy number estimation finds no nuclear reads, the message first advises `cn_mt = no` for input with only MT reads.
- With `cn_mt = yes`, contigs in `gsize` that are not in `faindex` stop the run with exit 1 before mapping; `sambamba` crashed on them.
- With `cn_mt = yes`, a `gsize` that lists `refchr` stops the run with exit 1: random regions on MT made MT-only input look nuclear.
- `delplot.R` finds the repeat at the breakpoints (`seq` column) for any `flank`; the search window was fixed to `flank = 15`.

## 1.1.2

Error handling and robustness. Results for valid input are unchanged; runs that previously finished silently with missing or incomplete results now stop with an error.

`setup.sh` now runs non-interactively by default, supports optional command-line arguments to customise its behaviour, and writes logs to `log/`

### Upgrade notes
- A run succeeded only if the exit code is 0 and `log/<study name>.summary.tsv` says `status ok`. Failed runs exit with 1, 2 or 3 instead of 0; wrappers that relied on exit code 0 should check both.
- Runs can now stop where they previously continued: non-numeric configuration values, missing tools or reference files, a `refchr` that is not in the reference indexes, a failed command, write or read, no reads or alignments after a step, missing copy number coverage, or inconsistent intermediate files.
- `log/<study name>.log` is overwritten by each run instead of appended to; back it up before re-running with the same study name.
- The scripts are now `MitoSAlt.pl` and `MitoSAlt_SE.pl`; `MitoSAlt1.1.1.pl` and `MitoSAlt_SE1.1.1.pl` are removed.
- The version is read from the `VERSION` file.
- The `.tsv` `sample` column holds the sample name without `indel/`.
- Cluster IDs are `cluster<start>_<end>`.
- `evalue_threshold` is renamed `mismap_threshold`: it has always filtered on the LAST mismap probability. The old name still works, with a warning.
- `sizelimit` is retired: it was never used. Configurations that still set it run, with a warning. `delplot.R` no longer takes it as an argument.

### Added
- Exit codes: 0 success, 1 invalid input or configuration, 2 a pipeline step failed, 3 no MT reads or alignments left after a step (an input or reference problem, not a negative result).
- Run summary `log/<study name>.summary.tsv`, one `key<TAB>value` per line. It is written as `status running` at the start and replaced on success or failure, so a summary left at `running` means the process was killed. Keys: `status` (running/ok/failed), `exit_code`, `message` (failed runs), `version`, `sample` (the study name), `mt_reads` (reads on the MT contig in the nuclear+MT alignment), `mt_alignments` (alignments in the MT BAM), `mt_mean_depth` (mean coverage of the MT contig, to judge whether a run without events had enough coverage), `split_reads` (lines in `.breakpoint`), `clusters` (lines in `.cluster`), `events_reported` (rows in `.tsv`), `warnings` (Perl warnings during the run). Keys for steps that did not run are omitted.
- The final `.tsv` is always written; a header-only file means no events passed the filters.
- Checks before running: arguments, configuration keys, STEPS values, numeric parameter values, tools, indexes and reference files for the enabled steps, and that `refchr` is a contig in the reference indexes. Missing configuration or FASTQ files are reported in the log and summary.
- Optional configuration key `javamem` (GB, default 100) for the BBMap `reformat` Java heap in enriched mode, previously fixed at 100 GB; same key as the nf-core/raredisease patch.
- `--version` option.
- Optional delplot.R arguments for the plot and TSV output directories.
- Tests in `t/`, run with `prove t/`; see `t/README.md`.

### Changed
- One log per run, `log/<study name>.log`, also shown on the terminal. It starts with the version, command, host and working directory and holds the messages of the run and the output of every tool, including HISAT2 and BBMap, which previously wrote only to the file. Perl warnings are marked `WARNING:`; R warnings are printed as they occur.
- Every external command runs with `pipefail` and the pipeline stops on the first failure, instead of finishing with exit code 0. Temporary files are kept when a run fails.
- Perl errors and SIGINT/SIGTERM/SIGHUP end the run with exit code 2 and a summary.
- delplot.R is run with Rscript from the script directory; its messages go to the run log instead of `delplot.Rout`.
- delplot.R stops with a message when an R package is missing, instead of installing packages during a run.
- Output directories are created automatically.
- README and configs: `hplimit` is a percentage (0.01 = 0.01%).
- `.breakpoint` columns 6-7 hold the lengths of the two fragments kept for reads split in three.
- `score_threshold` is also passed to `lastal` (`-e`) instead of a fixed 80, and must be a whole number.
- `delplot.R` checks the number and types of its arguments and prints its usage, so a call in the old argument order stops.
- `setup.sh` installs Biostrings (new step `BIOSTRINGS`), which `delplot.R` needs; the README lists the R packages.
- README: the tool versions `setup.sh` installs and the versions the tests run with.
- `setup.sh` installs the tool versions the tests run with: HISAT2 2.2.3 (now compiled), BBMap 39.26, bedtools 2.31.1, samtools 1.21, sambamba 1.0.1, plotrix 3.8-4, RColorBrewer 1.1-3. LAST stays at 1650. HISAT2 index building no longer needs a `python` command.

### Fixed
- Writing and reading of `.breakpoint`, `.bed`, `.cluster`, the temporary files and the summary are checked, so a full disk or read error stops the run instead of leaving truncated files. The summary is written to a temporary file and renamed. Commands whose output is read directly (read naming detection, the MT alignment count) are checked with `pipefail` too.
- BBMap `reformat` (enriched mode) runs with `eoom`, so a Java out-of-memory error during the run exits non-zero instead of possibly leaving a truncated FASTQ.
- Read naming (paired `/1`, `/2` or unpaired) is detected from the first alignment row of `tab/<study name>.tab.gz`, instead of its last line, which could be a comment; the run stops when that row has fewer than 12 columns.
- The copy number step (cn_mt) stops with a message when no random regions are generated from `gsize` (exit code 2), when there are no nuclear reads in them, e.g. for MT-only input (exit code 3), or when `sambamba depth window` writes no coverage rows (exit code 2). Previously `bedtools groupby` reported the missing input but exited 0, so a line was silently missing from `.cnmt.txt`.
- delplot.R stops when clusters have no reads in the `.breakpoint` file, instead of writing a header-only `.tsv` that looks like a negative result.
- A `plot/<study name>.pdf` from an earlier run is removed before plotting, so it cannot be mistaken for this run's result.
- `rmtmp = yes` removes this run's temporary files by exact name, instead of with the pattern `tmp_<study name>*`, which also removed the files of other runs in the same directory (e.g. `S1` removed those of `S10`).
- Host shell startup files given in `BASH_ENV`/`ENV` (e.g. an lmod setup passed through by Singularity) are no longer run for every command.
- `insall.packages` typo in delplot.R.
- README: script names, the `hsindex` key, the `lastdb` path, the alignment table file name and the `.tsv` column names now match the code.
- `config_mouse.txt` points to the current LAST paths.
- Start and end cluster numbers that joined to the same ID no longer merge two events into one.

## 1.1.1

- Improved detection of split reads which span the origin of replication as well as contain a deletion/duplication.
