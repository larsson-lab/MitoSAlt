#!/usr/bin/env bash
# Downloads the reference genomes and builds their indexes; tools come from environment.yml.
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
THREADS=${THREADS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)}
STEPS="HUMAN HINDEX MOUSE MINDEX"
for step in $STEPS; do
  if [[ -z ${!step:-} ]]; then printf -v "$step" '%s' yes; fi
done
interactive=no
dry_run=no

usage() {
  cat <<'EOF'
Usage: ./setup.sh [--threads N] [--species human|mouse|both|none]
                  [--skip STEP] [--interactive] [--dry-run] [--help]
Downloads the reference genomes and builds their indexes in genome/.
Run it in the MitoSAlt environment (environment.yml), which provides the tools.
Defaults: both genomes and indexes; CPU count for threads.
Environment overrides: THREADS and any step below (yes/no).
Steps: HUMAN HINDEX MOUSE MINDEX
EOF
}
die() { printf 'Error: %s\n' "$*" >&2; exit 1; }
log() { printf '[%s]\x1b[97;41m %s\x1b[m\n' "$(date '+%Y-%m-%d %H:%M:%S %z')" "$*"; }

while [[ $# -gt 0 ]]; do
  case $1 in
    --help|-h) usage; exit 0 ;;
    --threads) [[ $# -ge 2 ]] || die 'Missing thread count'; THREADS=$2; shift ;;
    --species)
      [[ $# -ge 2 ]] || die 'Missing species'; shift
      case $1 in
        human) HUMAN=yes; HINDEX=yes; MOUSE=no; MINDEX=no ;;
        mouse) HUMAN=no; HINDEX=no; MOUSE=yes; MINDEX=yes ;;
        both) HUMAN=yes; HINDEX=yes; MOUSE=yes; MINDEX=yes ;;
        none) HUMAN=no; HINDEX=no; MOUSE=no; MINDEX=no ;;
        *) die "Unknown species: $1" ;;
      esac ;;
    --skip)
      [[ $# -ge 2 ]] || die 'Missing step'; shift
      [[ $1 =~ ^[A-Z]+$ ]] || die "Unknown step: $1"
      case " $STEPS " in *" $1 "*) printf -v "$1" '%s' no ;; *) die "Unknown step: $1" ;; esac ;;
    --interactive) interactive=yes ;;
    --dry-run) dry_run=yes ;;
    *) die "Unknown option: $1" ;;
  esac
  shift
done

if [[ $interactive == yes ]]; then
  for step in $STEPS THREADS; do
    answer=''
    read -r -p "$step [${!step}]: " answer || true
    if [[ -n $answer ]]; then printf -v "$step" '%s' "$answer"; fi
  done
fi

[[ $THREADS =~ ^[1-9][0-9]*$ ]] || die 'THREADS must be a positive integer'
for step in $STEPS; do
  case ${!step} in yes|no) ;; *) die "$step must be yes or no" ;; esac
done
printf 'Setup plan (threads=%s):\n' "$THREADS"
for step in $STEPS; do printf '  %s=%s\n' "$step" "${!step}"; done
[[ $dry_run == no ]] || exit 0

missing=()
for tool in wget gunzip faSize faSomeRecords hisat2-build lastdb samtools; do
  command -v "$tool" >/dev/null || missing+=("$tool")
done
[[ ${#missing[@]} -eq 0 ]] || die "Not in PATH: ${missing[*]}. Activate the MitoSAlt environment (environment.yml) first."

mkdir -p bam bw genome indel log plot tab
exec > >(tee -a log/setup.log) 2> >(tee -a log/setup.log >&2)
WORK=$(mktemp -d)
trap 'rm -rf -- "$WORK"' EXIT
TMPFILE=$WORK/download

HG19_URL=https://www.dropbox.com/s/e1xwzye9hieewxz/human_g1k_v37.fasta.gz
HG19_V=hg19_g1k.fasta
MTRCRS_V=human_mt_rCRS.fasta
HG19S_V=hg19_g1k.size
M38_URL=ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/635/GCF_000001635.26_GRCm38.p6/GCF_000001635.26_GRCm38.p6_genomic.fna.gz
M38_V=mm10.fasta
MTM_V=mouse_mt.fasta
M38S_V=mm10.size

#DOWNLOAD HUMAN GENOME AND EXTRACT MT GENOME
log "Download and index human genome"
if [ "$HUMAN" == "yes" ]; then
  wget -O "$TMPFILE" "$HG19_URL"
  gunzip -c "$TMPFILE" > genome/$HG19_V
  faSize -detailed genome/$HG19_V | grep -Ev 'GL|MT' > genome/$HG19S_V
  rm "$TMPFILE"

  echo 'MT' > "$WORK/records"
  faSomeRecords genome/$HG19_V "$WORK/records" genome/$MTRCRS_V
  rm "$WORK/records"
fi

#BUILD HUMAN INDEXES
if [ "$HINDEX" == "yes" ]; then
  hisat2-build -p "$THREADS" genome/$HG19_V genome/hg19_g1k
  lastdb -uNEAR genome/human_mt_rCRS genome/$MTRCRS_V
  samtools faidx genome/$HG19_V
  samtools faidx genome/$MTRCRS_V
fi

#DOWNLOAD MOUSE GENOME AND EXTRACT MT GENOME
log "Download and index mouse genome"
if [ "$MOUSE" == "yes" ]; then
  wget -O "$TMPFILE" "$M38_URL"
  gunzip -c "$TMPFILE" > genome/$M38_V
  faSize -detailed genome/$M38_V | grep -F NC | grep -Fv 'NC_005089.1' > genome/$M38S_V
  rm "$TMPFILE"

  echo 'NC_005089.1' > "$WORK/records"
  faSomeRecords genome/$M38_V "$WORK/records" genome/$MTM_V
  rm "$WORK/records"
fi

#BUILD MOUSE INDEXES
if [ "$MINDEX" == "yes" ]; then
  hisat2-build -p "$THREADS" genome/$M38_V genome/mm10
  lastdb -uNEAR genome/mouse_mt genome/$MTM_V
  samtools faidx genome/$M38_V
  samtools faidx genome/$MTM_V
fi

log "Setup finished!"
