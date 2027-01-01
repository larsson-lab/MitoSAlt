#!/usr/bin/env bash
# Installs reference genomes and builds their indexes; tools come from environment.yml.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage: ./setup.sh [--preset hg19_g1k|mm10 | --species human|mouse|both|none]
                  [--skip STEP] [--interactive] [options]
       ./setup.sh --fasta PATH|URL --mt CONTIG --name NAME [options]
Installs nuclear + MT genomes, their MT genomes and indexes in DIR/genome/.
Run it in the MitoSAlt environment (environment.yml), which provides the tools.
Defaults: both genomes and indexes; CPU count for threads.
  --preset NAME   hg19_g1k (same as --species human) or mm10 (--species mouse)
  --fasta FILE    any nuclear + MT genome, path or URL, plain or gzip
  --mt CONTIG     name of the MT contig in the FASTA
  --name NAME     name of the installed files
  --dbdir DIR     where genome/ is created (default: the MitoSAlt directory)
  --threads N     threads for the HISAT2 index
  --dry-run       print the plan and stop
  --help
Environment overrides: THREADS and any step below (yes/no).
Steps: HUMAN HINDEX MOUSE MINDEX
EOF
}
die() { printf 'Error: %s\n' "$*" >&2; exit 1; }
log() { printf '%s: %s\n' "$(date '+%Y-%m-%d %H:%M:%S %z')" "$*"; }
is_url() { [[ $1 =~ ^(https?|ftp):// ]]; }

THREADS=${THREADS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)}
STEPS="HUMAN HINDEX MOUSE MINDEX"
for step in $STEPS; do
  if [[ -z ${!step:-} ]]; then printf -v "$step" '%s' yes; fi
done
interactive=no dry_run=no steps_option='' fasta='' mt='' name=''
dbdir=$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")

while [[ $# -gt 0 ]]; do
  case $1 in
    --preset|--species|--skip|--fasta|--mt|--name|--dbdir|--threads)
      [[ -n ${2:-} ]] || die "$1 needs a value" ;;
  esac
  case $1 in --preset|--species|--skip|--interactive) steps_option=$1 ;; esac
  case $1 in
    --help|-h) usage; exit 0 ;;
    --preset|--species)
      case $1:$2 in
        --species:human|--preset:hg19_g1k) HUMAN=yes; HINDEX=yes; MOUSE=no; MINDEX=no ;;
        --species:mouse|--preset:mm10) HUMAN=no; HINDEX=no; MOUSE=yes; MINDEX=yes ;;
        --species:both) HUMAN=yes; HINDEX=yes; MOUSE=yes; MINDEX=yes ;;
        --species:none) HUMAN=no; HINDEX=no; MOUSE=no; MINDEX=no ;;
        *) die "Unknown ${1#--}: $2" ;;
      esac
      shift ;;
    --skip)
      [[ $2 =~ ^[A-Z]+$ ]] || die "Unknown step: $2"
      case " $STEPS " in *" $2 "*) printf -v "$2" '%s' no ;; *) die "Unknown step: $2" ;; esac
      shift ;;
    --fasta) fasta=$2; shift ;;
    --mt) mt=$2; shift ;;
    --name) name=$2; shift ;;
    --dbdir) dbdir=$2; shift ;;
    --threads) THREADS=$2; shift ;;
    --interactive) interactive=yes ;;
    --dry-run) dry_run=yes ;;
    *) die "Unknown option: $1" ;;
  esac
  shift
done

if [[ -n $fasta$mt$name ]]; then
  [[ -z $steps_option ]] || die "$steps_option cannot be used with --fasta, --mt and --name"
  [[ -n $fasta && -n $mt && -n $name ]] || die '--fasta, --mt and --name are needed together'
  [[ $name =~ ^[A-Za-z0-9_][A-Za-z0-9._-]*$ ]] || die "--name may only contain letters, digits, '.', '_' and '-'"
  is_url "$fasta" || [[ -s $fasta ]] || die "--fasta: file not found or empty: $fasta"
  HUMAN=no HINDEX=no MOUSE=no MINDEX=no
fi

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
printf 'Setup plan (threads=%s, genomes in %s/genome):\n' "$THREADS" "$dbdir"
if [[ -n $fasta ]]; then
  printf '  %s=%s\n' name "$name" mt "$mt" fasta "$fasta"
else
  for step in $STEPS; do printf '  %s=%s\n' "$step" "${!step}"; done
fi
[[ $dry_run == no ]] || exit 0

missing=''
need='samtools gzip faSize faSomeRecords'
if [[ -n $fasta || $HINDEX == yes || $MINDEX == yes ]]; then need+=' hisat2-build lastdb'; fi
if is_url "$fasta" || [[ $HUMAN == yes || $MOUSE == yes ]]; then need+=' wget'; fi
for tool in $need; do
  command -v "$tool" >/dev/null || missing+=" $tool"
done
[[ -z $missing ]] || die "Not in PATH:$missing. Activate the MitoSAlt environment (environment.yml) first."

mkdir -p -- "$dbdir/genome" "$dbdir/log" && [[ -w $dbdir/genome && -w $dbdir/log ]] || die "Cannot write to $dbdir, choose another directory with --dbdir"
dbdir=$(cd -- "$dbdir" && pwd)
out=$dbdir/genome
work=$(mktemp -d "$out/.setup.XXXXXX")
trap 'rm -rf -- "$work"' EXIT

# Writes the FASTA to $work/genome.fasta
get_fasta() {
  local src file=$work/source rc=0
  if is_url "$fasta"; then
    while read -r src; do
      log "Download $src"
      if wget -nv -O "$file" "$src"; then break; fi
      rm -f "$file"
    done <<< "$fasta"
    [[ -s $file ]] || die 'Download failed'
  else
    file=$fasta
  fi
  if [[ $(head -c 2 "$file" | od -An -tx1 | tr -d ' \n') == 1f8b ]]; then
    # Exit 2 is a warning: the 1000 Genomes file has trailing data after the gzip stream
    gzip -dc < "$file" > "$work/genome.fasta" || rc=$?
    [[ $rc -eq 0 || $rc -eq 2 ]] || die "Cannot decompress $file"
  else
    cp -- "$file" "$work/genome.fasta"
  fi
  rm -f "$work/source"
}

# Installs $name.fasta, its .size file (contigs matching $1, without the MT one) and $mt_name.fasta
install_genome() {
  local keep=$1
  log "Install $name in $out"
  get_fasta
  samtools faidx "$work/genome.fasta"
  awk -F '\t' -v mt="$mt" '$1 == mt {found = 1} END {exit !found}' "$work/genome.fasta.fai" ||
    die "No contig '$mt' in the FASTA, first contigs: $(head -5 "$work/genome.fasta.fai" | cut -f 1 | paste -sd ' ' -)"
  printf '%s\n' "$mt" > "$work/records"
  faSomeRecords "$work/genome.fasta" "$work/records" "$work/mt.fasta"
  faSize -detailed "$work/genome.fasta" | awk -F '\t' -v mt="$mt" -v keep="$keep" '$1 != mt && $1 ~ keep' > "$work/genome.size"
  mv -f "$work/genome.fasta" "$out/$name.fasta"
  mv -f "$work/genome.size" "$out/$name.size"
  mv -f "$work/mt.fasta" "$out/$mt_name.fasta"
}

index_genome() {
  log "Build the indexes of $name"
  local file
  for file in "$out/$name.fasta" "$out/$mt_name.fasta"; do
    [[ -s $file ]] || die "$file not found, install the genome first"
  done
  samtools faidx "$out/$name.fasta"
  samtools faidx "$out/$mt_name.fasta"
  lastdb -uNEAR "$out/$mt_name" "$out/$mt_name.fasta"
  hisat2-build -q -p "$THREADS" "$out/$name.fasta" "$out/$name"

  log "Installed $name. Configuration:"
  cat <<EOF
hsindex = genome/$name
faindex = genome/$name.fasta.fai
lastindex = genome/$mt_name
mtfaindex = genome/$mt_name.fasta.fai
gsize = genome/$name.size
MT_fasta = genome/$mt_name.fasta
dbdir = $dbdir
refchr = $mt
msize = $(cut -f 2 "$out/$mt_name.fasta.fai")
EOF
}

run_steps() {
  if [[ -n $fasta ]]; then
    mt_name=${name}_mt
    install_genome .
    index_genome
    return
  fi
  # Sources are tried in order
  name=hg19_g1k mt=MT mt_name=human_mt_rCRS
  fasta='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/human_g1k_v37.fasta.gz
https://ftp-trace.ncbi.nih.gov/1000genomes/ftp/technical/reference/human_g1k_v37.fasta.gz'
  if [[ $HUMAN == yes ]]; then install_genome '^([0-9]+|X|Y)$'; fi
  if [[ $HINDEX == yes ]]; then index_genome; fi

  name=mm10 mt=NC_005089.1 mt_name=mouse_mt
  fasta=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/635/GCF_000001635.26_GRCm38.p6/GCF_000001635.26_GRCm38.p6_genomic.fna.gz
  if [[ $MOUSE == yes ]]; then install_genome '^NC_'; fi
  if [[ $MINDEX == yes ]]; then index_genome; fi
  log 'Setup finished'
}
run_steps 2>&1 | tee -a "$dbdir/log/setup.log"
