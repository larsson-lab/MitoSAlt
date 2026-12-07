#!/bin/bash
# MitoSAlt installer: non-interactive by default.
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
ROOT=$(pwd -P)
THREADS=${THREADS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)}
STEPS="HISAT BEDTOOLS BBMAP LAST SAMTOOL SAMBAMBA UCSC HUMAN HINDEX MOUSE MINDEX PLOTRIX RCB BIOSTRINGS"
for step in $STEPS; do
  if [[ -z ${!step:-} ]]; then printf -v "$step" '%s' yes; fi
done
FOLDER=${FOLDER:-no}
interactive=no
dry_run=no
usage() {
  cat <<'EOF'
Usage: ./setup.sh [--threads N] [--species human|mouse|both|none]
                  [--skip STEP] [--interactive] [--dry-run] [--help]
Defaults: all tools, both genomes and indexes, all R packages;
          CPU count for threads; preserve existing results.
Environment overrides: THREADS and any step below (yes/no).
Steps: HISAT BEDTOOLS BBMAP LAST SAMTOOL SAMBAMBA UCSC
       HUMAN HINDEX MOUSE MINDEX PLOTRIX RCB BIOSTRINGS
FOLDER=no is retained for compatibility; FOLDER=yes is rejected
because deleting analysis results is unsafe. Clean manually if needed.
Existing tool directories are reused; remove individual tools manually
if they must be rebuilt. Genome/index steps run when selected.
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
[[ $FOLDER == no ]] || die 'Automatic removal of existing results is disabled'
for step in $STEPS; do
  case ${!step} in yes|no) ;; *) die "$step must be yes or no" ;; esac
done
printf 'Installation plan (threads=%s):\n' "$THREADS"
for step in $STEPS; do printf '  %s=%s\n' "$step" "${!step}"; done
[[ $dry_run == no ]] || exit 0
if [[ $HISAT == yes || $SAMBAMBA == yes || $UCSC == yes ]]; then
  [[ $(uname -s) == Linux && $(uname -m) == x86_64 ]] || die 'Selected prebuilt tools require Linux x86_64; use a compatible Linux environment or skip and supply them manually.'
fi
mkdir -p bam bin bw genome indel log plot tab
exec > >(tee -a log/setup.log) 2> >(tee -a log/setup.log >&2)
WORK=$(mktemp -d)
trap 'rm -rf -- "$WORK"' EXIT
TMPFILE=$WORK/download
now=$(date)
# Reuse existing tool directories rather than nesting or overwriting them.
for pair in HISAT:hisat2 BEDTOOLS:bedtools2 BBMAP:bbmap LAST:last SAMTOOL:samtools; do
  step=${pair%%:*}; target=${pair#*:}
  if [[ ${!step} == yes && -e bin/$target ]]; then
    printf 'Reusing bin/%s (remove manually to reinstall)\n' "$target"
    printf -v "$step" '%s' no
  fi
done

#SOFTWARES
HISAT2_URL=https://github.com/DaehwanKimLab/hisat2/archive/refs/tags/v2.2.3.tar.gz
HISAT2_V=hisat2-2.2.3
BBMAP_URL=https://downloads.sourceforge.net/project/bbmap/BBMap_39.26.tar.gz
BBMAP_V=bbmap
#LAST_URL=http://last.cbrc.jp/last-941.zip
#LAST_V=last-941
LAST_URL=https://gitlab.com/mcfrith/last/-/archive/1650/last-1650.tar.gz
LAST_V=last-1650

#BAM BED PROCESSING
BEDTOOLS2_URL=https://github.com/arq5x/bedtools2/releases/download/v2.31.1/bedtools-2.31.1.tar.gz
BEDTOOLS2_V=bedtools2
SAMTOOLS_URL=https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2
SAMTOOLS_V=samtools-1.21
SAMBAMBA_URL=https://github.com/biod/sambamba/releases/download/v1.0.1/sambamba-1.0.1-linux-amd64-static.gz
SAMBAMBA_V=sambamba

#UCSC
BG2BW_URL=http://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64.v369/bedGraphToBigWig
BG2BW_V=bedGraphToBigWig
FASR_URL=http://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64.v369/faSomeRecords
FASR_V=faSomeRecords
FASZ_URL=http://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64.v369/faSize
FASZ_V=faSize

#R PACKAGES
PLOTRIX_URL=https://cran.r-project.org/src/contrib/Archive/plotrix/plotrix_3.8-4.tar.gz
PLOTRIX_V=plotrix_3.8-4.tar.gz
#CRAN MOVES A RELEASE TO Archive/ WHEN A NEWER ONE COMES OUT
RCB_URL=https://cran.r-project.org/src/contrib/RColorBrewer_1.1-3.tar.gz
RCB_ARCHIVE_URL=https://cran.r-project.org/src/contrib/Archive/RColorBrewer/RColorBrewer_1.1-3.tar.gz
RCB_V=RColorBrewer_1.1-3.tar.gz

#GENOME DATA
HG19_URL=https://www.dropbox.com/s/e1xwzye9hieewxz/human_g1k_v37.fasta.gz
HG19_V=hg19_g1k.fasta
MTRCRS_V=human_mt_rCRS.fasta
HG19S_V=hg19_g1k.size
M38_URL=ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/635/GCF_000001635.26_GRCm38.p6/GCF_000001635.26_GRCm38.p6_genomic.fna.gz
M38_V=mm10.fasta
MTM_V=mouse_mt.fasta
M38S_V=mm10.size


#DOWNLOAD AND CONFIGURE SOFTWARES REQUIRED

log "Installing Hisat2"
if [ "$HISAT" == "yes" ]; then
wget -O "$TMPFILE" "$HISAT2_URL"
tar xzf "$TMPFILE" -C "$ROOT"
rm "$TMPFILE"
make -j "$THREADS" -C "$HISAT2_V"
#THESE WRAPPERS CALL "python", WHICH MANY SYSTEMS NO LONGER PROVIDE
sed -i '1s|^#!/usr/bin/env python$|#!/usr/bin/env python3|' "$HISAT2_V"/hisat2-build "$HISAT2_V"/hisat2-inspect
mv "$HISAT2_V" bin/hisat2
fi

log "Installing Bedtools"
if [ "$BEDTOOLS" == "yes" ]; then
wget -O "$TMPFILE" "$BEDTOOLS2_URL"
tar xfvz "$TMPFILE" -C "$ROOT"
rm "$TMPFILE"
make -j "$THREADS" -C "$BEDTOOLS2_V"/
mv "$BEDTOOLS2_V" bin/bedtools2
fi

log "Installing BBMap"
if [ "$BBMAP" == "yes" ]; then
wget -O "$TMPFILE" "$BBMAP_URL"
tar xfvz "$TMPFILE" -C "$ROOT/bin/"
rm "$TMPFILE"
fi


log "Installing LAST"
if [ "$LAST" == "yes" ]; then
    mkdir -p "$ROOT/third_party/last"
    wget -O "$TMPFILE" "$LAST_URL"
    tar xvzf "$TMPFILE" -C "$ROOT/third_party/last"
    rm "$TMPFILE"
    make -j "$THREADS" -C "$ROOT/third_party/last/$LAST_V"
    mv "$ROOT/third_party/last/$LAST_V" bin/last
fi

log "Installing Samtools"
if [ "$SAMTOOL" == "yes" ]; then
wget -O "$TMPFILE" "$SAMTOOLS_URL"
tar xfvj "$TMPFILE" -C "$ROOT"/
rm "$TMPFILE"
cd "$SAMTOOLS_V"
./configure
make -j "$THREADS"
cd ..
mv "$SAMTOOLS_V" bin/samtools
fi

log "Installing Sambamba"
if [ "$SAMBAMBA" == "yes" ]; then
wget -O "$TMPFILE" "$SAMBAMBA_URL"
gunzip -c "$TMPFILE" > bin/$SAMBAMBA_V
chmod 755 bin/$SAMBAMBA_V
rm "$TMPFILE"
fi

#GET UCSC UTILITIES
log "Installing UCSC"
if [ "$UCSC" == "yes" ]; then
wget -O "$TMPFILE" "$BG2BW_URL"
mv "$TMPFILE" bin/$BG2BW_V
chmod 755 bin/$BG2BW_V

wget -O "$TMPFILE" "$FASR_URL"
mv "$TMPFILE" bin/$FASR_V
chmod 755 bin/$FASR_V

wget -O "$TMPFILE" "$FASZ_URL"
mv "$TMPFILE" bin/$FASZ_V
chmod 755 bin/$FASZ_V
fi

#DOWNLOAD HUMAN GENOME AND EXTRACT MT GENOME
log "Download and index human genome"
if [ "$HUMAN" == "yes" ]; then
  wget -O "$TMPFILE" "$HG19_URL"
  gunzip -c "$TMPFILE" > genome/$HG19_V
  bin/$FASZ_V -detailed genome/$HG19_V|egrep -v 'GL|MT' > genome/$HG19S_V
  rm "$TMPFILE"

  echo 'MT' > "$WORK/records"
  bin/$FASR_V genome/$HG19_V "$WORK/records" genome/$MTRCRS_V
  rm "$WORK/records"
fi

#BUILD HUMAN INDEXES
if [ "$HINDEX" == "yes" ]; then
  bin/hisat2/hisat2-build -p "$THREADS" genome/$HG19_V genome/hg19_g1k
  bin/last/bin/lastdb -uNEAR  genome/human_mt_rCRS genome/$MTRCRS_V
  bin/samtools/samtools faidx genome/$HG19_V
  bin/samtools/samtools faidx genome/$MTRCRS_V
fi

#DOWNLOAD MOUSE GENOME AND EXTRACT MT GENOME
log "Download and index mouse genome"
if [ "$MOUSE" == "yes" ]; then
  wget -O "$TMPFILE" "$M38_URL"
  gunzip -c "$TMPFILE" > genome/$M38_V
  bin/$FASZ_V -detailed genome/$M38_V|fgrep NC|fgrep -v 'NC_005089.1' > genome/$M38S_V
  rm "$TMPFILE"

  echo 'NC_005089.1' > "$WORK/records"
  bin/$FASR_V genome/$M38_V "$WORK/records" genome/$MTM_V
  rm "$WORK/records"
fi

#BUILD MOUSE INDEXES
if [ "$MINDEX" == "yes" ]; then
  bin/hisat2/hisat2-build -p "$THREADS" genome/$M38_V genome/mm10
  bin/last/bin/lastdb -uNEAR  genome/mouse_mt genome/$MTM_V
  bin/samtools/samtools faidx genome/$M38_V
  bin/samtools/samtools faidx genome/$MTM_V
fi

#INSTALL PLOTRIX
log "Install R packages"
if [ "$PLOTRIX" == "yes" ]; then
  wget -O "$WORK/$PLOTRIX_V" "$PLOTRIX_URL"
  R CMD INSTALL -l bin "$WORK/$PLOTRIX_V"
fi

#INSTALL RCOLORBREWER
if [ "$RCB" == "yes" ]; then
  wget -O "$WORK/$RCB_V" "$RCB_URL" || wget -O "$WORK/$RCB_V" "$RCB_ARCHIVE_URL"
  R CMD INSTALL -l bin "$WORK/$RCB_V"
fi

#INSTALL BIOSTRINGS: BIOCONDUCTOR RELEASES ARE TIED TO R VERSIONS, SO BIOCMANAGER PICKS THE ONE FOR THIS R
if [ "$BIOSTRINGS" == "yes" ]; then
  Rscript -e 'install.packages("BiocManager", lib = "bin", repos = "https://cloud.r-project.org")' \
          -e '.libPaths(c("bin", .libPaths())); BiocManager::install("Biostrings", lib = "bin", update = FALSE, ask = FALSE)'
  #install.packages ONLY WARNS WHEN AN INSTALL FAILS
  Rscript -e '.libPaths(c("bin", .libPaths())); library(Biostrings)' >/dev/null || die 'Biostrings installation failed, see log/setup.log'
fi

log "Setup finished!"
