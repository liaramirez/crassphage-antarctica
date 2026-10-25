#!/bin/bash
#SBATCH -J presencia
#SBATCH -p general
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 24:00:00
#SBATCH -o presencia_%j.out

# ---------------------------------------------------------------------
# Presencia / ausencia de un genoma de referencia en un set de metagenomas.
# Reporta lecturas, lecturas por Gb, breadth y ventanas ocupadas.
#
# Uso:
#   sbatch --export=ALL,PROYECTO=PRJEB34461,RUNS=$HOME/runs_mios.txt,\
# REF=$HOME/cate_tipo.fa,MODO=sr,ETIQUETA=catellicoccus presencia_ref.slurm
#
# Variables:
#   PROYECTO  BioProject, para traer base_count de ENA
#   RUNS      archivo con un run accession por linea
#   REF       fasta de la referencia (uno o varios contigs)
#   MODO      sr | ont
#   ETIQUETA  nombre corto para el directorio de salida
#   MIN_ID    identidad minima      (defecto 0.95 sr / conviene 0.90 ont)
#   MIN_ALEN  largo alineado minimo (defecto 120 pb)
#   MIN_FRAC  fraccion alineada     (defecto 0.40)
#   FQDIR     cache de fastq        (defecto $HOME/fastq_cache)
#   GUARDAR   1 para conservar los fastq descargados y reutilizarlos
# ---------------------------------------------------------------------

set -euo pipefail

PROYECTO=${PROYECTO:?falta PROYECTO}
RUNS=${RUNS:?falta RUNS}
REF=${REF:?falta REF}
MODO=${MODO:-sr}
ETIQUETA=${ETIQUETA:-ref}
MIN_ID=${MIN_ID:-0.95}
MIN_ALEN=${MIN_ALEN:-120}
MIN_FRAC=${MIN_FRAC:-0.40}
FQDIR=${FQDIR:-$HOME/fastq_cache}
GUARDAR=${GUARDAR:-0}
OUT=${OUT:-$HOME/presencia_${ETIQUETA}_${PROYECTO}}

eval "$(micromamba shell hook --shell bash)"
micromamba activate crass
for t in minimap2 samtools fasterq-dump prefetch; do
  command -v "$t" >/dev/null || { echo "FALTA: $t"; exit 1; }
done
[[ -s "$REF"  ]] || { echo "no existe la referencia: $REF"; exit 1; }
[[ -s "$RUNS" ]] || { echo "no existe la lista: $RUNS"; exit 1; }

TMPD=${SLURM_TMPDIR:-/tmp/$USER/${SLURM_JOB_ID:-$$}}
mkdir -p "$OUT/bam" "$TMPD"
[[ "$GUARDAR" == "1" ]] && mkdir -p "$FQDIR"

if [[ "$MODO" == "ont" ]]; then PRESET=map-ont; else PRESET=sr; fi

RLEN=$(awk '!/^>/{s+=length($0)} END{print s}' "$REF")
NCTG=$(grep -c '^>' "$REF")
echo "[*] referencia: $ETIQUETA  $NCTG contigs  $RLEN pb"
echo "[*] modo $MODO  min_id $MIN_ID  min_alen $MIN_ALEN  min_frac $MIN_FRAC"

BC="$OUT/base_counts.tsv"
if [[ ! -s "$BC" ]]; then
  curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${PROYECTO}&result=read_run&fields=run_accession,base_count&format=tsv" \
    | tail -n +2 > "$BC" || true
fi

cat > "$TMPD/ident.awk" << 'AWK'
/^@/ { print; next }
{
  nm = -1
  for (i = 12; i <= NF; i++) if ($i ~ /^NM:i:/) { split($i, a, ":"); nm = a[3] }
  if (nm < 0) next
  cig = $6; alen = 0; qlen = 0
  while (match(cig, /[0-9]+[MIDNSHP=X]/)) {
    seg = substr(cig, RSTART, RLENGTH)
    op  = substr(seg, RLENGTH, 1)
    v   = substr(seg, 1, RLENGTH - 1) + 0
    if (op=="M" || op=="I" || op=="D" || op=="=" || op=="X") alen += v
    if (op=="M" || op=="I" || op=="S" || op=="H" || op=="=" || op=="X") qlen += v
    cig = substr(cig, RSTART + RLENGTH)
  }
  if (alen < MIN_ALEN) next
  if (qlen <= 0 || alen / qlen < MIN_FRAC) next
  if ((1 - nm / alen) < MIN_ID) next
  print
}
AWK

RES="$OUT/resumen.tsv"
printf "%-14s %7s %9s %11s %11s %9s %-14s\n" \
  run gb lecturas lect_por_gb breadth_pct ventanas veredicto > "$RES"

while read -r RUN; do
  [[ -z "$RUN" ]] && continue
  echo "=== $RUN ==="

  FQ="$TMPD/${RUN}.fastq"
  if [[ -s "$FQDIR/${RUN}.fastq" ]]; then
    echo "[*] usando fastq en cache"
    FQ="$FQDIR/${RUN}.fastq"
  else
    prefetch --max-size u -O "$TMPD" "$RUN"
    fasterq-dump --concatenate-reads --threads "$SLURM_CPUS_PER_TASK" \
                 --temp "$TMPD" --outdir "$TMPD" "$TMPD/$RUN"
    rm -rf "$TMPD/$RUN"
    if [[ "$GUARDAR" == "1" && -s "$FQ" ]]; then
      cp "$FQ" "$FQDIR/${RUN}.fastq"
      FQ="$FQDIR/${RUN}.fastq"
    fi
  fi
  [[ -s "$FQ" ]] || { echo "[!] sin fastq para $RUN, se omite"; continue; }

  GB=$(awk -v r="$RUN" '$1==r{printf "%.2f", $2/1e9}' "$BC")
  [[ -z "$GB" ]] && GB=$(awk 'NR%4==2{s+=length($0)} END{printf "%.2f", s/1e9}' "$FQ")

  BAM="$OUT/bam/${RUN}.bam"
  minimap2 -ax "$PRESET" --secondary=no -t "$SLURM_CPUS_PER_TASK" "$REF" "$FQ" 2>/dev/null \
    | samtools view -h -F 2308 - \
    | awk -v MIN_ID="$MIN_ID" -v MIN_ALEN="$MIN_ALEN" -v MIN_FRAC="$MIN_FRAC" -f "$TMPD/ident.awk" \
    | samtools sort -@ "$SLURM_CPUS_PER_TASK" -o "$BAM" -
  samtools index "$BAM"

  N=$(samtools view -c "$BAM")
  PORGB=$(awk -v n="$N" -v g="$GB" 'BEGIN{ printf "%.2f", (g>0? n/g : 0) }')

  BREADTH=0.00; VENT=0
  if [[ "$N" -gt 0 ]]; then
    BV=$(samtools depth -a "$BAM" \
         | awk -v L="$RLEN" 'BEGIN{nb=100} {if($3>0){c++; w[int((NR-1)*nb/L)]=1}}
                             END{n=0; for(k in w) n++; printf "%.2f %d", (L>0?100*c/L:0), n}')
    BREADTH=${BV% *}; VENT=${BV#* }
  fi

  VER=$(awk -v n="$N" -v b="$BREADTH" -v v="$VENT" 'BEGIN{
    if (n == 0)              { print "ausente";   exit }
    if (b >= 20 && v >= 20)  { print "PRESENTE";  exit }
    if (b >= 5  && v >= 10)  { print "traza";     exit }
    print "dudoso" }')

  printf "%-14s %7s %9s %11s %11s %9s %-14s\n" \
    "$RUN" "$GB" "$N" "$PORGB" "$BREADTH" "$VENT" "$VER" >> "$RES"

  [[ "$GUARDAR" == "1" ]] || rm -f "$TMPD/${RUN}.fastq"
done < "$RUNS"

echo
cat "$RES"
