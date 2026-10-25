#!/bin/bash
#SBATCH -J crass_panel
#SBATCH -p general
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 24:00:00
#SBATCH -o crasspanel_%j.out

# ---------------------------------------------------------------------
# Mapeo competitivo de metagenomas contra el panel crAssphage
#   grupos del panel: HUMANO | CRASSVIRALES | ANTARTICO
#   una sola pasada, sin filtro de MAPQ
#
# Uso:
#   sbatch --export=ALL,PROYECTO=PRJNA1161573,RUNS=$HOME/runs.txt,MODO=ont,MIN_ID=0.90 crass_panel.slurm
#
# Variables:
#   PROYECTO  accesion del BioProject (para traer base_count de ENA)
#   RUNS      archivo con un run accession por linea
#   MODO      sr | ont
#   MIN_ID    identidad minima (0.95 para Illumina, 0.90 para Nanopore)
#   MIN_ALEN  largo alineado minimo en pb (defecto 120)
#   MIN_FRAC  fraccion minima de la lectura que alinea (defecto 0.40)
#   FQDIR     cache de fastq        (defecto $HOME/fastq_cache)
#   GUARDAR   1 para conservar los fastq descargados y reutilizarlos
#   OUT       directorio de salida   (por defecto $HOME/crass_$PROYECTO)
#   PANEL     fasta del panel        (por defecto $HOME/panel_crass.fa)
# ---------------------------------------------------------------------

set -euo pipefail

PROYECTO=${PROYECTO:?falta PROYECTO}
RUNS=${RUNS:?falta RUNS}
MODO=${MODO:-sr}
MIN_ID=${MIN_ID:-0.95}
MIN_ALEN=${MIN_ALEN:-120}
MIN_FRAC=${MIN_FRAC:-0.40}
OUT=${OUT:-$HOME/crass_${PROYECTO}}
PANEL=${PANEL:-$HOME/panel_crass.fa}
FQDIR=${FQDIR:-$HOME/fastq_cache}
GUARDAR=${GUARDAR:-0}

eval "$(micromamba shell hook --shell bash)"
micromamba activate crass

for t in minimap2 samtools fasterq-dump prefetch; do
  command -v "$t" >/dev/null || { echo "FALTA: $t"; exit 1; }
done
[[ -s "$PANEL" ]] || { echo "no existe el panel: $PANEL"; exit 1; }
[[ -s "$RUNS"  ]] || { echo "no existe la lista: $RUNS";  exit 1; }

TMPD=${SLURM_TMPDIR:-/tmp/$USER/${SLURM_JOB_ID:-$$}}
mkdir -p "$OUT/bam" "$TMPD"
[[ "$GUARDAR" == "1" ]] && mkdir -p "$FQDIR"

if [[ "$MODO" == "ont" ]]; then PRESET=map-ont; else PRESET=sr; fi

echo "[*] proyecto $PROYECTO  modo $MODO  min_id $MIN_ID  min_alen $MIN_ALEN  min_frac $MIN_FRAC"
if [[ "$GUARDAR" == "1" ]]; then
  echo "[*] cache de fastq activo en $FQDIR"
else
  echo "[*] cache de escritura desactivado (GUARDAR=0); se leera de $FQDIR si ya hay archivos"
fi
echo "[*] panel: $(grep -c '^>' "$PANEL") secuencias"
grep '^>' "$PANEL" | cut -d'|' -f1 | sort | uniq -c

# --- referencia humana sola, para breadth y ventanas -----------------
SOLO="$OUT/humano_solo.fa"
[[ -s "$SOLO" ]] || awk '/^>/{k=($0 ~ /^>HUMANO\|/)} k' "$PANEL" > "$SOLO"
GLEN=$(awk '!/^>/{s+=length($0)} END{print s}' "$SOLO")
echo "[*] referencia humana: $GLEN pb"
[[ "$GLEN" -gt 0 ]] || { echo "la referencia humana quedo vacia"; exit 1; }

# --- profundidad por corrida, desde ENA ------------------------------
BC="$OUT/base_counts.tsv"
if [[ ! -s "$BC" ]]; then
  curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${PROYECTO}&result=read_run&fields=run_accession,base_count&format=tsv" \
    | tail -n +2 > "$BC" || true
fi

# --- filtro de identidad desde CIGAR + tag NM ------------------------
cat > "$TMPD/ident.awk" << 'AWK'
# Conserva una lectura solo si cumple las tres condiciones:
#   identidad >= MIN_ID        (sobre la region alineada)
#   largo alineado >= MIN_ALEN (en pb)
#   fraccion alineada >= MIN_FRAC
# Las dos ultimas descartan anclajes diminutos con recorte blando masivo,
# que pasan el filtro de identidad con 1.00 por alinear solo 30-40 pb.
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
    if (op == "M" || op == "I" || op == "D" || op == "=" || op == "X") alen += v
    if (op == "M" || op == "I" || op == "S" || op == "H" || op == "=" || op == "X") qlen += v
    cig = substr(cig, RSTART + RLENGTH)
  }

  if (alen < MIN_ALEN) next
  if (qlen <= 0 || alen / qlen < MIN_FRAC) next
  if ((1 - nm / alen) < MIN_ID) next
  print
}
AWK

RES="$OUT/resumen.tsv"
printf "%-14s %6s %8s %8s %10s %8s %10s %9s %-22s\n" \
  run gb clado humano crassvir antart breadth_pct ventanas veredicto > "$RES"

# --- bucle principal -------------------------------------------------
while read -r RUN; do
  [[ -z "$RUN" ]] && continue
  echo "=== $RUN ==="

  FQ="$TMPD/${RUN}.fastq"
  if [[ -s "$FQDIR/${RUN}.fastq" ]]; then
    echo "[*] usando fastq en cache: $FQDIR/${RUN}.fastq"
    FQ="$FQDIR/${RUN}.fastq"
  elif [[ ! -s "$FQ" ]]; then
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
  minimap2 -ax "$PRESET" --secondary=no -t "$SLURM_CPUS_PER_TASK" "$PANEL" "$FQ" 2>/dev/null \
    | samtools view -h -F 2308 - \
    | awk -v MIN_ID="$MIN_ID" -v MIN_ALEN="$MIN_ALEN" -v MIN_FRAC="$MIN_FRAC" -f "$TMPD/ident.awk" \
    | samtools sort -@ "$SLURM_CPUS_PER_TASK" -o "$BAM" -
  samtools index "$BAM"

  H=$(samtools view  "$BAM" | awk '$3 ~ /^HUMANO\|/'       | wc -l)
  CV=$(samtools view "$BAM" | awk '$3 ~ /^CRASSVIRALES\|/' | wc -l)
  AN=$(samtools view "$BAM" | awk '$3 ~ /^ANTARTICO\|/'    | wc -l)
  CLADO=$((H + CV))

  BREADTH=0.00; VENT=0
  if [[ "$CLADO" -gt 0 ]]; then
    samtools view -h "$BAM" \
      | awk 'BEGIN{OFS="\t"} /^@/{print; next} $3 ~ /^(HUMANO|CRASSVIRALES)\|/{print}' \
      | samtools fastq - 2>/dev/null > "$TMPD/clado.fq" || true
    if [[ -s "$TMPD/clado.fq" ]]; then
      minimap2 -ax "$PRESET" --secondary=no -t "$SLURM_CPUS_PER_TASK" "$SOLO" "$TMPD/clado.fq" 2>/dev/null \
        | samtools view -h -F 2308 - \
        | samtools sort -@ "$SLURM_CPUS_PER_TASK" -o "$TMPD/clado.bam" -
      samtools index "$TMPD/clado.bam"
      BV=$(samtools depth -a "$TMPD/clado.bam" \
           | awk -v L="$GLEN" 'BEGIN{nb=100} {b=int(($2-1)*nb/L); if($3>0){c++; w[b]=1}}
                               END{n=0; for(k in w) n++; printf "%.2f %d", 100*c/L, n}')
      BREADTH=${BV% *}; VENT=${BV#* }
      cp "$TMPD/clado.bam" "$OUT/bam/${RUN}.clado.bam"
      cp "$TMPD/clado.bam.bai" "$OUT/bam/${RUN}.clado.bam.bai"
    fi
    rm -f "$TMPD/clado.fq" "$TMPD/clado.bam" "$TMPD/clado.bam.bai"
  fi

  VER=$(awk -v cl="$CLADO" -v h="$H" -v b="$BREADTH" -v v="$VENT" -v an="$AN" 'BEGIN{
    if (cl == 0)                { print "ausente";            exit }
    if (an >= cl)               { print "dominado_por_marino"; exit }
    if (b >= 20 && v >= 20)     { print "DETECTADO";          exit }
    if (b >= 5  && v >= 10)     { print "traza";              exit }
    print "dudoso" }')

  printf "%-14s %6s %8s %8s %10s %8s %10s %9s %-22s\n" \
    "$RUN" "$GB" "$CLADO" "$H" "$CV" "$AN" "$BREADTH" "$VENT" "$VER" >> "$RES"

  # solo borra el temporal; nunca el que esta en cache
  [[ "$FQ" == "$TMPD/"* ]] && rm -f "$FQ"
done < "$RUNS"

echo
echo "[*] Listo."
cat "$RES"
