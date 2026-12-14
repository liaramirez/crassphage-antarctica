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
# v4:
#   - MIN_ALEN se deriva por corrida del largo mediano de sus lecturas
#     (0.8 x mediana, piso MIN_ALEN_PISO) cuando MODO=sr y AUTO_ALEN=1.
#     En MODO=ont NO se escala: la mediana son kilobases y escalar
#     descartaria casi todo; ahi la geometria la cuida MIN_FRAC.
#   - el largo mediano y el MIN_ALEN efectivo quedan en resumen.tsv,
#     una fila por corrida, para poder reportarlos en el paper.
#   - FQDIR acepta varios directorios separados por ":" y los busca en orden
#     (p.ej. $HOME/fastq_split:$HOME/fastq_cache).
#   - aviso si en modo sr la mediana supera LARGO_SOSPECHOSO, que es la
#     firma de lecturas pareadas concatenadas por fasterq-dump.
#   - el bucle ya no aborta por el estado de salida de la ultima linea.
#
# Uso:
#   sbatch --export=ALL,PROYECTO=PRJNA1161573,RUNS=$HOME/runs.txt,MODO=ont,MIN_ID=0.90 crass_panel.slurm
#
# Variables:
#   PROYECTO   accesion del BioProject (para traer base_count de ENA)
#   RUNS       archivo con un run accession por linea
#   MODO       sr | ont
#   MIN_ID     identidad minima (0.95 Illumina, 0.92 Ion Torrent, 0.90 Nanopore)
#   AUTO_ALEN  1 deriva MIN_ALEN por corrida en modo sr (defecto 1); 0 lo fija
#   MIN_ALEN   largo alineado minimo en pb; usado si AUTO_ALEN=0 o MODO=ont
#   MIN_ALEN_PISO  piso del automatico (defecto 50)
#   MIN_FRAC   fraccion minima de la lectura que alinea (defecto 0.40)
#   FQDIR      directorios de fastq separados por ":" (defecto $HOME/fastq_cache)
#   GUARDAR    1 para conservar los fastq descargados y reutilizarlos
#   OUT        directorio de salida   (por defecto $HOME/crass_$PROYECTO)
#   PANEL      fasta del panel        (por defecto $HOME/panel_final_masked.fa)
# ---------------------------------------------------------------------

set -uo pipefail

PROYECTO=${PROYECTO:?falta PROYECTO}
RUNS=${RUNS:?falta RUNS}
MODO=${MODO:-sr}
MIN_ID=${MIN_ID:-0.95}
AUTO_ALEN=${AUTO_ALEN:-1}
MIN_ALEN=${MIN_ALEN:-120}
MIN_ALEN_PISO=${MIN_ALEN_PISO:-50}
MIN_FRAC=${MIN_FRAC:-0.40}
LARGO_SOSPECHOSO=${LARGO_SOSPECHOSO:-180}
OUT=${OUT:-$HOME/crass_${PROYECTO}}
PANEL=${PANEL:-$HOME/panel_final_masked.fa}
FQDIR=${FQDIR:-$HOME/fastq_cache}
GUARDAR=${GUARDAR:-0}

eval "$(micromamba shell hook --shell bash)"
micromamba activate crass

for t in minimap2 samtools fasterq-dump prefetch; do
  command -v "$t" >/dev/null || { echo "FALTA: $t"; exit 1; }
done
[[ -s "$PANEL" ]] || { echo "no existe el panel: $PANEL"; exit 1; }
[[ -s "$RUNS"  ]] || { echo "no existe la lista: $RUNS";  exit 1; }

IFS=':' read -r -a FQDIRS <<< "$FQDIR"
ESCRITURA="${FQDIRS[0]}"

TMPD=${SLURM_TMPDIR:-/tmp/$USER/${SLURM_JOB_ID:-$$}}
mkdir -p "$OUT/bam" "$TMPD"
[[ "$GUARDAR" == "1" ]] && mkdir -p "$ESCRITURA"

if [[ "$MODO" == "ont" ]]; then PRESET=map-ont; else PRESET=sr; fi

echo "[*] proyecto $PROYECTO  modo $MODO  min_id $MIN_ID  min_frac $MIN_FRAC"
if [[ "$MODO" == "sr" && "$AUTO_ALEN" == "1" ]]; then
  echo "[*] min_alen automatico: 0.8 x mediana del largo por corrida, piso $MIN_ALEN_PISO"
else
  echo "[*] min_alen fijo: $MIN_ALEN"
fi
echo "[*] fastq se busca en: ${FQDIRS[*]}"
echo "[*] panel: $(grep -c '^>' "$PANEL") secuencias"
grep '^>' "$PANEL" | cut -d'|' -f1 | sort | uniq -c

# --- referencia humana sola, para breadth y ventanas -----------------
SOLO="$OUT/humano_solo.fa"
[[ -s "$SOLO" ]] || awk '/^>/{k=($0 ~ /^>HUMANO\|/)} k' "$PANEL" > "$SOLO"
GLEN=$(awk '!/^>/{s+=length($0)} END{print s}' "$SOLO")
echo "[*] referencia humana: $GLEN pb"
[[ "${GLEN:-0}" -gt 0 ]] || { echo "la referencia humana quedo vacia"; exit 1; }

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
printf "%-14s %6s %7s %9s %8s %8s %10s %8s %10s %9s %-22s\n" \
  run gb largo min_alen clado humano crassvir antart breadth_pct ventanas veredicto > "$RES"

# --- bucle principal -------------------------------------------------
while read -r RUN; do
  RUN=$(printf '%s' "$RUN" | tr -d '[:space:]')
  [[ -z "$RUN" ]] && continue
  echo "=== $RUN ==="

  FQ=""
  for d in "${FQDIRS[@]}"; do
    for c in "$d/${RUN}.fastq" "$d/${RUN}.fastq.gz"; do
      if [[ -s "$c" ]]; then FQ="$c"; break; fi
    done
    [[ -n "$FQ" ]] && break
  done

  if [[ -n "$FQ" ]]; then
    echo "[*] usando fastq existente: $FQ"
  else
    FQ="$TMPD/${RUN}.fastq"
    if [[ ! -s "$FQ" ]]; then
      prefetch --max-size u -O "$TMPD" "$RUN" || { echo "[!] prefetch fallo en $RUN"; continue; }
      fasterq-dump --split-spot --skip-technical --threads "$SLURM_CPUS_PER_TASK" \
                   --temp "$TMPD" --outdir "$TMPD" "$TMPD/$RUN" \
        || { echo "[!] fasterq-dump fallo en $RUN"; continue; }
      rm -rf "${TMPD:?}/${RUN:?}"
      if [[ "$GUARDAR" == "1" && -s "$FQ" ]]; then
        cp "$FQ" "$ESCRITURA/${RUN}.fastq" && FQ="$ESCRITURA/${RUN}.fastq"
      fi
    fi
  fi
  [[ -s "$FQ" ]] || { echo "[!] sin fastq para $RUN, se omite"; continue; }

  LECTOR=cat
  case "$FQ" in *.gz) LECTOR=zcat ;; esac

  # --- largo mediano, sobre las primeras 100 mil lecturas ------------
  LARGO=$($LECTOR "$FQ" 2>/dev/null | head -n 400000 \
          | awk 'NR%4==2{print length($0)}' | sort -n \
          | awk '{a[NR]=$1} END{ if (NR>0) print a[int((NR+1)/2)]; else print 0 }')
  [[ -n "${LARGO:-}" ]] || LARGO=0

  MA="$MIN_ALEN"
  if [[ "$MODO" == "sr" && "$AUTO_ALEN" == "1" && "$LARGO" -gt 0 ]]; then
    if [[ "$LARGO" -gt "$LARGO_SOSPECHOSO" ]]; then
      echo "[!] $RUN: mediana $LARGO pb en modo sr. Eso es tipico de mates"
      echo "[!]   concatenados por fasterq-dump --concatenate-reads. Se usa"
      echo "[!]   MIN_ALEN=$MIN_ALEN sin escalar. Separa los mates con"
      echo "[!]   separa_mates.slurm antes de usar el resultado. Si la libreria"
      echo "[!]   es legitimamente de lecturas largas, ignora este aviso."
    else
      MA=$(awk -v l="$LARGO" -v p="$MIN_ALEN_PISO" 'BEGIN{v=int(0.8*l); if(v<p)v=p; print v}')
    fi
  fi
  echo "[*] $RUN: largo mediano $LARGO pb -> min_alen $MA"

  GB=$(awk -v r="$RUN" '$1==r{printf "%.2f", $2/1e9}' "$BC")
  [[ -z "${GB:-}" ]] && GB=$($LECTOR "$FQ" | awk 'NR%4==2{s+=length($0)} END{printf "%.2f", s/1e9}')

  BAM="$OUT/bam/${RUN}.bam"
  $LECTOR "$FQ" \
    | minimap2 -ax "$PRESET" --secondary=no -t "$SLURM_CPUS_PER_TASK" "$PANEL" - 2>/dev/null \
    | samtools view -h -F 2308 - \
    | awk -v MIN_ID="$MIN_ID" -v MIN_ALEN="$MA" -v MIN_FRAC="$MIN_FRAC" -f "$TMPD/ident.awk" \
    | samtools sort -@ "$SLURM_CPUS_PER_TASK" -o "$BAM" -
  samtools index "$BAM" || true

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
      samtools index "$TMPD/clado.bam" || true
      BV=$(samtools depth -a "$TMPD/clado.bam" \
           | awk -v L="$GLEN" 'BEGIN{nb=100} {b=int(($2-1)*nb/L); if($3>0){c++; w[b]=1}}
                               END{n=0; for(k in w) n++; printf "%.2f %d", 100*c/L, n}')
      if [[ -n "${BV:-}" ]]; then BREADTH=${BV% *}; VENT=${BV#* }; fi
      cp "$TMPD/clado.bam"     "$OUT/bam/${RUN}.clado.bam"     2>/dev/null || true
      cp "$TMPD/clado.bam.bai" "$OUT/bam/${RUN}.clado.bam.bai" 2>/dev/null || true
    fi
    rm -f "$TMPD/clado.fq" "$TMPD/clado.bam" "$TMPD/clado.bam.bai"
  fi

  VER=$(awk -v cl="$CLADO" -v h="$H" -v b="$BREADTH" -v v="$VENT" -v an="$AN" 'BEGIN{
    if (cl == 0)                { print "ausente";             exit }
    if (an >= cl)               { print "dominado_por_marino"; exit }
    if (b >= 20 && v >= 20)     { print "DETECTADO";           exit }
    if (b >= 5  && v >= 10)     { print "traza";               exit }
    print "dudoso" }')

  printf "%-14s %6s %7s %9s %8s %8s %10s %8s %10s %9s %-22s\n" \
    "$RUN" "$GB" "$LARGO" "$MA" "$CLADO" "$H" "$CV" "$AN" "$BREADTH" "$VENT" "$VER" >> "$RES"

  # solo borra el temporal; nunca el que esta en cache
  if [[ "$FQ" == "$TMPD/"* ]]; then rm -f "$FQ"; fi
done < "$RUNS"

echo
echo "[*] Listo."
cat "$RES"
