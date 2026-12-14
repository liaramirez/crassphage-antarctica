#!/bin/bash
#SBATCH -J mapq_test
#SBATCH -p general
#SBATCH -n 8
#SBATCH --mem=16G
#SBATCH -t 8:00:00
#SBATCH -o mapq_%j.out
#SBATCH -e mapq_%j.err

# Mide que fraccion de las lecturas del clado se perderia al filtrar por MAPQ>=20
# sobre el panel YA dereplicado. Reemplaza la cifra de 63% que salio del panel con duplicados.

set -uo pipefail

RUNS=${RUNS:-$HOME/runs.txt}
PANEL=${PANEL:-$HOME/panel_final_masked.fa}
FQDIR=${FQDIR:-$HOME/fastq_cache}
MODO=${MODO:-sr}
MIN_ID=${MIN_ID:-0.95}
MIN_ALEN=${MIN_ALEN:-120}
MIN_FRAC=${MIN_FRAC:-0.40}
OUT=${OUT:-$HOME/mapq_panel_final}
UMBRAL=${UMBRAL:-20}

mkdir -p "$OUT"
TAB="$OUT/mapq.tsv"
printf "run\tclado_total\tq_ge_%s\tq_lt_%s\tq0\tpct_perdido\n" "$UMBRAL" "$UMBRAL" > "$TAB"

for RUN in $(grep -v '^[[:space:]]*$' "$RUNS"); do

  R1=""; R2=""
  for c in "$FQDIR/${RUN}_1.fastq.gz" "$FQDIR/${RUN}_1.fastq"; do [ -s "$c" ] && R1="$c" && break; done
  for c in "$FQDIR/${RUN}_2.fastq.gz" "$FQDIR/${RUN}_2.fastq"; do [ -s "$c" ] && R2="$c" && break; done
  if [ -z "$R1" ]; then
    for c in "$FQDIR/${RUN}.fastq.gz" "$FQDIR/${RUN}.fastq"; do [ -s "$c" ] && R1="$c" && break; done
  fi
  if [ -z "$R1" ]; then
    echo "[$RUN] sin fastq en $FQDIR, se salta" >&2
    continue
  fi

  case "$MODO" in
    sr)  PRESET="sr" ;;
    ont) PRESET="map-ont" ;;
    *)   PRESET="sr" ;;
  esac

  minimap2 -t 8 -ax "$PRESET" --secondary=no "$PANEL" $R1 $R2 2>/dev/null \
  | awk -v MIN_ID="$MIN_ID" -v MIN_ALEN="$MIN_ALEN" -v MIN_FRAC="$MIN_FRAC" '
      /^@/ { next }
      $3 == "*" { next }
      {
        nm = -1
        for (i = 12; i <= NF; i++) if ($i ~ /^NM:i:/) { split($i, a, ":"); nm = a[3] }
        if (nm < 0) next
        cig = $6; alen = 0; qlen = 0
        while (match(cig, /[0-9]+[MIDNSHP=X]/)) {
          seg = substr(cig, RSTART, RLENGTH); op = substr(seg, RLENGTH, 1); v = substr(seg, 1, RLENGTH-1) + 0
          if (op=="M"||op=="I"||op=="D"||op=="="||op=="X") alen += v
          if (op=="M"||op=="I"||op=="S"||op=="H"||op=="="||op=="X") qlen += v
          cig = substr(cig, RSTART + RLENGTH)
        }
        if (alen < MIN_ALEN) next
        if (qlen <= 0 || alen / qlen < MIN_FRAC) next
        if ((1 - nm / alen) < MIN_ID) next
        print $3 "\t" $5
      }' \
  | awk -v RUN="$RUN" -v U="$UMBRAL" -v TAB="$TAB" '
      $1 ~ /^(HUMANO|CRASSVIRALES)\|/ {
        tot++
        if ($2 + 0 >= U) alto++; else bajo++
        if ($2 + 0 == 0) cero++
        # histograma de MAPQ para el apendice
        h[$2]++
      }
      END {
        pct = (tot > 0) ? 100 * bajo / tot : 0
        printf "%s\t%d\t%d\t%d\t%d\t%.1f\n", RUN, tot, alto, bajo, cero, pct >> TAB
        for (q in h) printf "%s\t%s\t%d\n", RUN, q, h[q] > (TAB ".hist")
      }'

  echo "[$RUN] listo"
done

echo
echo "=== por muestra ==="
column -t "$TAB"
echo
echo "=== agregado sobre todas las muestras ==="
awk 'NR>1 { t+=$2; a+=$3; b+=$4; c+=$5 }
     END { if (t>0) printf "clado_total=%d  q>=20=%d  q<20=%d  q0=%d  perdido=%.1f%%\n", t, a, b, c, 100*b/t }' "$TAB"
