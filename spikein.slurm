#!/bin/bash
#SBATCH -J spikein
#SBATCH -p general
#SBATCH -n 8
#SBATCH --mem=16G
#SBATCH -t 12:00:00
#SBATCH -o spikein_%j.out
#SBATCH -e spikein_%j.err

# Spike-in in silico: curva de deteccion del pipeline frente a abundancia decreciente
# del prototipo. Da el limite de deteccion en equivalentes de genoma por Gb.
#
# v2: corrige el emparejamiento de nombres. ART nombra las lecturas <ref>-<n>/1 y /2,
# y el SAM escribe el QNAME sin el sufijo, asi que el filtrado por nombre fallaba y
# breadth salia 0. Ahora se quita el sufijo del fastq antes de filtrar y el prototipo
# se renombra a "proto" para no arrastrar el "|" del prefijo de grupo.
#
# Nota de diseno: las lecturas simuladas se mapean solas, sin concatenar el fondo.
# minimap2 mapea cada lectura de forma independiente, asi que un fondo sin lecturas
# del clado no altera el mapeo del spike; solo cambia el denominador en Gb (FONDO_GB).

set -uo pipefail

PANEL=${PANEL:-$HOME/panel_final_masked.fa}
PROTO_ID=${PROTO_ID:-"HUMANO|NC_024711.1"}
NIVELES=${NIVELES:-"5 10 20 50 65 80 100 150 200 350 500 1000"}
SEEDS=${SEEDS:-"11 22 33"}
LARGO=${LARGO:-150}
FRAG=${FRAG:-350}
FRAGSD=${FRAGSD:-50}
MIN_ID=${MIN_ID:-0.95}
MIN_ALEN=${MIN_ALEN:-120}
MIN_FRAC=${MIN_FRAC:-0.40}
FONDO_GB=${FONDO_GB:-2.26}
FONDO_RUN=${FONDO_RUN:-SRR30674296}
OUT=${OUT:-$HOME/spikein}

for t in art_illumina minimap2 samtools seqkit; do
  command -v $t >/dev/null || { echo "FALTA: $t"; exit 1; }
done

mkdir -p "$OUT/tmp"
cd "$OUT" || exit 1

PROTO="$OUT/proto.fa"
seqkit grep -n -p "$PROTO_ID" "$PANEL" | seqkit replace -p '.*' -r 'proto' > "$PROTO" || exit 1
GLEN=$(seqkit fx2tab -nl "$PROTO" | awk -F'\t' '{print $2; exit}')
[ -n "$GLEN" ] && [ "$GLEN" -gt 1000 ] || { echo "largo del prototipo invalido: '$GLEN'"; exit 1; }
echo "prototipo: $PROTO_ID -> proto  largo=$GLEN  fondo=$FONDO_RUN ($FONDO_GB Gb)"

TAB="$OUT/spikein.tsv"
printf "pares\trep\tGE\tGE_por_Gb\tclado\tbreadth_pct\tventanas\tveredicto\n" > "$TAB"

for N in $NIVELES; do
for S in $SEEDS; do

  P="$OUT/tmp/n${N}_s${S}"
  rm -f ${P}_*.fq ${P}_*.txt ${P}.bam ${P}.bam.bai

  art_illumina -ss HS25 -i "$PROTO" -p -l "$LARGO" -m "$FRAG" -s "$FRAGSD" \
    -c "$N" -rs "$S" -o "${P}_" -na >/dev/null 2>&1

  if [ ! -s "${P}_1.fq" ]; then echo "[n=$N s=$S] art no genero lecturas" >&2; continue; fi

  # quitar el sufijo /1 /2 para que el nombre del fastq coincida con el QNAME del SAM
  seqkit replace -p '/[12]$' -r '' "${P}_1.fq" > "${P}_c1in.fq" 2>/dev/null
  seqkit replace -p '/[12]$' -r '' "${P}_2.fq" > "${P}_c2in.fq" 2>/dev/null

  # 1) mapeo competitivo contra el panel + los tres filtros
  minimap2 -t 8 -ax sr --secondary=no "$PANEL" "${P}_c1in.fq" "${P}_c2in.fq" 2>/dev/null \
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
        if ($3 ~ /^(HUMANO|CRASSVIRALES)\|/) print $1
      }' | sort -u > "${P}_clado.txt"

  CLADO=$(wc -l < "${P}_clado.txt")

  # 2) breadth y ventanas: lecturas del clado remapeadas al prototipo solo
  BREADTH=0.0; VENT=0
  if [ "$CLADO" -gt 0 ]; then
    seqkit grep -f "${P}_clado.txt" "${P}_c1in.fq" > "${P}_c1.fq" 2>/dev/null
    seqkit grep -f "${P}_clado.txt" "${P}_c2in.fq" > "${P}_c2.fq" 2>/dev/null
    N1=$(( $(wc -l < "${P}_c1.fq") / 4 ))
    if [ "$N1" -eq 0 ]; then
      echo "[n=$N s=$S] AVISO: $CLADO nombres en el clado pero 0 lecturas recuperadas del fastq" >&2
    fi
    minimap2 -t 8 -ax sr --secondary=no "$PROTO" "${P}_c1.fq" "${P}_c2.fq" 2>/dev/null \
      | samtools sort -@ 4 -o "${P}.bam" - 2>/dev/null
    samtools index "${P}.bam" 2>/dev/null
    read BREADTH VENT < <(samtools depth -a "${P}.bam" 2>/dev/null \
      | awk -v G="$GLEN" '
          { if ($3 > 0) { cub++; w = int(($2 - 1) * 100 / G); if (w > 99) w = 99; v[w] = 1 } }
          END { nv = 0; for (k in v) nv++; printf "%.1f %d\n", (G > 0 ? 100 * cub / G : 0), nv }')
    [ -n "${BREADTH:-}" ] || BREADTH=0.0
    [ -n "${VENT:-}" ] || VENT=0
  fi

  GE=$(awk -v n="$N" -v l="$LARGO" -v g="$GLEN" 'BEGIN{printf "%.4f", n*2*l/g}')
  GEGB=$(awk -v ge="$GE" -v gb="$FONDO_GB" 'BEGIN{printf "%.4f", ge/gb}')

  VER=$(awk -v c="$CLADO" -v b="$BREADTH" -v v="$VENT" 'BEGIN{
          if (c == 0) print "ausente";
          else if (b >= 20 && v >= 20) print "DETECTADO";
          else if (b >= 5 && v >= 10) print "traza";
          else print "dudoso" }')

  printf "%d\t%s\t%s\t%s\t%d\t%s\t%d\t%s\n" "$N" "$S" "$GE" "$GEGB" "$CLADO" "$BREADTH" "$VENT" "$VER" >> "$TAB"
  echo "[n=$N s=$S] clado=$CLADO breadth=$BREADTH ventanas=$VENT -> $VER"

  rm -f ${P}_*.fq ${P}_clado.txt ${P}.bam ${P}.bam.bai

done
done

echo
echo "=== curva de deteccion ==="
column -t "$TAB"
echo
echo "=== por nivel ==="
awk -F'\t' 'NR>1 { k=$1"\t"$4; n[k]++; if ($8=="DETECTADO") d[k]++; if ($8=="DETECTADO"||$8=="traza") t[k]++ }
     END { for (k in n) printf "%s\treps=%d\tDET=%d\tDET+traza=%d\n", k, n[k], d[k]+0, t[k]+0 }' "$TAB" | sort -n
