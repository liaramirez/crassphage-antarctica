#!/bin/bash
#SBATCH -J spike_ont
#SBATCH -p general
#SBATCH -n 8
#SBATCH --mem=16G
#SBATCH -t 6:00:00
#SBATCH -o spike_ont_%j.out
#SBATCH -e spike_ont_%j.err

# Spike-in por dilucion de lecturas REALES (dataset Nanopore).
#
# En vez de simular lecturas, se toman las lecturas del clado ya identificadas en
# una muestra positiva fuerte y se submuestrean a niveles decrecientes. Cada
# submuestra pasa por el pipeline completo (panel competitivo + los tres filtros +
# breadth y ventanas sobre el prototipo) y se registra el veredicto.
#
# Ventaja sobre un simulador: perfil de error ONT real, distribucion de largos real
# y diversidad real de crAssphage, sin supuestos de modelo.
#
# Alcance de lo que mide: las lecturas donantes ya pasaron los filtros una vez, asi
# que esta curva calibra el criterio de DETECCION (breadth y ventanas), no la
# sensibilidad de los filtros de identidad y geometria, que son de especificidad.

set -uo pipefail

PANEL=${PANEL:-$HOME/panel_final_masked.fa}
PROTO_ID=${PROTO_ID:-"HUMANO|NC_024711.1"}
DONANTE=${DONANTE:-$HOME/crass_PRJNA1161573_sinfiltro/bam/SRR30674295.clado.bam}
NIVELES=${NIVELES:-"1 2 3 5 8 12 20 30 50 80"}
SEEDS=${SEEDS:-"11 22 33 44 55"}
MIN_ID=${MIN_ID:-0.95}
MIN_ALEN=${MIN_ALEN:-120}
MIN_FRAC=${MIN_FRAC:-0.40}
FONDO_GB=${FONDO_GB:-2.26}
FONDO_RUN=${FONDO_RUN:-SRR30674296}
OUT=${OUT:-$HOME/spikein_ont}

for t in minimap2 samtools seqkit; do
  command -v $t >/dev/null || { echo "FALTA: $t"; exit 1; }
done
[ -s "$DONANTE" ] || { echo "no encuentro el BAM donante: $DONANTE"; exit 1; }

mkdir -p "$OUT/tmp"
cd "$OUT" || exit 1

PROTO="$OUT/proto.fa"
seqkit grep -n -p "$PROTO_ID" "$PANEL" | seqkit replace -p '.*' -r 'proto' > "$PROTO" || exit 1
GLEN=$(seqkit fx2tab -nl "$PROTO" | awk -F'\t' '{print $2; exit}')
[ -n "$GLEN" ] && [ "$GLEN" -gt 1000 ] || { echo "largo del prototipo invalido: '$GLEN'"; exit 1; }

DON="$OUT/donante.fq"
samtools fastq -F 0x900 "$DONANTE" > "$DON" 2>/dev/null
NDON=$(( $(wc -l < "$DON") / 4 ))
BDON=$(seqkit stats -T "$DON" | awk 'NR==2{print $5}')
echo "prototipo largo=$GLEN   donante=$(basename $DONANTE)  lecturas=$NDON  bases=$BDON"
echo "fondo=$FONDO_RUN ($FONDO_GB Gb)"
[ "$NDON" -gt 0 ] || { echo "el BAM donante no tiene lecturas"; exit 1; }

TAB="$OUT/spikein_ont.tsv"
printf "lecturas\trep\tbases\tGE\tGE_por_Gb\tclado\tbreadth_pct\tventanas\tveredicto\n" > "$TAB"

for N in $NIVELES; do
  if [ "$N" -gt "$NDON" ]; then
    echo "[n=$N] el donante solo tiene $NDON lecturas, se salta" >&2
    continue
  fi
for S in $SEEDS; do

  P="$OUT/tmp/n${N}_s${S}"
  rm -f ${P}*.fq ${P}*.txt ${P}.bam ${P}.bam.bai

  seqkit sample -n "$N" -s "$S" "$DON" 2>/dev/null | seqkit shuffle -s "$S" 2>/dev/null > "${P}.fq"
  NR_=$(( $(wc -l < "${P}.fq") / 4 ))
  if [ "$NR_" -eq 0 ]; then echo "[n=$N s=$S] submuestra vacia" >&2; continue; fi
  BASES=$(seqkit stats -T "${P}.fq" | awk 'NR==2{print $5}')

  # 1) mapeo competitivo contra el panel + los tres filtros, preset de lecturas largas
  minimap2 -t 8 -ax map-ont --secondary=no "$PANEL" "${P}.fq" 2>/dev/null \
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

  # 2) breadth y ventanas sobre el prototipo
  BREADTH=0.0; VENT=0
  if [ "$CLADO" -gt 0 ]; then
    seqkit grep -f "${P}_clado.txt" "${P}.fq" > "${P}_c.fq" 2>/dev/null
    if [ ! -s "${P}_c.fq" ]; then
      echo "[n=$N s=$S] AVISO: $CLADO nombres en el clado pero 0 lecturas recuperadas" >&2
    fi
    minimap2 -t 8 -ax map-ont --secondary=no "$PROTO" "${P}_c.fq" 2>/dev/null \
      | samtools sort -@ 4 -o "${P}.bam" - 2>/dev/null
    samtools index "${P}.bam" 2>/dev/null
    read BREADTH VENT < <(samtools depth -a "${P}.bam" 2>/dev/null \
      | awk -v G="$GLEN" '
          { if ($3 > 0) { cub++; w = int(($2 - 1) * 100 / G); if (w > 99) w = 99; v[w] = 1 } }
          END { nv = 0; for (k in v) nv++; printf "%.1f %d\n", (G > 0 ? 100 * cub / G : 0), nv }')
    [ -n "${BREADTH:-}" ] || BREADTH=0.0
    [ -n "${VENT:-}" ] || VENT=0
  fi

  GE=$(awk -v b="$BASES" -v g="$GLEN" 'BEGIN{printf "%.4f", b/g}')
  GEGB=$(awk -v ge="$GE" -v gb="$FONDO_GB" 'BEGIN{printf "%.4f", ge/gb}')

  VER=$(awk -v c="$CLADO" -v b="$BREADTH" -v v="$VENT" 'BEGIN{
          if (c == 0) print "ausente";
          else if (b >= 20 && v >= 20) print "DETECTADO";
          else if (b >= 5 && v >= 10) print "traza";
          else print "dudoso" }')

  printf "%d\t%s\t%s\t%s\t%s\t%d\t%s\t%d\t%s\n" \
    "$N" "$S" "$BASES" "$GE" "$GEGB" "$CLADO" "$BREADTH" "$VENT" "$VER" >> "$TAB"
  echo "[n=$N s=$S] bases=$BASES clado=$CLADO breadth=$BREADTH ventanas=$VENT -> $VER"

  rm -f ${P}.fq ${P}_c.fq ${P}_clado.txt ${P}.bam ${P}.bam.bai

done
done

echo
echo "=== curva de deteccion ==="
column -t "$TAB"
echo
echo "=== por nivel (n lecturas del clado) ==="
awk -F'\t' 'NR>1 { n[$1]++; ge[$1]+=$4; if ($9=="DETECTADO") d[$1]++; if ($9=="DETECTADO"||$9=="traza") t[$1]++ }
     END { for (k in n) printf "%s lecturas\tGE_medio=%.3f\treps=%d\tDET=%d\tDET+traza=%d\n", k, ge[k]/n[k], n[k], d[k]+0, t[k]+0 }' "$TAB" | sort -n
