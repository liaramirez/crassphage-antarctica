#!/bin/bash
# 1) Perfil de cobertura sobre el prototipo para cada muestra positiva.
# 2) Recuento de MAPQ de las lecturas de clado en el BAM competitivo.
# Usa los BAM que ya estan en disco; no vuelve a mapear nada.
set -uo pipefail
VENT=${VENT:-200}
PERF=$HOME/perfiles.tsv
MAPQ=$HOME/mapq.tsv

printf "run\tcontig\tlargo\tcubiertas\tperfil\n" > "$PERF"
printf "run\tclado\tq0\tq_lt20\tfrac_lt20\n"     > "$MAPQ"

for D in "$HOME/m_rothera" "$HOME/m_impacto"; do
  for B in "$D"/bam/*.clado.bam; do
    [[ -e "$B" ]] || continue
    RUN=$(basename "$B" .clado.bam)

    read -r SN LN < <(samtools view -H "$B" | awk -F'\t' '$1=="@SQ"{
        for(i=2;i<=NF;i++){ if($i ~ /^SN:/) n=substr($i,4); if($i ~ /^LN:/) l=substr($i,4)+0 }
        print n"\t"l; exit }')
    if [[ -z "${SN:-}" ]]; then echo "[!] $RUN: header sin @SQ"; continue; fi

    read -r CUB LINEA < <(samtools depth -a "$B" \
      | awk -v n="$VENT" -v ln="$LN" '
          { w=int(($2-1)*n/ln); if(w>=n) w=n-1; s[w]+=$3; c[w]++; if($3>0) cub++ }
          END { printf "%d\t", cub+0
                for(i=0;i<n;i++) printf "%s%.1f", (i?",":""), (c[i]?s[i]/c[i]:0)
                printf "\n" }')
    printf "%s\t%s\t%s\t%s\t%s\n" "$RUN" "$SN" "$LN" "$CUB" "$LINEA" >> "$PERF"

    C="$D/bam/${RUN}.bam"
    if [[ -e "$C" ]]; then
      samtools view "$C" \
        | awk -v r="$RUN" 'BEGIN{OFS="\t"}
            $3 ~ /^(HUMANO|CRASSVIRALES)\|/ { n++; if($5==0) z++; if($5<20) lo++ }
            END { if(n>0) print r, n, z+0, lo+0, sprintf("%.1f", 100*lo/n) }' >> "$MAPQ"
    fi
    echo "[ok] $RUN  $SN ($LN pb)  cubiertas=$CUB"
  done
done

echo; echo "=== MAPQ ==="; column -t "$MAPQ"
echo; echo "=== PERFILES ==="; cat "$PERF"
