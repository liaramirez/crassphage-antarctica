#!/bin/bash
#SBATCH -J sep_mates
#SBATCH -p general
#SBATCH -n 1
#SBATCH --mem=2G
#SBATCH -t 6:00:00
#SBATCH -o sep_%A_%a.out
#SBATCH -e sep_%A_%a.err

# Separa lecturas que fasterq-dump --concatenate-reads dejo con los dos mates
# pegados en una sola secuencia. Corta cada lectura por la mitad y emite dos
# lecturas con sufijo /1 y /2.
#
# Solo corta cuando el largo es par y uniforme en la corrida; las lecturas de
# largo impar o atipico se copian intactas y se cuentan aparte.

set -uo pipefail

RUNS=${RUNS:?hace falta RUNS}
FQDIR=${FQDIR:-$HOME/fastq_cache}
OUTDIR=${OUTDIR:-$HOME/fastq_split}

mkdir -p "$OUTDIR"

RUN=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$RUNS" | tr -d '[:space:]')
[ -n "$RUN" ] || { echo "tarea sin corrida"; exit 0; }

IN=""
for c in "$FQDIR/${RUN}.fastq" "$FQDIR/${RUN}.fastq.gz"; do [ -s "$c" ] && IN="$c" && break; done
[ -n "$IN" ] || { echo "[$RUN] sin fastq en $FQDIR"; exit 1; }

OUT="$OUTDIR/${RUN}.fastq"
if [ -s "$OUT" ]; then echo "[$RUN] ya separado, se salta"; exit 0; fi

CAT=cat
case "$IN" in *.gz) CAT=zcat ;; esac

$CAT "$IN" | awk -v RUN="$RUN" '
  NR % 4 == 1 { h = $1; sub(/^@/, "", h) }
  NR % 4 == 2 { s = $0 }
  NR % 4 == 0 {
    q = $0
    L = length(s)
    if (L == length(q) && L >= 60 && L % 2 == 0) {
      m = L / 2
      printf "@%s/1\n%s\n+\n%s\n", h, substr(s, 1, m),  substr(q, 1, m)
      printf "@%s/2\n%s\n+\n%s\n", h, substr(s, m + 1), substr(q, m + 1)
      cortadas++
      largos[m]++
    } else {
      printf "@%s\n%s\n+\n%s\n", h, s, q
      intactas++
    }
  }
  END {
    n = 0; moda = 0; mx = 0
    for (k in largos) { n++; if (largos[k] > mx) { mx = largos[k]; moda = k } }
    printf "[%s] cortadas=%d  intactas=%d  largos_distintos=%d  mate_modal=%d\n",
           RUN, cortadas + 0, intactas + 0, n, moda > "/dev/stderr"
    printf "%s\t%d\t%d\t%d\t%d\n", RUN, cortadas + 0, intactas + 0, n, moda > (ENVIRON["OUTDIR"] "/corte_" RUN ".tsv")
  }' > "$OUT"

echo "[$RUN] listo -> $OUT"
