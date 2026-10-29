#!/usr/bin/env bash
# Construye el panel competitivo de 212 secuencias y lo enmascara, en tres pasos.
#
#   panel_insdc.fa (150, versionado)
#   + antartico.fa (62, recuperado del NIOZ)
#   -> panel_final.fa          crudo, 212 secuencias
#   -> panel_final_dust.fa     DUST, enmascarado blando
#   -> panel_final_masked.fa   posiciones enmascaradas sustituidas por N  <- el que usa el pipeline
#
# Requiere dustmasker (BLAST+). Verificado con BLAST+ 2.17.0 y parametros por defecto.
# Los valores esperados son los publicados en el manuscrito: si alguno no calza,
# el panel no es el mismo y el script se detiene.
set -euo pipefail

INSDC=${INSDC:-panel_insdc.fa}
DECOYS=${DECOYS:-antartico.fa}
N_INSDC=150
N_TOTAL=212
BP_TOTAL=16691998      # bases del panel crudo
BP_DUST=281522         # posiciones marcadas por DUST (1,69 %)
N_MASKED=281859        # N en el panel enmascarado (337 originales + 281.522)

fail() { echo "ERROR: $*" >&2; exit 1; }
nseq()  { grep -c '^>' "$1"; }
nbp()   { grep -v '^>' "$1" | tr -d '\n' | wc -c; }
nlow()  { grep -v '^>' "$1" | tr -cd 'a-z' | wc -c; }
nN()    { grep -v '^>' "$1" | tr -cd 'Nn'  | wc -c; }

command -v dustmasker >/dev/null || fail "no se encuentra dustmasker (activa el entorno: micromamba activate crass)"

[[ -s $INSDC ]] || fail "falta $INSDC"
[[ $(nseq "$INSDC") -eq $N_INSDC ]] || fail "$INSDC tiene $(nseq "$INSDC") secuencias, se esperaban $N_INSDC"

if [[ ! -s $DECOYS ]]; then
  echo "[1/3] recuperando los senuelos antarticos del NIOZ"
  python3 fetch_antarctic_decoys.py
else
  echo "[1/3] $DECOYS ya presente"
fi

echo "[2/3] concatenando y enmascarando"
cat "$INSDC" "$DECOYS" > panel_final.fa
[[ $(nseq panel_final.fa) -eq $N_TOTAL ]] || fail "panel_final.fa tiene $(nseq panel_final.fa) secuencias, se esperaban $N_TOTAL"
[[ $(nbp  panel_final.fa) -eq $BP_TOTAL ]] || fail "panel_final.fa tiene $(nbp panel_final.fa) pb, se esperaban $BP_TOTAL"

dustmasker -in panel_final.fa -outfmt fasta -out panel_final_dust.fa
got=$(nlow panel_final_dust.fa)
[[ $got -eq $BP_DUST ]] || fail "DUST marco $got pb, se esperaban $BP_DUST (version distinta de BLAST+?)"

echo "[3/3] sustituyendo las posiciones enmascaradas por N"
sed '/^>/!s/[a-z]/N/g' panel_final_dust.fa > panel_final_masked.fa
got=$(nN panel_final_masked.fa)
[[ $got -eq $N_MASKED ]] || fail "el panel enmascarado tiene $got N, se esperaban $N_MASKED"

echo
echo "panel_final_masked.fa listo: $N_TOTAL secuencias, $BP_TOTAL pb, $BP_DUST enmascaradas (1,69 %)"
grep '^>' panel_final_masked.fa | cut -d'|' -f1 | sort | uniq -c
echo
echo "usar con:  sbatch --export=ALL,...,PANEL=\$PWD/panel_final_masked.fa crass_panel.slurm"
