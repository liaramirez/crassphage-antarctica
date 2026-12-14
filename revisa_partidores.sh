#!/usr/bin/env bash
# Verifica los sitios de union de los ensayos de qPCR de crAssphage
# contra el consenso de las variantes recuperadas.
#
# Uso:  bash revisa_partidores.sh <clado.bam> [panel.fa]
#
# El consenso se construye sobre el prototipo NC_024711.1, de modo que
# las coordenadas del prototipo y del consenso son las mismas.

set -euo pipefail

BAM=${1:?falta el BAM del clado, ej ~/crass_PRJNA1161573/bam/SRR30674301.clado.bam}
PANEL=${2:-$HOME/panel_final_masked.fa}
W=${W:-/tmp/partidores_$$}
mkdir -p "$W"

for t in samtools seqkit; do
  command -v "$t" >/dev/null || { echo "FALTA: $t"; exit 1; }
done
[[ -s "$BAM" ]]   || { echo "no existe el BAM: $BAM"; exit 1; }
[[ -s "$PANEL" ]] || { echo "no existe el panel: $PANEL"; exit 1; }

# --- 1. prototipo solo, renombrado para evitar el pipe en el nombre ----
awk '/^>/{k=($0 ~ /^>HUMANO\|/)} k' "$PANEL" \
  | sed '1s/.*/>prototipo/' > "$W/proto.fa"
samtools faidx "$W/proto.fa"
echo "[*] prototipo: $(awk '!/^>/{s+=length($0)} END{print s}' "$W/proto.fa") pb"

# --- 2. consenso desde el BAM del clado --------------------------------
if samtools consensus --help >/dev/null 2>&1; then
  samtools consensus -a -d 1 --show-del yes -o "$W/cons_raw.fa" "$BAM"
else
  echo "[!] samtools consensus no disponible; usando bcftools"
  command -v bcftools >/dev/null || { echo "FALTA: bcftools"; exit 1; }
  bcftools mpileup -f "$W/proto.fa" -Ou "$BAM" 2>/dev/null \
    | bcftools call -c -Oz -o "$W/calls.vcf.gz"
  bcftools index "$W/calls.vcf.gz"
  bcftools consensus -f "$W/proto.fa" "$W/calls.vcf.gz" > "$W/cons_raw.fa"
fi
sed '1s/.*/>consenso/' "$W/cons_raw.fa" > "$W/cons.fa"
samtools faidx "$W/cons.fa"

CUB=$(awk '!/^>/{gsub(/[Nn*-]/,""); s+=length($0)} END{print s}' "$W/cons.fa")
echo "[*] consenso: $CUB pb con base llamada"

# --- 3. partidores y sondas -------------------------------------------
cat > "$W/primers.fa" << 'EOF'
>crAss2_F
AGGAGAAAGTGAACGTGGAAACA
>crAss2_R
AACGAGCACCAACTTTAAGCTTTA
>crAss2_P
AGGATTTGGAGAAGGAA
>CPQ056_F
CAGAAGTACAAACTCCTAAAAAACGTAGAG
>CPQ056_R
GATGACCAATAAACAAGCCATTAGC
>CPQ056_P
AATAACGATTTACGTGATGTAAC
EOF

# --- 4. localizar en el prototipo (control positivo) -------------------
echo
echo "=============================================================="
echo " Sitios en el prototipo NC_024711.1 (calce exacto esperado)"
echo "=============================================================="
seqkit locate -f "$W/primers.fa" -m 0 "$W/proto.fa" > "$W/sitios.tsv" || true
if [[ $(wc -l < "$W/sitios.tsv") -le 1 ]]; then
  echo "[!] ningun partidor calza exacto en el prototipo."
  echo "    Revisa las secuencias antes de seguir: o estan mal transcritas,"
  echo "    o el ensayo no se diseno sobre NC_024711.1."
  seqkit locate -f "$W/primers.fa" -m 3 "$W/proto.fa" | column -t -s"$(printf '\t')"
  exit 0
fi
column -t -s"$(printf '\t')" "$W/sitios.tsv"

# --- 5. comparar prototipo vs consenso en cada sitio -------------------
echo
echo "=============================================================="
echo " Prototipo vs consenso en cada sitio"
echo "=============================================================="
printf "%-11s %-7s %-8s %-6s %-6s %s\n" ensayo hebra posicion desap 3prima secuencias

tail -n +2 "$W/sitios.tsv" | while IFS=$'\t' read -r sid pname pat strand start end matched rest; do
  PR=$(samtools faidx "$W/proto.fa" "prototipo:${start}-${end}" | tail -n +2 | tr -d '\n' | tr a-z A-Z)
  CS=$(samtools faidx "$W/cons.fa"  "consenso:${start}-${end}"  | tail -n +2 | tr -d '\n' | tr a-z A-Z)

  read -r ND N3 MARCA < <(awk -v p="$PR" -v c="$CS" -v st="$strand" 'BEGIN{
    n=length(p); nd=0; n3=0; m=""
    for (i=1; i<=n; i++) {
      a=substr(p,i,1); b=substr(c,i,1)
      if (b=="N" || b=="*" || b=="-") { m=m"?"; continue }
      if (a!=b) {
        nd++; m=m"X"
        # extremo 3 prima: ultimas 5 bases del partidor.
        # en la hebra - el extremo 3 prima del partidor es el inicio del tramo
        if (st=="+" && i > n-5) n3++
        if (st=="-" && i <= 5)  n3++
      } else m=m"."
    }
    print nd, n3, m }')

  printf "%-11s %-7s %-8s %-6s %-6s %s\n" "$pname" "$strand" "${start}-${end}" "$ND" "$N3" "$MARCA"
  printf "%-11s %-7s %-8s %-6s %-6s proto %s\n" "" "" "" "" "" "$PR"
  printf "%-11s %-7s %-8s %-6s %-6s conse %s\n" "" "" "" "" "" "$CS"
done

cat << 'EOF'

--------------------------------------------------------------
Como leerlo
  desap   desapareamientos totales en el sitio
  3prima  desapareamientos en las ultimas 5 bases del extremo 3'
          del partidor; uno solo aqui puede abolir la amplificacion
  ?       posicion sin base llamada en el consenso (sin cobertura)
  X       desapareamiento      .  identico

Veredicto practico
  0 desap en los tres sitios      -> el ensayo deberia amplificar, pide
  1-2 desap fuera del extremo 3'  -> probable que amplifique, con menor
                                     eficiencia; conviene el segundo ensayo
  cualquiera en 3prima, o >=2 bajo la sonda -> riesgo real de falso negativo
  muchos ?                        -> cobertura insuficiente, no concluyente
--------------------------------------------------------------
EOF
echo "[*] archivos intermedios en $W"
