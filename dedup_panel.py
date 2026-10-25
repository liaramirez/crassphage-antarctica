#!/usr/bin/env python3
"""
Deduplica el panel de crAssphage agrupando secuencias casi identicas.

El panel armado con "Crassvirales"[Organism] contiene registros RefSeq (NC_*)
junto a los registros GenBank de los que derivan (MZ*, MT*, BK*, ...), que son
el mismo genoma. En mapeo competitivo con --secondary=no eso reparte las
lecturas de una variante entre copias de la misma referencia.

Uso:
    python3 dedup_panel.py panel_crass.fa panel_dedup.fa [--id 0.99] [--cov 0.90]

Prioridad del representante de cada grupo:
    HUMANO > ANTARTICO > CRASSVIRALES, y a igual prefijo, la secuencia mas larga.
Un grupo que mezcla prefijos distintos se marca con [!] y NO se fusiona:
se conservan todos sus miembros, porque una identidad entre grupos es
informacion biologica y no un duplicado de base de datos.
"""
import subprocess, sys, argparse, shutil
from collections import defaultdict

PRIORIDAD = {"HUMANO": 0, "ANTARTICO": 1, "CRASSVIRALES": 2}


def leer_fasta(ruta):
    seqs, nombre, partes = {}, None, []
    with open(ruta) as fh:
        for linea in fh:
            if linea.startswith(">"):
                if nombre is not None:
                    seqs[nombre] = "".join(partes)
                nombre = linea[1:].strip().split()[0]
                partes = []
            else:
                partes.append(linea.strip())
    if nombre is not None:
        seqs[nombre] = "".join(partes)
    return seqs


def grupo_de(nombre):
    return nombre.split("|", 1)[0] if "|" in nombre else "SINPREFIJO"


class UnionFind:
    def __init__(self, items):
        self.p = {i: i for i in items}

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[rb] = ra


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("entrada")
    ap.add_argument("salida")
    ap.add_argument("--id", type=float, default=0.99,
                    help="identidad minima para considerar duplicado (0-1)")
    ap.add_argument("--cov", type=float, default=0.90,
                    help="fraccion minima de la secuencia mas corta alineada")
    a = ap.parse_args()

    if shutil.which("minimap2") is None:
        sys.exit("FALTA: minimap2")

    seqs = leer_fasta(a.entrada)
    if not seqs:
        sys.exit("el fasta de entrada esta vacio o no se pudo leer")
    print(f"[*] entrada: {len(seqs)} secuencias")
    for g, n in sorted(defaultdict(int, {k: sum(1 for s in seqs if grupo_de(s) == k)
                                         for k in {grupo_de(s) for s in seqs}}).items()):
        print(f"      {g:<14} {n}")

    print("[*] alineamiento todos contra todos")
    paf = subprocess.run(
        ["minimap2", "-x", "asm20", "-t", "4", "--secondary=no", a.entrada, a.entrada],
        capture_output=True, text=True)
    if paf.returncode != 0:
        sys.exit("minimap2 fallo:\n" + paf.stderr[-2000:])

    uf = UnionFind(seqs.keys())
    aristas = 0
    for linea in paf.stdout.splitlines():
        c = linea.split("\t")
        if len(c) < 11:
            continue
        q, ql, t, tl = c[0], int(c[1]), c[5], int(c[6])
        if q == t or q not in seqs or t not in seqs:
            continue
        nmatch, alen = int(c[9]), int(c[10])
        if alen == 0:
            continue
        ident = nmatch / alen
        cov = alen / min(ql, tl)
        if ident >= a.id and cov >= a.cov:
            uf.union(q, t)
            aristas += 1
    print(f"[*] pares por encima del umbral: {aristas}")

    grupos = defaultdict(list)
    for s in seqs:
        grupos[uf.find(s)].append(s)

    conservar, mixtos, colapsados = [], [], 0
    for miembros in grupos.values():
        prefijos = {grupo_de(m) for m in miembros}
        if len(miembros) == 1:
            conservar.append(miembros[0])
            continue
        if len(prefijos) > 1:
            mixtos.append(miembros)
            conservar.extend(miembros)
            continue
        rep = sorted(miembros,
                     key=lambda m: (PRIORIDAD.get(grupo_de(m), 9), -len(seqs[m]), m))[0]
        conservar.append(rep)
        colapsados += len(miembros) - 1
        print(f"  grupo de {len(miembros)}: queda {rep}")
        for m in miembros:
            if m != rep:
                print(f"      se quita {m}  ({len(seqs[m])} pb)")

    if mixtos:
        print()
        print("  [!] grupos que mezclan prefijos distintos. NO se fusionaron.")
        print("      Revisa cada uno: una identidad entre grupos del panel es")
        print("      informacion biologica, no un duplicado de base de datos.")
        for miembros in mixtos:
            print("      - " + "  ".join(miembros))

    conservar = sorted(set(conservar),
                       key=lambda m: (PRIORIDAD.get(grupo_de(m), 9), m))
    with open(a.salida, "w") as out:
        for m in conservar:
            out.write(f">{m}\n")
            s = seqs[m]
            for i in range(0, len(s), 70):
                out.write(s[i:i + 70] + "\n")

    print()
    print(f"[*] colapsadas: {colapsados}")
    print(f"[*] salida: {len(conservar)} secuencias en {a.salida}")
    cuenta = defaultdict(int)
    for m in conservar:
        cuenta[grupo_de(m)] += 1
    for g in sorted(cuenta):
        print(f"      {g:<14} {cuenta[g]}")

    humano = [m for m in conservar if grupo_de(m) == "HUMANO"]
    if len(humano) != 1:
        print(f"[!] ATENCION: el grupo HUMANO quedo con {len(humano)} secuencias,"
              " se esperaba 1")
    else:
        print(f"[*] prototipo conservado: {humano[0]}")


if __name__ == "__main__":
    main()
