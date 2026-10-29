#!/usr/bin/env python3
"""Recupera los 62 scaffolds crAss-like antarticos usados como grupo senuelo del panel.

Las secuencias proceden del deposito del NIOZ asociado a Piedade et al. 2024
(Nat. Commun. 15:9192), version 4, doi:10.25850/nioz/7b.b.wg. Ese deposito no
declara licencia, por lo que no se redistribuyen aqui: este script las descarga
de la fuente original y verifica que sean exactamente las mismas que se usaron
en el manuscrito, comparando un sha256 registrado.

Uso
  # verificar y construir el FASTA de senuelos desde la fuente (uso normal)
  python3 fetch_antarctic_decoys.py

  # registrar el hash de referencia a partir del panel ya construido (una vez)
  python3 fetch_antarctic_decoys.py --from-panel panel_final.fa --record

Salida: antartico.fa  (62 secuencias, cabeceras con prefijo ANTARTICO|)
"""
from __future__ import annotations
import argparse, gzip, hashlib, io, os, sys, tarfile, urllib.request

BASE = ("https://doi.nioz.nl/dataset/bb1a2b54-5f6b-4ded-b417-7b1a8ebb8588"
        "/resource/{rid}/download/{fn}")
RESOURCES = {
    "crassvirales.tar.gz": "d0d3ede2-a7cd-4813-8dc3-41f7475c1425",
    "virome.tar.gz":       "e7bf6aa2-9eee-4ebf-b7a4-ed2338717195",
}
VERSION   = "4 (2024-09-26)"
GFF_SUFFIX   = "Crassvirales_genomes_meta_and_refseq_annotation.gff"
FASTA_SUFFIX = "Final_scaffold_10kb.fasta.gz"
PREFIX    = "ANTARTICO|"
N_EXPECTED = 62
OUT       = "antartico.fa"
HASHFILE  = "antartico.sha256"


def read_fasta(handle):
    """Devuelve [(id, secuencia)] desde un archivo FASTA de texto."""
    name, chunks = None, []
    for line in handle:
        line = line.rstrip("\n\r")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(chunks)
            name, chunks = line[1:].split()[0], []
        elif name is not None:
            chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def canonical(records):
    """Texto canonico y determinista: ids ordenados, mayusculas, una linea por secuencia.

    El hash se calcula sobre esto, no sobre el archivo en disco, para que no
    dependa del ancho de linea ni del orden en que vengan los registros.
    """
    out = io.StringIO()
    for rid, seq in sorted(records, key=lambda r: r[0]):
        out.write(f">{PREFIX}{rid}\n{seq.upper()}\n")
    return out.getvalue()


def member(tar: tarfile.TarFile, suffix: str):
    hits = [m for m in tar.getmembers() if m.isfile() and m.name.endswith(suffix)]
    if len(hits) != 1:
        sys.exit(f"ERROR: se esperaba un archivo que terminara en {suffix}, "
                 f"se encontraron {len(hits)}")
    return tar.extractfile(hits[0])


def download(fn: str, rid: str, workdir: str) -> str:
    dest = os.path.join(workdir, fn)
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        print(f"  ya presente  {fn}")
        return dest
    url = BASE.format(rid=rid, fn=fn)
    print(f"  descargando  {fn}")
    tmp = dest + ".part"
    with urllib.request.urlopen(url, timeout=300) as r, open(tmp, "wb") as fh:
        while chunk := r.read(1 << 20):
            fh.write(chunk)
    os.replace(tmp, dest)
    return dest


def from_source(workdir: str):
    os.makedirs(workdir, exist_ok=True)
    print(f"Deposito NIOZ, version {VERSION}")
    paths = {fn: download(fn, rid, workdir) for fn, rid in RESOURCES.items()}

    # los identificadores salen de la columna 1 (seqid) del GFF
    with tarfile.open(paths["crassvirales.tar.gz"], "r:*") as tar:
        gff = member(tar, GFF_SUFFIX)
        wanted = {ln.split("\t")[0] for ln in
                  io.TextIOWrapper(gff, encoding="utf-8", errors="replace")
                  if ln.strip() and not ln.startswith("#")}
    print(f"  {len(wanted)} identificadores en el GFF")

    # las secuencias salen del FASTA de scaffolds virales
    with tarfile.open(paths["virome.tar.gz"], "r:*") as tar:
        fa = member(tar, FASTA_SUFFIX)
        with gzip.open(fa, "rt") as gz:
            found = [(rid, seq) for rid, seq in read_fasta(gz) if rid in wanted]
    return found


def from_panel(path: str):
    with open(path, encoding="utf-8") as fh:
        found = [(rid[len(PREFIX):], seq) for rid, seq in read_fasta(fh)
                 if rid.startswith(PREFIX)]
    return found


def report(records):
    lens = sorted(len(s) for _, s in records)
    print(f"  {len(records)} secuencias, {sum(lens):,} pb en total, "
          f"min {lens[0]:,} / media {sum(lens)//len(lens):,} / max {lens[-1]:,}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--from-panel", metavar="FASTA",
                    help="extraer los senuelos de un panel ya construido en vez de descargarlos")
    ap.add_argument("--record", action="store_true",
                    help=f"escribir el hash de referencia en {HASHFILE} en vez de verificarlo")
    ap.add_argument("--workdir", default="nioz_cache",
                    help="donde guardar los tarballs descargados (por defecto: nioz_cache)")
    args = ap.parse_args()

    records = from_panel(args.from_panel) if args.from_panel else from_source(args.workdir)
    if not records:
        sys.exit("ERROR: no se recupero ninguna secuencia")
    report(records)

    text = canonical(records)
    digest = hashlib.sha256(text.encode()).hexdigest()

    if args.record:
        with open(HASHFILE, "w") as fh:
            fh.write(f"{digest}  {N_EXPECTED} secuencias  NIOZ version {VERSION}\n")
        print(f"\nhash de referencia registrado en {HASHFILE}\n  {digest}")
    else:
        if not os.path.exists(HASHFILE):
            sys.exit(f"ERROR: falta {HASHFILE}. Generalo primero con --record.")
        expected = open(HASHFILE).read().split()[0]
        if digest != expected:
            sys.exit("ERROR: el contenido recuperado NO coincide con el usado en el "
                     f"manuscrito.\n  esperado {expected}\n  obtenido {digest}\n"
                     "  El deposito pudo haber cambiado de version. No continues: "
                     "los senuelos del panel ya no serian los mismos.")
        print(f"\nverificado contra {HASHFILE}\n  {digest}")

    if len(records) != N_EXPECTED:
        sys.exit(f"ERROR: se esperaban {N_EXPECTED} secuencias y se obtuvieron {len(records)}")

    with open(OUT, "w") as fh:
        fh.write(text)
    print(f"escrito {OUT}")


if __name__ == "__main__":
    main()
