#!/usr/bin/env python3
"""Recupera los 62 scaffolds crAss-like antarticos usados como grupo senuelo del panel.

Las secuencias proceden del deposito del NIOZ asociado a Piedade et al. 2024
(Nat. Commun. 15:9192), version 4, doi:10.25850/nioz/7b.b.wg. Ese deposito no
declara licencia, por lo que no se redistribuyen aqui: este script las descarga
de la fuente original y verifica que sean exactamente las mismas que se usaron
en el manuscrito, comparando un sha256 registrado.

Por que se verifica el hash. Citar la version del deposito no garantiza que el
archivo servido sea identico al que se uso: si cambiara sin aviso, alguien podria
correr este mismo codigo y obtener un conjunto distinto de senuelos, y por lo
tanto resultados distintos. La dereplicacion del panel altera la senal medida por
un factor de doce, de modo que un cambio en los senuelos no es inocuo. El hash
detecta ese caso en vez de dejarlo pasar en silencio. Quien prefiera trabajar con
una version mas reciente puede hacerlo con --allow-changed, asumiendo que los
resultados ya no son directamente comparables con los del articulo.

Uso
  # verificar y construir el FASTA de senuelos desde la fuente (uso normal)
  python3 fetch_antarctic_decoys.py

  # continuar aunque el deposito haya cambiado (resultados NO comparables)
  python3 fetch_antarctic_decoys.py --allow-changed

  # registrar el hash de referencia a partir del panel ya construido (una vez)
  python3 fetch_antarctic_decoys.py --from-panel panel_final.fa --record

Salida: antartico.fa  (62 secuencias, cabeceras con prefijo ANTARTICO|)
"""
from __future__ import annotations
import argparse, csv, gzip, hashlib, io, json, os, sys, tarfile, urllib.error, urllib.request

DATASET  = "bb1a2b54-5f6b-4ded-b417-7b1a8ebb8588"
PAGE     = f"https://doi.nioz.nl/dataset/{DATASET}"
BASE     = PAGE + "/resource/{rid}/download/{fn}"
API      = f"https://doi.nioz.nl/api/3/action/package_show?id={DATASET}"
# Un solo recurso: virome.tar.gz trae tanto la tabla de clasificacion como el
# FASTA de scaffolds. La version anterior de este script bajaba ademas
# crassvirales.tar.gz solo para leer los identificadores de un GFF.
RESOURCE_FN  = "virome.tar.gz"
RESOURCE_ID  = "742fc743-ad90-42f9-bae7-85c099d87aaa"
VERSION      = "4 (2024-09-26)"
TABLE_SUFFIX = "virus_table.csv"
FASTA_SUFFIX = "Final_scaffold_10kb.fasta.gz"
CRASS_LABEL  = "CRASS"
PREFIX       = "ANTARTICO|"
N_EXPECTED   = 62
OUT          = "antartico.fa"
HASHFILE     = "antartico.sha256"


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


def resolve_resource_id():
    """Id actual del recurso RESOURCE_FN segun la API del deposito.

    Los identificadores de recurso de CKAN no son estables: el deposito puede
    volver a registrar un archivo y dejar la URL anterior en 404 sin que cambie
    la etiqueta de version. Esto ya ocurrio una vez con virome.tar.gz. Devuelve
    (id, None) o (None, motivo).
    """
    try:
        with urllib.request.urlopen(API, timeout=60) as r:
            data = json.load(r)
    except Exception as exc:
        return None, f"no se pudo consultar la API del deposito: {exc}"
    resources = (data.get("result") or {}).get("resources") or []
    if not resources:
        return None, "la API no devolvio recursos para este deposito"
    hits = sorted({x.get("id") for x in resources
                   if (x.get("name") or "").strip() == RESOURCE_FN
                   or (x.get("url") or "").rstrip("/").endswith("/" + RESOURCE_FN)}
                  - {None, ""})
    if len(hits) != 1:
        nombres = ", ".join(sorted({(x.get("name") or "?") for x in resources}))
        return None, (f"la API listo {len(hits)} recursos llamados {RESOURCE_FN}; "
                      f"recursos disponibles: {nombres}")
    return hits[0], None


def _get(url: str, dest: str) -> None:
    tmp = dest + ".part"
    with urllib.request.urlopen(url, timeout=300) as r, open(tmp, "wb") as fh:
        while chunk := r.read(1 << 20):
            fh.write(chunk)
    os.replace(tmp, dest)


def download(workdir: str, resource_id: str | None = None) -> str:
    dest = os.path.join(workdir, RESOURCE_FN)
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        print(f"  ya presente  {RESOURCE_FN}")
        return dest

    rid, explicit = (resource_id, True) if resource_id else (RESOURCE_ID, False)
    print(f"  descargando  {RESOURCE_FN}  (~300 MB)")
    try:
        _get(BASE.format(rid=rid, fn=RESOURCE_FN), dest)
        return dest
    except urllib.error.HTTPError as exc:
        if exc.code != 404 or explicit:
            sys.exit(f"ERROR: no se pudo descargar {RESOURCE_FN} "
                     f"(HTTP {exc.code}) desde el recurso {rid}.\n"
                     f"  Revisa el deposito en {PAGE}")

    # 404 con el id registrado: el recurso pudo haberse vuelto a registrar.
    print(f"  el recurso {rid} ya no existe; buscando el id actual en la API")
    nuevo, motivo = resolve_resource_id()
    if not nuevo:
        sys.exit(f"ERROR: {RESOURCE_FN} no esta disponible en el id registrado "
                 f"({rid}) y {motivo}.\n"
                 f"  Abri {PAGE}, copia el id del recurso {RESOURCE_FN} desde su\n"
                 f"  enlace de descarga (.../resource/<ID>/download/{RESOURCE_FN})\n"
                 f"  y volve a correr con --resource-id <ID>.\n"
                 "  El contenido se seguira verificando contra el checksum.")
    print(f"  id actual: {nuevo}")
    try:
        _get(BASE.format(rid=nuevo, fn=RESOURCE_FN), dest)
    except urllib.error.HTTPError as exc:
        sys.exit(f"ERROR: el id {nuevo} que devolvio la API tampoco sirvio "
                 f"(HTTP {exc.code}).\n  Revisa el deposito en {PAGE}")
    return dest


def crass_ids(handle):
    """Identificadores de los scaffolds clasificados como Crassvirales en virus_table.csv.

    No se asume el nombre de la columna: se busca la columna que contenga el
    valor CRASS y se toman como candidatos los campos de esas filas. El cruce
    final contra los identificadores del FASTA descarta lo que no sea un
    scaffold, y las comprobaciones de numero y de hash cierran la verificacion.
    """
    text = io.TextIOWrapper(handle, encoding="utf-8", errors="replace").read()
    sample = "\n".join(text.splitlines()[:5])
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters=",;\t")
    except csv.Error:
        dialect = csv.excel
    rows = list(csv.DictReader(io.StringIO(text), dialect=dialect))
    if not rows:
        sys.exit(f"ERROR: {TABLE_SUFFIX} no tiene filas")

    cols = [c for c in rows[0]
            if any((r.get(c) or "").strip().upper() == CRASS_LABEL for r in rows)]
    if not cols:
        sys.exit(f"ERROR: ninguna columna de {TABLE_SUFFIX} contiene el valor "
                 f"{CRASS_LABEL!r}.\n  cabeceras encontradas: "
                 f"{', '.join(c for c in rows[0] if c)}\n"
                 "  Revisa el nombre de la etiqueta y ajusta CRASS_LABEL.")
    col = cols[0]
    print(f"  columna de clasificacion: {col!r}")

    wanted = set()
    for r in rows:
        if (r.get(col) or "").strip().upper() != CRASS_LABEL:
            continue
        for v in r.values():
            v = (v or "").strip()
            if len(v) > 5:
                wanted.add(v)
    return wanted


def from_source(workdir: str, resource_id: str | None = None):
    os.makedirs(workdir, exist_ok=True)
    print(f"Deposito NIOZ, version {VERSION}")
    path = download(workdir, resource_id)

    with tarfile.open(path, "r:*") as tar:
        wanted = crass_ids(member(tar, TABLE_SUFFIX))
        print(f"  {len(wanted)} candidatos en {TABLE_SUFFIX}")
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
    ap.add_argument("--allow-changed", action="store_true",
                    help="continuar aunque el contenido no coincida con el registrado; "
                         "los resultados dejan de ser comparables con los del articulo")
    ap.add_argument("--resource-id", metavar="ID",
                    help="id del recurso en el deposito, si el registrado ya no existe "
                         "(se obtiene del enlace de descarga en la pagina del dataset)")
    ap.add_argument("--workdir", default="nioz_cache",
                    help="donde guardar el tarball descargado (por defecto: nioz_cache)")
    args = ap.parse_args()

    records = (from_panel(args.from_panel) if args.from_panel
               else from_source(args.workdir, args.resource_id))
    if not records:
        sys.exit("ERROR: no se recupero ninguna secuencia")
    report(records)

    text = canonical(records)
    digest = hashlib.sha256(text.encode()).hexdigest()
    changed = False

    if args.record:
        with open(HASHFILE, "w", newline="\n") as fh:
            fh.write(f"{digest}  {N_EXPECTED} secuencias  NIOZ version {VERSION}\n")
        print(f"\nhash de referencia registrado en {HASHFILE}\n  {digest}")
    else:
        if not os.path.exists(HASHFILE):
            sys.exit(f"ERROR: falta {HASHFILE}. Generalo primero con --record.")
        expected = open(HASHFILE).read().split()[0]
        if digest == expected:
            print(f"\nverificado contra {HASHFILE}\n  {digest}")
        else:
            changed = True
            msg = ("el contenido recuperado NO coincide con el usado en el manuscrito.\n"
                   f"  esperado {expected}\n  obtenido {digest}\n"
                   f"  El deposito pudo haber cambiado respecto de la version {VERSION}.")
            if not args.allow_changed:
                sys.exit("ERROR: " + msg + "\n"
                         "  Los senuelos del panel ya no serian los mismos. Para construir\n"
                         "  el panel igualmente con el contenido actual, volve a correr con\n"
                         "  --allow-changed; los resultados no seran directamente\n"
                         "  comparables con los del articulo.")
            print("\nADVERTENCIA: " + msg + "\n"
                  "  Se continua por --allow-changed. El panel resultante NO reproduce\n"
                  "  el del articulo y los resultados no son directamente comparables.")

    if len(records) != N_EXPECTED:
        detail = f"ERROR: se esperaban {N_EXPECTED} secuencias y se obtuvieron {len(records)}"
        if not (changed and args.allow_changed):
            sys.exit(detail)
        print(f"ADVERTENCIA: {detail} (se continua por --allow-changed)")

    with open(OUT, "w", newline="\n") as fh:
        fh.write(text)
    print(f"escrito {OUT}")


if __name__ == "__main__":
    main()
