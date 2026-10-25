# crassphage-antarctica

Detección del marcador fecal humano crAssphage en metagenomas antárticos por mapeo
competitivo contra un panel de tres grupos.

Manuscrito en preparación. Objetivo: *Environmental Pollution*.

---

## Qué hace

Dado un conjunto de metagenomas y un panel de referencias, el pipeline asigna cada
lectura a su mejor blanco entre tres grupos en competencia, y decide presencia o
ausencia del marcador humano con métricas de distribución de cobertura en vez de solo
conteo de lecturas.

| Grupo del panel | Contenido | Función |
|---|---|---|
| `HUMANO` | *Carjivirus communis* NC_024711.1, 97.065 pb | el marcador |
| `CRASSVIRALES` | 149 genomas descritos, deduplicados | parientes cercanos |
| `ANTARTICO` | 62 crAss-like de viromas marinos antárticos | señuelo nativo |

El grupo `ANTARTICO` es el control que responde a la objeción central: si la señal
viniera de un fago crAss-like nativo del océano Austral y no de contaminación humana,
esas lecturas se irían a ese grupo.

---

## Archivos

| Archivo | Qué es |
|---|---|
| `crass_panel.slurm` | pipeline principal, parametrizado |
| `dedup_panel.py` | deduplicación del panel por identidad ≥99% |
| `presencia_ref.slurm` | presencia/ausencia de cualquier genoma de referencia |
| `revisa_partidores.sh` | sitios de unión de los ensayos de qPCR vs consenso recuperado |
| `panel_final.fa` | el panel de 212 secuencias, listo para usar |
| `runs/` | listas de corridas y tablas de sitios por dataset |

---

## Cómo correr

```bash
sbatch --export=ALL,\
PROYECTO=PRJNA1161573,\
RUNS=$HOME/runs.txt,\
MODO=ont,\
MIN_ID=0.90,\
PANEL=$HOME/panel_final.fa,\
GUARDAR=1 \
crass_panel.slurm
```

| Variable | Qué controla | Valor |
|---|---|---|
| `PROYECTO` | BioProject, para traer `base_count` de ENA | — |
| `RUNS` | archivo con un accession por línea | — |
| `MODO` | preset de minimap2 | `ont` \| `sr` |
| `MIN_ID` | identidad mínima sobre la región alineada | 0.90 ONT / 0.95 Illumina |
| `MIN_ALEN` | largo alineado mínimo en pb | **ver abajo** |
| `MIN_FRAC` | fracción de la lectura que debe alinear | 0.40 |
| `GUARDAR` | 1 conserva los fastq en `~/fastq_cache` | 0 |

Salida: `resumen.tsv` con `run gb clado humano crassvir antart breadth_pct ventanas veredicto`,
más los BAM contra el panel y contra el prototipo solo.

---

## Los filtros, y por qué son así

### Sin filtro de MAPQ

MAPQ codifica la unicidad del alineamiento. Un panel con 149 genomas de *Crassvirales*
estrechamente relacionados asigna MAPQ bajo a lecturas que alinean bien pero de forma
ambigua **dentro del clado**, que es precisamente la señal que buscamos. Filtrar a
MAPQ ≥ 20 descarta verdaderos positivos.

La especificidad se impone por competencia contra los grupos señuelo y por la geometría
del alineamiento, no por unicidad.

### Identidad, largo alineado y fracción alineada

La identidad sola no basta, porque se calcula **solo sobre la región alineada**: una
lectura de 302 pb de la que alinean 36 pb sin desapareamientos da identidad 1.00.

Umbrales derivados de las distribuciones empíricas, no por convención:

| | mediana alen | máx alen | fracción alineada |
|---|---|---|---|
| señal verdadera (Rothera, STP) | 1.090 pb | 11.803 pb | p10 = 0.60, med 0.90 |
| artefacto (suelo de *Mirounga leonina*) | 42 pb | 108 pb | p90 = 0.19 |

Hay una banda vacía entre fracciones alineadas de 0.19 y 0.60; el umbral de 0.40 está
en su centro. Aplicar ambos criterios elimina **2.961 de 2.961** alineamientos
artefactuales y conserva **226 de 237** lecturas en la muestra positiva.

El artefacto eran lecturas con recorte blando masivo apiladas en una ventana de 92 pb
de `MN693725.1`, un MAG de virus marino que la consulta por organismo arrastró al panel.

> **`MIN_ALEN` se ajusta a cada dataset.** El valor por defecto de 120 pb asume lecturas
> de ~150 pb o más. Para lecturas de 100 pb ningún alineamiento puede alcanzarlo y el
> pipeline devolvería cero en todo. Regla: `MIN_ALEN ≈ 0.8 × largo de la punta`.
> `MIN_FRAC` sí es relativo y no necesita ajuste.

### Amplitud de cobertura y ventanas

Las lecturas asignadas a `HUMANO` + `CRASSVIRALES` se remapean contra el prototipo solo,
y se miden dos cosas: el porcentaje de las 97.065 posiciones cubiertas a profundidad ≥ 1,
y en cuántos de 100 tramos iguales hay al menos una base cubierta.

Distinguen un genoma presente de una homología puntual. El artefacto de la muestra de
foca daba amplitud 0,13% en **1** ventana; la señal real da 76,5% en **88**.

### Lógica del veredicto

```
clado == 0                        -> ausente
antart >= clado                   -> dominado_por_marino
breadth >= 20 y ventanas >= 20    -> DETECTADO
breadth >= 5  y ventanas >= 10    -> traza
resto                             -> dudoso
```

---

## Deduplicación del panel

La consulta `"Crassvirales"[Organism] AND "complete genome"[Title]` en NCBI Nucleotide
devuelve tanto registros RefSeq (`NC_*`) como los registros GenBank de los que derivan
(`MZ*`, `MT*`, `BK*`). Son el mismo genoma depositado dos veces.

Con `--secondary=no`, eso reparte las lecturas de una variante entre copias idénticas de
la misma referencia. Verificado: `NC_024711.1`, `BK010471.1` y `NC_067194.1` son 100%
idénticas sobre 97.056 pb, o sea el prototipo competía contra dos copias de sí mismo.

`dedup_panel.py` agrupa por identidad ≥ 99% sobre ≥ 90% de la secuencia más corta y
conserva un representante por grupo, con prioridad `HUMANO` > `ANTARTICO` > `CRASSVIRALES`.
Los grupos que mezclan prefijos distintos se marcan y **no** se fusionan, porque una
identidad entre grupos del panel es información biológica y no un duplicado de base de datos.

Efecto medido en la muestra del STP de Rothera:

| | panel duplicado | panel deduplicado |
|---|---|---|
| clado total | 226 | 225 |
| `humano` | 4 | **19** |
| `crassvirales` | 222 | 206 |
| `antartico` | 0 | **0** |

Mapear contra referencia única recupera 19 de 225 lecturas del clado: **subestima en un
factor de ~12**.

Ninguna de las 62 secuencias antárticas agrupó con un *Crassvirales* descrito al 99% de
identidad.

---

## Procedencia de las referencias

**Prototipo.** `NC_024711.1`, NCBI Nucleotide.

**Clado descrito.** Consulta por organismo en NCBI Nucleotide, deduplicada.

**Señuelos antárticos.** Piedade et al. 2024, *Nature Communications* 15:9192,
doi:10.1038/s41467-024-53317-y. Las lecturas crudas están en ENA bajo `PRJEB71789`, pero
**los scaffolds virales ensamblados se distribuyen solo por el dataverse del NIOZ**
(doi:10.25850/nioz/7b.b.wg) y no tienen accesión individual en INSDC.

Los 62 nombres se extraen de la columna seqid de
`Crassvirales/Crassvirales_genomes_meta_and_refseq_annotation.gff` y las secuencias de
`virome.tar.gz`, en `viral_scaffolds/Final_scaffold_10kb.fasta.gz`. Van de 10.471 a
108.409 pb, media 36.703, total 2,28 Mb. Son parciales para la mayoría de las entradas,
lo cual es conservador para su función de competidores.

Por eso `panel_final.fa` se distribuye con este repositorio: sin él el análisis no es
reproducible.

---

## Datasets

| BioProject | Qué es | Plataforma | Rol |
|---|---|---|---|
| `PRJNA1161573` | Rothera Point, 11 muestras intermareales | ONT | caso |
| `PRJEB34461` | suelos costeros, King George y Livingston, 10 muestras | Illumina | línea base sin base cercana |
| `PRJNA1042642` | amplicones 16S de Rothera | Illumina | contexto |

Rothera: Clark et al. 2025, *Environmental Microbiome* 20:9,
doi:10.1186/s40793-025-00671-z.

---

## Pendiente

- Spike-in in silico para el límite de detección. Negativo más profundo: `SRR30674296`, 2,26 Gb.
- Consenso agrupado de las 11 muestras de Rothera (~10x) para la terminasa grande y los
  sitios de los ensayos de qPCR.
- Ubicación de TerL en el alineamiento curado del NIOZ (1.212 secuencias).
- Volver a medir la pérdida por filtro de MAPQ sobre el panel deduplicado. La cifra previa
  de 63% venía del panel con duplicados y está inflada.
- Búsqueda de otros datasets de escopeta de estaciones antárticas.
