# crassphage-antarctica

Detección del marcador fecal humano crAssphage en metagenomas antárticos por mapeo
competitivo contra un panel de tres grupos.

Manuscrito en preparación. Objetivo: *Environmental Pollution*.

La versión en inglés de este documento está en [`README.md`](README.md).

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
| `build_panel.sh` | construye y enmascara el panel de 212 secuencias, en tres pasos verificados |
| `fetch_antarctic_decoys.py` | recupera los 62 señuelos desde el NIOZ y verifica el checksum |
| `antartico.sha256` | hash de referencia de los 62 señuelos |
| `panel_insdc.fa` | las 150 secuencias de INSDC del panel (prototipo + 149 *Crassvirales*) |
| `dedup_panel.py` | deduplicación del panel por identidad ≥99% |
| `crass_panel.slurm` | pipeline principal, parametrizado |
| `presencia_ref.slurm` | presencia/ausencia de cualquier genoma de referencia |
| `separa_mates.slurm` | separa lecturas que `fasterq-dump --concatenate-reads` dejó pegadas |
| `spikein.slurm` | límite de detección por simulación de lecturas cortas (ART) |
| `spikein_ont.slurm` | límite de detección por dilución de lecturas ONT reales |
| `mapq_test.slurm` | mide la pérdida por filtro de MAPQ sobre el panel deduplicado |
| `perfiles.sh` | perfiles de cobertura y recuento de MAPQ desde los BAM existentes |
| `revisa_partidores.sh` | sitios de unión de los ensayos de qPCR vs consenso recuperado |
| `runs/` | listas de corridas y tablas de sitios por dataset |

El panel armado **no** se distribuye aquí: ver *Procedencia de las referencias*.

---

## Cómo correr

### 1. Construir el panel

```bash
python3 fetch_antarctic_decoys.py      # descarga y verifica antartico.fa (62 secuencias)
bash build_panel.sh                    # panel_insdc.fa + antartico.fa -> panel enmascarado
```

`build_panel.sh` produce tres archivos y comprueba cada paso contra los valores
publicados; si alguno no calza, se detiene:

| Archivo | Qué es |
|---|---|
| `panel_final.fa` | crudo, 212 secuencias, 16.691.998 pb |
| `panel_final_dust.fa` | DUST, enmascarado blando |
| `panel_final_masked.fa` | **el que usa el pipeline**: 281.859 N |

DUST marca 281.522 de 16.691.998 pb (1,69 %), de los cuales 1.623 pb caen en el
prototipo.

> **Usar el panel enmascarado.** Varios scripts traen `PANEL` apuntando a
> `panel_final.fa` por compatibilidad histórica. Pasar siempre
> `PANEL=$HOME/panel_final_masked.fa`: los resultados publicados se obtuvieron con el
> panel enmascarado y los dos paneles **no** dan lo mismo (ver *Efecto del
> enmascaramiento*).

### 2. Correr el pipeline

```bash
sbatch --export=ALL,PROYECTO=PRJNA1161573,RUNS=$PWD/runs/runs.txt,MODO=ont,MIN_ID=0.90,PANEL=$HOME/panel_final_masked.fa,GUARDAR=1 crass_panel.slurm
```

| Variable | Qué controla | Valor |
|---|---|---|
| `PROYECTO` | BioProject, para traer `base_count` de ENA | — |
| `RUNS` | archivo con un accession por línea | — |
| `MODO` | preset de minimap2 | `ont` \| `sr` |
| `MIN_ID` | identidad mínima sobre la región alineada | 0.90 ONT / 0.95 Illumina |
| `AUTO_ALEN` | deriva `MIN_ALEN` por corrida en modo `sr` | 1 |
| `MIN_ALEN` | largo alineado mínimo en pb | 120 |
| `MIN_FRAC` | fracción de la lectura que debe alinear | 0.40 |
| `PANEL` | fasta del panel | `panel_final_masked.fa` |
| `GUARDAR` | 1 conserva los fastq en `~/fastq_cache` | 0 |

Salida: `resumen.tsv` con `run gb largo min_alen clado humano crassvir antart
breadth_pct ventanas veredicto`, más los BAM contra el panel y contra el prototipo solo.

---

## Los filtros, y por qué son así

### Sin filtro de MAPQ

MAPQ codifica la unicidad del alineamiento. Un panel con 149 genomas de *Crassvirales*
estrechamente relacionados asigna MAPQ bajo a lecturas que alinean bien pero de forma
ambigua **dentro del clado**, que es precisamente la señal que buscamos.

Medido sobre el panel ya deduplicado, con los umbrales de identidad y geometría de aquí:
filtrar a MAPQ ≥ 20 descarta el **50,9 %** de las lecturas que son miembros genuinos del
clado, y entre 48,3 % y 55,8 % según la muestra. Convierte verdaderos positivos en falsos
negativos.

La especificidad se impone por competencia contra los grupos señuelo y por la geometría
del alineamiento, no por unicidad.

### Identidad, largo alineado y fracción alineada

La identidad sola no basta, porque se calcula **solo sobre la región alineada**: una
lectura de 302 pb de la que alinean 36 pb sin desapareamientos da identidad 1.00.

Umbrales derivados de las distribuciones empíricas, no por convención:

| | mediana alen | máx alen | fracción alineada |
|---|---|---|---|
| señal verdadera (Rothera, STP) | 1.090 pb | 11.803 pb | p10 = 0.60, med 0.90 |
| artefacto (suelo de *Mirounga leonina*) | 42 pb | 108 pb | med 0.14, p90 = 0.19 |

Hay una banda vacía entre fracciones alineadas de 0.19 y 0.60; el umbral de 0.40 está
en su centro. Aplicar ambos criterios elimina **2.961 de 2.961** alineamientos
artefactuales y conserva **226 de 237** lecturas (95,4 %) en la muestra positiva,
incluidas las cuatro asignadas al prototipo humano.

El artefacto eran lecturas con recorte blando sobre más del 80 % de su longitud,
apiladas en una ventana de 92 pb de `MN693725.1`, un MAG de virus marino que la consulta
por organismo arrastró al panel.

> **`MIN_ALEN` se ajusta a cada dataset.** El valor por defecto de 120 pb asume lecturas
> de ~150 pb o más. Para lecturas de 100 pb ningún alineamiento puede alcanzarlo y el
> pipeline devolvería cero en todo. Con `AUTO_ALEN=1` y `MODO=sr` se deriva por corrida
> como `0.8 × mediana`, con piso `MIN_ALEN_PISO`. `MIN_FRAC` sí es relativo y no
> necesita ajuste.

> **Mates concatenados.** `fasterq-dump --concatenate-reads` deja los dos mates pegados
> en una sola secuencia y la mediana queda en el doble del largo real: 202 pb para
> lecturas de 101, 302 pb para las de 151. El pipeline avisa cuando la mediana supera
> `LARGO_SOSPECHOSO` (180 pb) y en ese caso usa `MIN_ALEN` sin escalar, porque escalar
> desde un largo ficticio produce un umbral inflado. Separar los mates con
> `separa_mates.slurm` antes de confiar en el resultado. En librerías legítimamente
> largas el aviso es un falso positivo y puede ignorarse.

### Amplitud de cobertura y ventanas

Las lecturas asignadas a `HUMANO` + `CRASSVIRALES` se remapean contra el prototipo solo,
y se miden dos cosas: el porcentaje de las 97.065 posiciones cubiertas a profundidad ≥ 1,
y en cuántos de 100 tramos iguales hay al menos una base cubierta.

Distinguen un genoma presente de una homología puntual. El artefacto de la muestra de
foca daba amplitud 0,13 % en **1** ventana; la señal real de la muestra del STP da
76,22 % en **87**.

### Lógica del veredicto

```
clado == 0                        -> ausente
antart >= clado                   -> dominado_por_marino
breadth >= 20 y ventanas >= 20    -> DETECTADO
breadth >= 5  y ventanas >= 10    -> traza
resto                             -> dudoso
```

### Límite de detección

Estimado por plataforma, porque el criterio de amplitud depende del largo de lectura.
El umbral se alcanza con 12 lecturas ONT, 100 pares de 150 pb y 160 pares de 101 pb, que
corresponden a 0,29–0,33 equivalentes de genoma del prototipo. Una sola lectura nunca
produce una detección. Estas cifras caracterizan la sensibilidad del criterio
bioinformático y no incluyen pérdidas de extracción ni de preparación de librería.

---

## Efecto del enmascaramiento

Verificado corriendo las 11 muestras de Rothera dos veces, con parámetros idénticos y
cambiando solo `PANEL`:

| Corrida | Panel crudo | Panel enmascarado (publicado) |
|---|---|---|
| `SRR30674295` | 690 lecturas, 98,34 %, 100 ventanas | **654, 97,95 %, 100** |
| `SRR30674301` | 225, 76,50 %, 88 | **215, 76,22 %, 87** |
| `SRR30674292` | 141, 82,50 %, 89 | **133, 81,27 %, 88** |
| `SRR30674297` | 128, 67,23 %, 81 | **124, 66,29 %, 80** |
| `SRR30674300` | 134, 57,18 %, 76 | **130, 56,59 %, 78** |
| `SRR30674298` | 31, 28,60 %, 43 | **31, 28,60 %, 43** |
| `SRR30674291` | 9 lecturas, `dudoso` | **0, `ausente`** |

El enmascaramiento no solo quita alineamientos: también cambia la competencia, porque
una lectura que se pegaba a una región de baja complejidad de una referencia puede
reasignarse a otra. Por eso hay que usar `panel_final_masked.fa` para reproducir los
resultados publicados.

---

## Deduplicación del panel

La consulta `"Crassvirales"[Organism] AND "complete genome"[Title]` en NCBI Nucleotide
devuelve tanto registros RefSeq (`NC_*`) como los registros GenBank de los que derivan
(`MZ*`, `MT*`, `BK*`). Son el mismo genoma depositado dos veces.

Con `--secondary=no`, eso reparte las lecturas de una variante entre copias idénticas de
la misma referencia. Verificado: `NC_024711.1`, `BK010471.1` y `NC_067194.1` son 100 %
idénticas sobre 97.056 pb, o sea el prototipo competía contra dos copias de sí mismo.

`dedup_panel.py` agrupa por identidad ≥ 99 % sobre ≥ 90 % de la secuencia más corta y
conserva un representante por grupo, con prioridad `HUMANO` > `ANTARTICO` > `CRASSVIRALES`.
Los grupos que mezclan prefijos distintos se marcan y **no** se fusionan, porque una
identidad entre grupos del panel es información biológica y no un duplicado de base de
datos. El panel baja de 267 a 212 secuencias; las 55 colapsadas son todas del grupo
`CRASSVIRALES`, que va de 204 a 149 genomas. El prototipo y los 62 señuelos se conservan.

Efecto sobre la muestra del STP de Rothera (`SRR30674301`), panel deduplicado y
enmascarado:

| | lecturas |
|---|---|
| clado total | 215 |
| asignadas al prototipo (`humano`) | **17** |
| asignadas a `CRASSVIRALES` | 198 |
| asignadas a `ANTARTICO` | 0 |

Mapear solo contra el prototipo recuperaría 17 de 215 lecturas del clado: **subestima la
señal en un factor de 12,6**.

Ninguna de las 62 secuencias antárticas agrupó con un *Crassvirales* descrito al 99 % de
identidad.

---

## Procedencia de las referencias

**Prototipo.** `NC_024711.1`, NCBI Nucleotide.

**Clado descrito.** Consulta por organismo en NCBI Nucleotide, deduplicada. Las 150
secuencias de INSDC se distribuyen aquí en `panel_insdc.fa`.

**Señuelos antárticos.** Piedade et al. 2024, *Nature Communications* 15:9192,
doi:10.1038/s41467-024-53317-y. Las lecturas crudas están en ENA bajo `PRJEB71789`, pero
**los scaffolds virales ensamblados se distribuyen solo por el depósito del NIOZ**
(doi:10.25850/nioz/7b.b.wg) y no tienen accesión individual en INSDC.

Ese depósito no declara licencia que permita redistribución, de modo que las 62
secuencias **no** se incluyen aquí. `fetch_antarctic_decoys.py` las recupera de la fuente:
baja `virome.tar.gz`, selecciona los scaffolds que `virus_table.csv` clasifica con
`id = CRASS`, los cruza contra `Final_scaffold_10kb.fasta.gz` y verifica el resultado
contra `antartico.sha256`.

Las 62 secuencias van de 10.471 a 108.409 pb, media 36.703, total 2.275.613 pb. Son
parciales para la mayoría de las entradas, lo cual es conservador para su función de
competidores.

### Por qué se verifica un checksum

Citar la versión del depósito no garantiza que el archivo servido sea idéntico al que se
usó. Esto no es hipotético: en diciembre de 2026 el identificador de recurso de
`virome.tar.gz` cambió de `e7bf6aa2-…` a `742fc743-…` **sin que cambiaran la versión
declarada (4), el DOI ni la fecha de publicación**, dejando la URL anterior en 404. El
contenido resultó ser el mismo —el checksum coincidió— pero eso solo se supo por haberlo
verificado.

Como la deduplicación del panel altera la señal medida en un factor de 12,6, un cambio en
las secuencias usadas como señuelos no sería inocuo. El script, ante un 404, resuelve el
identificador actual por la API del depósito, acepta `--resource-id` si esa API no
responde, y con `--allow-changed` permite continuar con una versión distinta advirtiendo
que los resultados dejan de ser comparables con los del artículo.

---

## Datasets

| BioProject | Qué es | Plataforma | Rol |
|---|---|---|---|
| `PRJNA1161573` | Rothera Point, 11 muestras de sedimento y biofilm | ONT | caso principal |
| `PRJNA1042642` | amplicones 16S de Rothera | Illumina | contexto |
| `PRJNA1046061` | suelos de península Fildes, incluye Base Científica Antártica Artigas | Illumina | segunda detección |
| `PRJEB34461` | suelos costeros, islas Rey Jorge y Livingston | Illumina | línea base |
| `PRJNA1425240` | alrededores de estación y sitios pareados sin infraestructura en Henryk Arctowski, Arturo Prat y Gabriel de Castilla | Illumina | otras estaciones |
| `PRJNA478120` | suelos de la estación Gran Muralla | Illumina | otras estaciones |
| `PRJNA1392086` | heces de lobo fino antártico | Illumina | control de fauna |
| `PRJNA661635` | metagenomas cloacales de *Pygoscelis* | Illumina | control de fauna |
| `PRJNA342745` | viromas de suelo de Victoria Land | Illumina | control remoto |
| `PRJEB71789` | viromas marinos antárticos (lecturas crudas de los señuelos) | Illumina | procedencia del señuelo |

Rothera: Clark et al. 2025, *Environmental Microbiome* 20:9,
doi:10.1186/s40793-025-00671-z.
Artigas: Giménez et al. 2024, *Antarctic Science* 36:441–448,
doi:10.1017/S0954102024000300.

---

## Licencia y cita

Código bajo licencia MIT (ver `LICENSE`). Las secuencias de referencia conservan la
licencia de sus depósitos de origen.

Si usas este pipeline, cita el manuscrito y el depósito de código.
