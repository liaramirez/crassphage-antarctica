# crassphage-antarctica

Detection of the human faecal marker crAssphage in Antarctic metagenomes by competitive
mapping against a three-group reference panel.

Manuscript in preparation. Target journal: *Environmental Pollution*.

A Spanish version of this document is in [`README.es.md`](README.es.md).

---

## What it does

Given a set of metagenomes and a reference panel, the pipeline assigns every read to its
best target among three competing groups, and decides presence or absence of the human
marker from coverage-distribution metrics rather than read counts alone.

| Panel group | Contents | Role |
|---|---|---|
| `HUMANO` | *Carjivirus communis* NC_024711.1, 97,065 bp | the marker |
| `CRASSVIRALES` | 149 described genomes, dereplicated | close relatives |
| `ANTARTICO` | 62 crAss-like genomes from Antarctic marine viromes | native decoys |

The `ANTARTICO` group is the control that addresses the central objection: if the signal
came from a crAss-like phage native to the Southern Ocean rather than from human
contamination, those reads would be assigned to that group.

---

## Files

| File | What it is |
|---|---|
| `build_panel.sh` | builds and masks the 212-sequence panel in three verified steps |
| `fetch_antarctic_decoys.py` | retrieves the 62 decoys from the NIOZ repository and verifies the checksum |
| `antartico.sha256` | reference hash of the 62 decoy sequences |
| `panel_insdc.fa` | the panel's 150 INSDC sequences (prototype + 149 *Crassvirales*) |
| `dedup_panel.py` | panel dereplication at ≥99% identity |
| `crass_panel.slurm` | main pipeline, parameterised |
| `presencia_ref.slurm` | presence/absence of any reference genome |
| `separa_mates.slurm` | splits reads left concatenated by `fasterq-dump --concatenate-reads` |
| `spikein.slurm` | detection limit by short-read simulation (ART) |
| `spikein_ont.slurm` | detection limit by dilution of real ONT reads |
| `mapq_test.slurm` | measures the loss caused by MAPQ filtering on the dereplicated panel |
| `perfiles.sh` | coverage profiles and MAPQ counts from existing BAM files |
| `revisa_partidores.sh` | qPCR assay binding sites against the recovered consensus |
| `runs/` | run lists and per-dataset site tables |

The assembled panel is **not** distributed here: see *Provenance of the references*.

---

## How to run

### 1. Build the panel

```bash
python3 fetch_antarctic_decoys.py      # downloads and verifies antartico.fa (62 sequences)
bash build_panel.sh                    # panel_insdc.fa + antartico.fa -> masked panel
```

`build_panel.sh` writes three files and checks each step against the published values,
stopping if any of them does not match:

| File | What it is |
|---|---|
| `panel_final.fa` | raw, 212 sequences, 16,691,998 bp |
| `panel_final_dust.fa` | DUST, soft-masked |
| `panel_final_masked.fa` | **the one the pipeline uses**: 281,859 N |

DUST marks 281,522 of 16,691,998 bp (1.69%), of which 1,623 bp lie in the prototype.

> **Use the masked panel.** Several scripts default `PANEL` to `panel_final.fa` for
> historical compatibility. Always pass `PANEL=$HOME/panel_final_masked.fa`: the published
> results were obtained with the masked panel and the two panels do **not** give the same
> answer (see *Effect of masking*).

### 2. Run the pipeline

```bash
sbatch --export=ALL,PROYECTO=PRJNA1161573,RUNS=$PWD/runs/runs.txt,MODO=ont,MIN_ID=0.90,PANEL=$HOME/panel_final_masked.fa,GUARDAR=1 crass_panel.slurm
```

| Variable | What it controls | Value |
|---|---|---|
| `PROYECTO` | BioProject, used to fetch `base_count` from ENA | — |
| `RUNS` | file with one run accession per line | — |
| `MODO` | minimap2 preset | `ont` \| `sr` |
| `MIN_ID` | minimum identity over the aligned region | 0.90 ONT / 0.95 Illumina |
| `AUTO_ALEN` | derive `MIN_ALEN` per run in `sr` mode | 1 |
| `MIN_ALEN` | minimum aligned length in bp | 120 |
| `MIN_FRAC` | minimum fraction of the read that must align | 0.40 |
| `PANEL` | panel FASTA | `panel_final_masked.fa` |
| `GUARDAR` | 1 keeps the FASTQ files in `~/fastq_cache` | 0 |

Output: `resumen.tsv` with `run gb largo min_alen clado humano crassvir antart breadth_pct
ventanas veredicto`, plus BAM files against the panel and against the prototype alone.

---

## The filters, and why they are what they are

### No MAPQ filter

MAPQ encodes the uniqueness of an alignment. A panel holding 149 closely related
*Crassvirales* genomes assigns low MAPQ to reads that align well but ambiguously **within
the clade**, which is precisely the signal being sought.

Measured on the dereplicated panel, at the identity and geometry thresholds used here,
filtering at MAPQ ≥ 20 discards **50.9%** of the reads that are genuine clade members, and
between 48.3% and 55.8% within individual samples. It converts true positives into false
negatives.

Specificity is enforced instead by competition against the decoy groups and by alignment
geometry, not by uniqueness.

### Identity, aligned length and aligned fraction

Identity alone is not enough, because it is computed **over the aligned region only**: a
302 bp read of which 36 bp align without mismatches scores an identity of 1.00.

Thresholds derived from the empirical distributions in these data, not from convention:

| | median aligned length | max | aligned fraction |
|---|---|---|---|
| true signal (Rothera, STP) | 1,090 bp | 11,803 bp | p10 = 0.60, median 0.90 |
| artefact (*Mirounga leonina* soil) | 42 bp | 108 bp | median 0.14, p90 = 0.19 |

An empty interval separates aligned fractions of 0.19 and 0.60; the 0.40 threshold sits at
its centre. Applying both criteria removes **2,961 of 2,961** artefactual alignments and
retains **226 of 237** reads (95.4%) in the positive sample, including all four assigned to
the human prototype.

The artefact consisted of reads soft-clipped over more than 80% of their length, stacked
within a 92 bp window of `MN693725.1`, a marine virus MAG that the organism-level query
pulled into the panel.

> **`MIN_ALEN` must match the dataset.** The default of 120 bp assumes reads of ~150 bp or
> longer. For 100 bp reads no alignment can reach it and the pipeline would return zero
> everywhere. With `AUTO_ALEN=1` and `MODO=sr` it is derived per run as `0.8 × median`,
> floored at `MIN_ALEN_PISO`. `MIN_FRAC` is relative and needs no adjustment.

> **Concatenated mates.** `fasterq-dump --concatenate-reads` leaves both mates joined in a
> single sequence and the median length comes out at twice the real read length: 202 bp for
> 101 bp reads, 302 bp for 151 bp reads. The pipeline warns when the median exceeds
> `LARGO_SOSPECHOSO` (180 bp) and then uses `MIN_ALEN` unscaled, because scaling from a
> fictitious length produces an inflated threshold. Split the mates with
> `separa_mates.slurm` before trusting the result. For libraries that are legitimately long,
> the warning is a false positive and can be ignored.

### Breadth of coverage and genome windows

Reads assigned to `HUMANO` + `CRASSVIRALES` are remapped against the prototype alone, and
two statistics are measured: the percentage of the 97,065 positions covered at depth ≥ 1,
and how many of 100 equal windows contain at least one covered base.

Together they distinguish a genome that is present from a single point of homology. The
artefact in the seal-associated soil gave 0.13% breadth in **1** window; the real signal in
the STP sample gives 76.22% in **87**.

### Verdict logic

```
clado == 0                        -> absent
antart >= clado                   -> marine-dominated
breadth >= 20 and windows >= 20   -> DETECTED
breadth >= 5  and windows >= 10   -> trace
otherwise                         -> inconclusive
```

### Detection limit

Estimated per platform, because the breadth criterion depends on read length. The threshold
is reached at 12 ONT reads, 100 paired 150 bp reads and 160 paired 101 bp reads,
corresponding to 0.29–0.33 prototype genome equivalents. A single read never produces a
detection. These figures characterise the sensitivity of the bioinformatic criterion and do
not include extraction or library-preparation losses.

---

## Effect of masking

Verified by running the 11 Rothera samples twice with identical parameters, changing only
`PANEL`:

| Run | Raw panel | Masked panel (published) |
|---|---|---|
| `SRR30674295` | 690 reads, 98.34%, 100 windows | **654, 97.95%, 100** |
| `SRR30674301` | 225, 76.50%, 88 | **215, 76.22%, 87** |
| `SRR30674292` | 141, 82.50%, 89 | **133, 81.27%, 88** |
| `SRR30674297` | 128, 67.23%, 81 | **124, 66.29%, 80** |
| `SRR30674300` | 134, 57.18%, 76 | **130, 56.59%, 78** |
| `SRR30674298` | 31, 28.60%, 43 | **31, 28.60%, 43** |
| `SRR30674291` | 9 reads, `inconclusive` | **0, `absent`** |

Masking does not only remove alignments: it also changes the competition, because a read
that aligned to a low-complexity region of one reference may be reassigned to another.
Use `panel_final_masked.fa` to reproduce the published results.

---

## Panel dereplication

The NCBI Nucleotide query `"Crassvirales"[Organism] AND "complete genome"[Title]` returns
both RefSeq records (`NC_*`) and the GenBank records they derive from (`MZ*`, `MT*`,
`BK*`). These are the same genome deposited twice.

With `--secondary=no`, that divides the reads of one variant between identical copies of
the same reference. Verified: `NC_024711.1`, `BK010471.1` and `NC_067194.1` are 100%
identical over 97,056 bp, so the prototype was competing against two copies of itself.

`dedup_panel.py` clusters at ≥99% identity over ≥90% of the shorter sequence and keeps one
representative per cluster, with priority `HUMANO` > `ANTARTICO` > `CRASSVIRALES`. Clusters
spanning more than one group are flagged and **not** merged, because an identity between
panel groups is a biological observation rather than a database duplicate. The panel goes
from 267 to 212 sequences; all 55 collapsed entries belong to `CRASSVIRALES`, which goes
from 204 to 149 genomes. The prototype and all 62 decoys are retained.

Effect on the Rothera STP sample (`SRR30674301`), dereplicated and masked panel:

| | reads |
|---|---|
| clade total | 215 |
| assigned to the prototype (`humano`) | **17** |
| assigned to `CRASSVIRALES` | 198 |
| assigned to `ANTARTICO` | 0 |

Mapping against the prototype alone would recover 17 of 215 clade reads: it **underestimates
the signal by a factor of 12.6**.

None of the 62 Antarctic sequences clustered with a described *Crassvirales* at 99%
identity.

---

## Provenance of the references

**Prototype.** `NC_024711.1`, NCBI Nucleotide.

**Described clade.** Organism-level query in NCBI Nucleotide, dereplicated. The 150 INSDC
sequences are distributed here in `panel_insdc.fa`.

**Antarctic decoys.** Piedade et al. 2024, *Nature Communications* 15:9192,
doi:10.1038/s41467-024-53317-y. The raw reads are in ENA under `PRJEB71789`, but **the
assembled viral scaffolds are distributed only through the NIOZ repository**
(doi:10.25850/nioz/7b.b.wg) and carry no individual INSDC accessions.

That repository declares no licence permitting redistribution, so the 62 sequences are
**not** included here. `fetch_antarctic_decoys.py` retrieves them from the source: it
downloads `virome.tar.gz`, selects the scaffolds that `virus_table.csv` classifies as
`id = CRASS`, intersects them with `Final_scaffold_10kb.fasta.gz`, and verifies the result
against `antartico.sha256`.

The 62 sequences range from 10,471 to 108,409 bp, mean 36,703, total 2,275,613 bp. Most are
partial, which is a conservative condition for their role as competitors.

### Why a checksum is verified

Citing the version of a deposit does not guarantee that the file served is identical to the
one used. This is not hypothetical: in December 2026 the resource identifier of
`virome.tar.gz` changed from `e7bf6aa2-…` to `742fc743-…` **while the declared version (4),
the DOI and the publication date all stayed the same**, leaving the previously recorded URL
returning 404. The content turned out to be identical — the checksum matched — but that was
only known because it was verified.

Since panel dereplication alters the measured signal by a factor of 12.6, a change in the
sequences used as decoys would not be harmless. On a 404 the script resolves the current
identifier through the repository API, accepts `--resource-id` if that API does not respond,
and with `--allow-changed` allows the user to proceed with a different version while warning
that the results are no longer directly comparable with those of the article.

---

## Datasets

| BioProject | What it is | Platform | Role |
|---|---|---|---|
| `PRJNA1161573` | Rothera Point, 11 sediment and biofilm samples | ONT | main case |
| `PRJNA1042642` | 16S amplicons from Rothera | Illumina | context |
| `PRJNA1046061` | Fildes Peninsula soils, incl. Base Científica Antártica Artigas | Illumina | second detection |
| `PRJEB34461` | coastal soils, King George and Livingston Islands | Illumina | baseline |
| `PRJNA1425240` | station surroundings and paired non-station sites at Henryk Arctowski, Arturo Prat and Gabriel de Castilla | Illumina | other stations |
| `PRJNA478120` | Great Wall Station soils | Illumina | other stations |
| `PRJNA1392086` | Antarctic fur seal faecal metagenomes | Illumina | wildlife control |
| `PRJNA661635` | *Pygoscelis* cloacal metagenomes | Illumina | wildlife control |
| `PRJNA342745` | Victoria Land soil viromes | Illumina | remote control |
| `PRJEB71789` | Antarctic marine viromes (raw reads behind the decoys) | Illumina | decoy provenance |

Rothera: Clark et al. 2025, *Environmental Microbiome* 20:9,
doi:10.1186/s40793-025-00671-z.
Artigas: Giménez et al. 2024, *Antarctic Science* 36:441–448,
doi:10.1017/S0954102024000300.

---

## Licence and citation

Code under the MIT licence (see `LICENSE`). Reference sequences retain the licence of their
source repositories.

If you use this pipeline, please cite the manuscript and the code deposit.
