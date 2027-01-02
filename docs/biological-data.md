# The curated biological collection

WP-11 asked for a biological data layer — six subpackages, seven modalities
named as priority sources, and identifier harmonization, tissue metadata,
missingness tracking, dataset versioning and provenance manifests. Its
acceptance criterion: **at least two modalities ingested, harmonized, QC'd
and queryable with complete sample provenance.**

It also said, in so many words: *"Avoid downloading every available dataset.
Build a carefully curated reference collection first."*

## What was built

```
backend/data/
├── ingestion/        one HTTP client; one module per source
├── preprocessing/    source payload shapes → flat, sorted records
├── harmonization/    the identifier join, and why the obvious one fails
├── quality_control/  missingness, specificity, and named caveats
├── provenance/       manifests: digest, release, query, licence, citation
└── registry/         the curated collection itself
```

Plus `backend/data/store.py`, the single queryable surface, and
`scripts/fetch_biological_data.py` with `--write`, `--verify` and
`--refetch`.

## The collection

**Twenty-nine molecules, 232 KB in total.** Each is the molecular correlate
of something EVA already models mechanistically — the hormone a partition
secretes, the transporter a flux passes through, the enzyme a rate rule is
named after. That is what makes the data answerable to the simulation
rather than merely adjacent to it.

| modality | source | release | records |
|---|---|---|---|
| Proteomics | UniProtKB, reviewed (Swiss-Prot) | current | 29 entries |
| Transcriptomics | GTEx Portal, open access | `gtex_v10` | 1566 medians over 54 tissues |

Both licences are recorded as manifest **fields**, not prose: UniProt is
CC BY 4.0 and asks that its copyright statement travel with each copy, and
the GTEx Portal asks a redistributor to state which release it carries.
Pinning the current release is how the second condition is met.

**Only open-access summary data was taken** — medians over tissues. No
individual-level genotypes and no donor metadata: those are protected, held
in dbGaP behind an access request, and nothing here asks for them.

## The finding: joining on the version suffix loses two thirds of the data

Both sources name a gene with an Ensembl accession and a release suffix.
They usually disagree on the suffix:

| join key | molecules matched |
|---|---|
| full identifier, e.g. `ENSG00000174697.6` | **9 / 29** |
| accession, e.g. `ENSG00000174697` | **29 / 29** |

Twenty of twenty-nine differ, almost always by one release. **The failure is
silent in both directions.** UniProt simply has no row to join. And GTEx's
expression endpoint, given a version its release does not carry, answers
with **zero rows and an HTTP 200** — not an error. A pipeline that joined
naively would report two thirds of its genes as *unexpressed* rather than as
*unmatched*, which is a wrong answer rather than a missing one.

So the rule, enforced by tests: **join on the accession; keep each source's
versioned identifier as provenance.** Dropping the suffix entirely is the
opposite mistake — it is what records which annotation release a number was
computed against.

One protein in the collection (`SLC2A4`, GLUT4) maps to two gene
identifiers. That is a real case, not a parsing error.

## EVA's organ assignments, checked against an external atlas

A falsifiable prediction about EVA's own partition: if EVA assigns a
molecule to an organ, that organ's tissue should be where the transcript is
most abundant. The atlas had no part in building EVA.

**Twenty-three of twenty-nine hold**, several emphatically:

| molecule | tissue | median (TPM) | note |
|---|---|---|---|
| INS | Pancreas | 2898.83 | 5223× the next tissue |
| GH1 | Pituitary | 56668.20 | |
| POMC | Pituitary | 29858.20 | |
| NPPA | Heart atrial appendage | 29335.50 | |
| SFTPC | Lung | 1615.83 | |
| PNPLA2 | Adipose subcutaneous | 920.64 | WP-09's basal lipolysis |
| LEP | Adipose subcutaneous | 187.99 | the adipokine WP-09 declares absent |

**The six that fail are not reassignments.** Each is a documented limit of
bulk tissue transcriptomics, in four classes:

| class | molecules | why |
|---|---|---|
| Rare-cell dilution | SST, GCK, EPO | islets are 1–2% of the pancreas; the fibroblasts that make erythropoietin are rarer still in the cortex |
| Isoform invisibility | ACE | the testis expresses a distinct germinal isoform from an internal promoter, which a gene-level median cannot separate |
| Name against expression | PYGL | "liver glycogen phosphorylase" is named for where its role was described; whole blood ranks first |
| Atlas coverage | PTH | GTEx samples no parathyroid, so its apparent maximum of 0.18 TPM is noise |

None is a reason to move a molecule in EVA. All four are reasons not to let
a bulk median arbitrate where a molecule acts — which is why the
quality-control module *reports* them rather than resolving them.

## What this does not do

- **Nothing in EVA reads it.** The collection is queryable and it checks the
  registry's assignments, but no organ module takes a parameter, an initial
  condition or a rate from it. That is deliberate: a bulk median is not a
  rate constant, and inferring one would be the unfounded calibration the
  evidence tiers exist to prevent. WP-11 delivers a data layer *beside* the
  simulation, not yet underneath it.
- **No per-sample data, so no batch-effect analysis.** WP-11 asks for sample
  metadata, experimental conditions and batch-effect analysis; none is
  possible on medians, which have no donors, no batches and no conditions.
  Missingness is tracked at the level the data has. Saying so is more useful
  than a batch-correction routine with nothing to correct.
- **Five of seven modalities are absent.** Genomics, metabolomics,
  single-cell, spatial omics and molecular interactions. Single-cell is the
  one that would most change what is here: it would resolve the rare-cell
  dilution behind three of the six disagreements, because islet delta cells
  are only invisible in a homogenate.

## Reproducing it

```
python scripts/fetch_biological_data.py --verify    # offline, re-digests
python scripts/fetch_biological_data.py --refetch   # asks the sources again
python scripts/fetch_biological_data.py --write     # refetch and rewrite
```

`--verify` is the gate: every read through `store` re-checks the digest, so a
query cannot answer from an edited file. `--refetch` is the check that
catches a source revising data under a stable release name.
