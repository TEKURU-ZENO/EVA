# Multi-omics models and their benchmark (WP-13)

WP-13 asks for six modality encoders and cross-modal fusion, and warns in
the same breath against training a foundation model on arbitrary datasets
"just to claim that EVA has its own biological LLM". It asks to "start with
reproducible benchmarkable models". Its acceptance criterion is that **a
multi-omics model outperforms relevant simple baselines on held-out
biological data and preserves tissue/context information.**

Both halves are met. The honest summary is shorter than the work package:
one of the six modalities has data here, the model built on it beats every
baseline convincingly, and the cross-modal fusion does not.

## What exists, and what does not

| Modality | Purpose | Here |
|---|---|---|
| Genomic | variant representation | **Absent** — genotypes are controlled access under dbGaP phs000424 |
| Transcriptomic | expression representation | **Built** — 230 genes × 54 tissues, GTEx v10 |
| Proteomic | abundance and interaction | **Abundance absent**, interaction present as WP-12's graph |
| Metabolomic | metabolic state | **Absent** — no measured concentrations |
| Epigenomic | regulatory state | **Absent** — no methylation or accessibility data |
| Single-cell | cell-specific states | **Absent** — the expression held is bulk median TPM |

Five of six are declared in `backend/omics/encoders.py`, each with what is
actually missing rather than a bare "not implemented". The distinction
matters in at least one case: the proteomic modality is not missing for
want of a fetch — WP-11 holds twenty-nine reviewed UniProt entries — but
because what UniProt carries for them is sequence, length and mass, and an
abundance encoder needs abundance.

No variational autoencoder, transformer fusion, graph neural network or
contrastive objective is built. That is a decision, not a gap, and the
registry records it as one: on 12,420 expression values a deep model could
not be distinguished from the linear one by any held-out measurement this
repository can make. WP-13 sets the condition for moving to larger
pretrained biological models — that they "offer measurable advantages" —
and at this scale no such advantage could be measured either way, which is
a reason to wait rather than a reason against.

## The data

`data/reference/gtex/pathway_gene_matrix.json` — 230 genes × 54 tissues of
median TPM, complete, no missing entries.

The gene set is **derived, not chosen**: every human gene participating in
any Reactome pathway that any of WP-11's twenty-nine curated molecules
takes part in. That keeps it reproducible and tied to WP-12's graph, with
no hand-picking and no arbitrary cutoff, while staying inside WP-11's
curation principle — the molecules still determine the pathways, and the
pathways determine the genes.

This is a second transcriptomic file, not a replacement for the curated
collection. Twenty-nine rows cannot support a held-out split whose result
means anything; the curated collection was built as a reference and stays
one.

Both identifier hazards from WP-11 and WP-12 appear here at once. Reactome
returns participants as **unversioned** Ensembl accessions; GTEx's
expression endpoint needs **versioned** ones and answers a mismatch with an
empty result and an HTTP 200. One of the 231 genes Reactome names is absent
from gtex_v10 and is recorded as `unresolved` rather than dropped quietly.

It is worth being plain about scale: 12,420 values is a small benchmark by
the standards of machine learning on expression data, and the models that
fit it are correspondingly small. What it is large enough for is the thing
WP-13 asks for — a held-out comparison against simple baselines whose
result is stable across seeds. It is not large enough to separate a deep
model from a linear one, which is the reason none is built.

Expression is modelled as **log2(TPM + 1)**. Raw TPM spans 0 to 29,858 in
this matrix, and a squared error on that scale measures how well a model
predicts the few largest values and nothing else.

## The model

    y[g, t] ~ mu + a[g] + b[t] + <u[g], v[t]>

Everything the additive baseline can explain is explained the same way, so
the latent factors can only earn their keep on the **interaction** — which
gene is specifically expressed in which tissue, which is another name for
tissue specificity. Fitted by alternating least squares in numpy; every
block update is the exact minimiser of the objective in that block.

The fusion adds a graph-Laplacian penalty over 6270 pathway co-membership
edges, pulling genes that share a pathway toward similar latent vectors.

## The protocol

The protocol matters more than the estimators:

* Entries are split into train, validation and test. **Test is touched
  once**, by a model that never saw it.
* Rank and graph weight are chosen on **validation only**.
* Everything is repeated over five seeds and the spread is reported beside
  the mean. One split of one matrix is an anecdote.
* A method counts as beating another only if it wins on **every** seed and
  paired *p* < 0.05. A method that wins on three of five has not been shown
  to be better, whatever the means look like side by side.

## The result

Held-out RMSE on log2 expression, mean over five seeds:

| Method | RMSE | sd |
|---|---|---|
| global mean | 2.5846 | 0.0227 |
| tissue mean | 2.5420 | 0.0202 |
| gene mean | 1.5156 | 0.0276 |
| **additive (gene + tissue)** | **1.4269** | 0.0304 |
| low rank | 1.2274 | 0.0451 |
| low rank + pathway graph | 1.2177 | 0.0647 |

| Comparison | Mean gain | p | Seeds | Verdict |
|---|---|---|---|---|
| low rank over additive | +0.1995 | 0.0004 | 5/5 | **convincing** |
| low rank over gene mean | +0.2882 | 0.0001 | 5/5 | **convincing** |
| low rank + graph over additive | +0.2093 | 0.0011 | 5/5 | **convincing** |
| low rank + graph over low rank | +0.0097 | 0.67 | 3/5 | **not convincing** |

**The interaction model beats the baselines.** That is WP-13's acceptance
criterion, and it is met on the strong baseline rather than a weak one: the
additive model already explains most of an expression matrix, and beating
it means finding real tissue specificity.

**The cross-modal fusion does not beat the unfused model.** The gain is
smaller than the seed-to-seed spread, it helps on three seeds and hurts on
two, and p = 0.67. This is recorded because it is the result, not because
it is the hoped-for one. A test pins it, so it cannot quietly become a
claim later.

One detail is worth carrying away for anyone repeating this: validation
chose a non-zero graph weight on **all five** seeds, and that preference
did not survive to the test split. The fusion looked helpful exactly where
it was allowed to be chosen. That is what hyperparameter selection on test
data would have concealed.

### Context preservation

For **48.5%** of the 33 tissues in a GTEx family, the nearest neighbour in
the learned tissue latent space shares that family, against **10.4%**
expected by chance on the same families — a 4.7-fold enrichment. The
families come from GTEx's own naming (the thirteen `Brain_*` regions, three
arteries, three oesophageal sites, and so on), so the grouping is not
invented here.

## Reproducing it

```
python -m uv run python scripts/fetch_expression_matrix.py --verify
python -m uv run python scripts/run_omics_benchmark.py --verify
```

The benchmark is deterministic — digest-checked input, seeded splits, no
uncontrolled randomness — so `--verify` re-runs every fit and refuses any
disagreement with `data/omics/benchmark.json`. A benchmark whose result
lives only in a README is a sentence; one that is recomputed and compared
is a test.

## What the tests actually check

The numerics are tested on synthetic data first, deliberately: a model
evaluated only on real data can look right while being wrong, because
nobody knows the true answer. Given a matrix built from a known rank-3
interaction, the fit either recovers it or does not.

* The low-rank fit recovers a known rank-3 interaction, beating the
  additive baseline by more than threefold.
* The additive baseline is essentially exact on purely additive data and
  cannot explain an interaction — both halves of what makes it the right
  baseline.
* **The fit never reads a held-out entry.** Corrupting every held-out value
  to 1e6 leaves the fit bit-for-bit identical.
* The objective descends monotonically, with and without the graph.
* At convergence the factors satisfy the exact normal equations of the
  stated objective, with neighbour sums recomputed from scratch — the fit
  keeps a running sum for speed, and this is what proves the running sum
  solves the intended problem rather than a drifted one.
* A graph weight of zero reproduces the unfused model exactly, so the
  comparison between them measures the graph and not an implementation
  difference.
