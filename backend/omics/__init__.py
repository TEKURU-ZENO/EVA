"""Multi-omics models and the benchmark they are judged on (WP-13).

WP-13 asks for six modality encoders and cross-modal fusion, and warns in
the same breath against training a foundation model on arbitrary data "just
to claim that EVA has its own biological LLM". It asks instead to "start
with reproducible benchmarkable models".

That warning decides the shape of this package. **One of the six modalities
has real data here**; the others are declared in
`backend.omics.encoders`, each with the reason. What is built is a
reproducible benchmark on the modality that does exist, fused with the
molecular-interaction graph WP-12 built -- two modalities, honestly, rather
than six in name.

Nothing here is deep. The estimators are alternating least squares over a
low-rank interaction, in numpy, because that is what can be checked: a
synthetic matrix with a known rank-3 interaction either gets recovered or
does not. A model that cannot be shown to recover a signal it was handed
cannot be trusted to have found one it was not.
"""
