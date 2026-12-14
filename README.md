# zrs-evo2

Scoring ZRS (ZPA Regulatory Sequence) orthologs with [Evo 2](https://github.com/ArcInstitute/evo2)
across a squamate limb-loss gradient, to test whether genomic-foundation-model
log-likelihood tracks the enhancer degradation reported by Kvon et al. 2016
(*Cell* 167:633-642).

## Status

Complete and run. **The result is negative: the metric fails its control.**

| Species | Limb status | Mean log-likelihood | Core − own flanks |
|---|---|---|---|
| *Mus musculus* | full (reference) | −1.332 | **−0.015** |
| *Alligator mississippiensis* | full | −1.326 | −0.015 |
| *Anolis carolinensis* | full | −1.322 | −0.008 |
| *Python bivittatus* | vestigial | −1.328 | −0.028 |
| *Thamnophis sirtalis* | limbless | **−1.063** | −0.072 |
| *Notechis scutatus* | limbless | **−1.194** | +0.073 |

Uniform A/C/G/T baseline = −ln(4) = **−1.386**.

The predicted gradient does not appear; its inverse roughly does. More
importantly, the deeply conserved **mouse ZRS scores worse than its own
neutral flanking DNA** — so mean log-likelihood does not distinguish a
functional enhancer from neutral sequence at the same locus, independent of
anything about snakes. The elevated *Thamnophis* score traces to a tandem
repeat (`GGGGAGGGATTATTTT` ×2) that an autoregressive model predicts almost
perfectly: repetitive is not the same as functional.

Treat this repo as a **negative methods result**, not as evidence about limb
evolution. See the manuscript's Section 5 for what a valid design would require.

## Pipeline

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt
brew install blast                       # blastn must be on PATH

NCBI_EMAIL=you@example.org .venv/bin/python data/fetch_zrs.py

modal run modal_app.py::download_weights # once: ~14 GB into a Modal Volume, CPU only
modal run modal_app.py                   # A100-40GB -> results/evo2_raw_scores.json
python score.py                          # -> results/zrs_scores.csv + results/per_token/
python analysis/plot_scores.py           # -> results/zrs_figure.png
```

`modal_app.py` uses your existing Modal CLI install; it is not in requirements.txt.

## How orthologs are located

No whole-genome alignment is used. For each species the LMBR1 locus is pulled
from the **current** NCBI reference assembly (several accessions in the original
plan are suppressed), the mouse ZRS is aligned to it with `blastn`, HSPs are
chained, and the amniote-conserved core of the mouse element is projected onto
the species' coordinates. Snakes other than python align poorly to mouse, so they
are searched with the recovered python core instead. Hits covering <25% of the
query are reported as `not_found` rather than written out.

Each species yields `<key>.fasta` (the core) and `<key>_ext.fasta` (core ±500 bp),
the latter as flanking-sequence control. `data/sequences/manifest.tsv` records
coordinates, strand, identity, coverage and the Kvon et al. result per species.

## Retrieval results

| Species | Limb status | Assembly | Core | Identity | Query cov |
|---|---|---|---|---|---|
| *Mus musculus* | full (reference) | GRCm38 | 791 bp | — | — |
| *Alligator mississippiensis* | full (outgroup) | GCF_030867095.1 | 818 bp | 81.3% | 98% |
| *Anolis carolinensis* | full | GCF_035594765.1 | 817 bp | 76.4% | 93% |
| *Python bivittatus* | vestigial hindlimbs | GCF_059951505.1 | 815 bp | 79.4% | 59% |
| *Thamnophis sirtalis* | limbless (colubrid) | GCF_051295495.1 | 1222 bp | 83.0% | 96% |
| *Notechis scutatus* | limbless (elapid) | GCF_049901735.1 | 924 bp | 84.4% | 48% |
| *Pantherophis guttatus* | limbless (colubrid) | GCF_059756535.1 | **not found** | — | 6% |

Identity for the three snakes below python is to the *python* core, not to mouse,
so those values are not comparable to the rows above.

Two checks on the retrieval:

- The **17-bp deletion** removing the ETS1 (E1) motif that Kvon et al. report as
  shared by all snakes is recovered independently here: aligning the *Anolis* core
  to the python core leaves a single 17-bp gap (`CAAGGAAGTTACCTCAG`) in python.
- No ZRS core passes threshold in the current **corn snake** assembly, which is
  chromosome-level. Kvon et al. likewise found none in the 2015 assembly. Whether
  this is real sequence loss or an alignment limit is unresolved; it is reported,
  not interpreted.

*Notechis scutatus* (tiger snake) stands in for the elapid position; the
*Naja naja* assembly is GCA-only with no RefSeq LMBR1 annotation.

## Interpreting the scores — read before trusting a gradient

Mean log-likelihood is a proxy for regulatory integrity, and the obvious confound
is that snake genomes differ from mouse and lizard genomes in base composition,
repeat content and distance from Evo 2's training distribution. **Divergence time
alone would produce a monotonic gradient across this species set.** A difference
between snake and lizard ZRS scores is only evidence of enhancer-specific decay
when it is larger than the same species' background — hence the `_ext` flanking
sequences, and hence the need for a non-limb conserved-noncoding-element control
set before any claim is made.

## Model and cost

`arcinstitute/evo2_7b` — public, not gated, 13.8 GB checkpoint. The 7B models run
in bf16 and do **not** require Transformer Engine or FP8, so A100-40GB is fine;
only the 1B/20B/40B checkpoints need Hopper.

At $2.1888/hr for A100-40GB, a scoring run of 12 short sequences is dominated by
cold start (image pull + ~14 GB checkpoint load from the Volume), so expect a few
minutes of GPU time — well under $1 per run. The one-time weight download runs on
CPU to avoid paying GPU rates for it.

## Layout

```
data/fetch_zrs.py        retrieval (NCBI + blastn)
data/sequences/          per-species FASTAs + manifest.tsv
modal_app.py             Evo 2 on Modal; both-strand per-token log-likelihoods
score.py                 raw JSON -> results/zrs_scores.csv + per-token CSVs
analysis/plot_scores.py  results/zrs_figure.png
manuscript/              course manuscript, revised against the primary sources
```
