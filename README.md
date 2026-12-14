# ZRS × Evo 2 — a negative methods result

Six squamate *ZRS*/*LMBR1* loci scored with [Evo 2](https://github.com/ArcInstitute/evo2)
7B, to test whether genomic-foundation-model per-base likelihood tracks the enhancer
degradation that Kvon et al. 2016 (*Cell* 167:633-642, PMID 27768887) demonstrated in vivo.

**It does not, and the reason is that the metric fails its own controls.** The hypothesis is
*untested*, not rejected. Nothing in this repo is evidence about limb evolution.

## Bottom line

Mean per-base log-likelihood of the ZRS core with 8 kb of left genomic context (uniform
A/C/G/T reference: −ln 4 = −1.386 nats/bp):

| Species | Limb status | Core (nats/bp) | Core − GC-matched windows of its own locus | Core percentile within its 240 kb locus |
|---|---|---|---|---|
| *Mus musculus* | full (reference) | −1.332 | **−0.357** | 5.6 |
| *Alligator mississippiensis* | full | −1.326 | −0.099 | 8.6 |
| *Anolis carolinensis* | full | −1.316 | −0.174 | 13.7 |
| *Python bivittatus* | vestigial | −1.323 | −0.203 | 13.5 |
| *Thamnophis sirtalis* | limbless | **−1.033** | −0.002 | 57.9 |
| *Notechis scutatus* | limbless | **−1.178** | −0.114 | 46.8 |

The predicted gradient (snake cores worse than limbed cores) does not appear; its inverse
roughly does — the two limbless species score best. That is not a biological finding either:
both snake "signals" trace to sequence that is not orthologous (below).

### The metric fails three controls

**Run A — construct validity.** The deeply conserved, experimentally validated mouse ZRS
scores **below** GC-matched random 1 kb windows drawn from its own locus by −0.357 nats/bp,
and the same ordering holds in 6/6 species at 1 kb and at 8 kb of context and 5/6 at 0 bp.
A score that ranks a validated enhancer below its own neutral neighbourhood cannot rank
enhancers against each other. `results/controls_A_construct_validity.csv`

**Run B — in-silico saturation mutagenesis.** The 20 bp block carrying ETS1 (E1) — the site
whose loss is shared by all snakes examined, and whose reintroduction restored python ZRS
activity in vivo — should be the model's most sensitive position. It is not: permuting it in
place standardises to z = +0.99 (mouse), +0.76 (*Anolis*), −0.00 (alligator), +0.65 (python)
against 11–12 position-matched control blocks, ranking 22/27, 22/28, 17/28 and 21/28
respectively. An arbitrary 20 bp of this element is worth as much to the model as its ETS
site. `results/controls_B_ism_sensitivity.csv`

**Run C — ancestralization against matched nulls.** Inserting the ancestral *Anolis* 17-mer
into the python gap gains +0.0126 nats/bp; inserting a **dinucleotide-shuffled** copy of the
same block (identical composition, no biological information) gains +0.0119, and its reverse
complement +0.0153. Deleting the block where it is still present gives z = −2.27 (mouse),
−0.72 (*Anolis*), −0.52 (alligator) against position-matched deletions. The true ancestral
piece is indistinguishable from its own scrambled controls. `results/controls_C_resurrection.csv`

Two further checks say the same thing from different directions. Within the locus the core is
ordinary sequence — 5.6th to 13.7th percentile of its own 200 bp windows (Fig. 5). And the
snake-vs-limbed spread tracks k-mer repetitiveness: across all six species the core score
correlates with the repeat-5 fraction at r = +0.98, but within the four non-limbless species
that falls to r = −0.06, so the ordering is a between-group effect (Fig. 4). GC behaves
differently — its negative association holds within those four (r = −0.51 all six, −0.76
within) — which leaves generic base composition, not anything limb-specific, as what survives.
With n = 4 those within-group values are suggestive at best; the point is that limb state,
repeat content and composition are collinear in a six-species design.

### Why the two snake outliers are artifacts, not signal

*Thamnophis* is the most striking "high score" in the table and the least trustworthy
interval (`analysis/thamnophis_artifact_check.py` → `results/thamnophis_artifact.txt`):

- its retrieved core is **1,222 bp** against 791–818 bp in every other species;
- only **65%** of it aligns to the python core, and **79% of its likelihood excess sits in
  the 427 non-orthologous bases** (−0.655 nats/bp there vs −1.283 on orthologous bases);
- masking the `GGGGAGGGATTATTTT` tandem repeat accounts for only **6%** of the excess, so
  "repetitive" does not explain it either;
- its E1 site placement fails the audit (gap run 7/17 columns, flank anchor 286 bp from the
  alignment's gap, on the other copy of the duplication), so it is excluded from Run C.

*Notechis* shows the same defect in milder form: 21% of its interval is non-orthologous and
carries 54% of its excess, and there is no contiguous gap in which to place the E1 site at
all. Repetitive is not the same as functional, and non-orthologous is not the same as either.

## Figures

`results/figures/`, drawn by `analysis/plot_controls.py` from nothing but the CSVs above.
Legends are in `manuscript/limb_loss_manuscript_revised.txt` (FIGURE LEGENDS block).

| File | Content |
|---|---|
| `fig1_construct_validity.png` | core vs its 20 GC-matched locus windows per species; same gap at 0 / 1 kb / 8 kb context |
| `fig2_ism_e1.png` | E1 block effect as z against its own control blocks, and raw with rank |
| `fig3_resurrection.png` | ancestral insertion and deletions vs shuffled, reverse-complement and position-matched nulls |
| `fig4_complexity_confound.png` | core score vs repeat-5 fraction and vs GC, six species |
| `fig5_locus_landscape.png` | ±42 kb per-species likelihood tracks with the core marked |

Layout is machine-checked rather than eyeballed:

```bash
.venv/bin/python analysis/qa_figures.py   # exit 0 = no text collisions
```

`qa_figures.py` re-renders every figure with `savefig` disabled, takes the display bbox of
each drawn string from the Agg renderer after the final `tight_layout`, and fails if any two
overlap by more than 2 px or if a subtitle intrudes into a panel. Current state: 163 text
objects, **0 overlaps**; disabling the header reservation recovers 15 overlaps and disabling
the edge-tick trim recovers 4, so the gate is verified to be able to see what it guards.
Fig. 4 encodes species in the marker and limb state in the colour instead of labelling
points: six cores spanning 0.02 nats/bp cannot be labelled in place without collisions.

## Reproducing

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt
brew install blast                       # blastn must be on PATH

# 1. loci: mouse ZRS aligned into each current assembly, core placed, core ±120 kb pulled
NCBI_EMAIL=you@example.org .venv/bin/python data/build_loci.py    # -> data/loci/
NCBI_EMAIL=you@example.org .venv/bin/python data/map_e1.py       # -> data/e1_site.json

# 2. scoring on Modal (A100-40GB; the modal CLI is not in requirements.txt, use your install)
modal run modal_ctx.py::download_weights              # once: 13.8 GB into a Volume, CPU
modal run modal_ctx.py::ctxcurve --cxs 0,1000,8192 --nwin 20 --nshuf 4 --out ctxcurve2.json
modal run modal_ctx.py::ism     --block 20 --left 8192 --n-null 12 --flank 40
modal run modal_ctx.py::edits   --left 8192 --n-null 12 --flank 60
modal run modal_ctx.py::locus                         # -> results/ctx/locus_*.npz

# 3. analysis (local, deterministic)
.venv/bin/python analysis/contextual_stats.py          # -> results/controls.md + 3 CSVs
.venv/bin/python analysis/landscape_stats.py           # -> results/locus_landscape.csv
.venv/bin/python analysis/thamnophis_artifact_check.py # stdout -> results/thamnophis_artifact.txt
.venv/bin/python analysis/plot_controls.py             # -> results/figures/
.venv/bin/python analysis/qa_figures.py                # layout gate
```

`results/ctx/` — the raw per-base arrays and the Run A/B/C JSONs — is committed, so step 3
reproduces every number in this README and the manuscript without a GPU. Re-running step 3
against the committed JSONs regenerated all five derived files byte-for-byte (md5-checked).

Compute actually spent on the reported runs: 18.7 M tokens over 33 scored passes, ≈24 min of
A100 wall time (~13k tok/s), plus roughly 2 min of cold start per Modal app. A minimal smoke
pass (16 kb context, 6 windows) costs 38k tokens in 57 s.

## How orthologs are located

No whole-genome alignment is used. For each species the LMBR1 locus is pulled from the
**current** NCBI reference assembly (several accessions used by Kvon et al. are now
suppressed), the mouse ZRS is aligned to it with `blastn`, HSPs are chained, and the
amniote-conserved core of the mouse element is projected onto the species' coordinates.
Snakes other than python align poorly to mouse, so they are searched with the recovered
python core instead — which is why identity values for *Thamnophis*, *Pantherophis* and
*Notechis* are relative to python and are not comparable to the alligator and *Anolis*
rows. Hits whose best chain covered <25% of the query were recorded as `not_found` rather
than written out.

| Species | Limb status | Assembly | Core | Identity | Query cov |
|---|---|---|---|---|---|
| *Mus musculus* | full (reference) | GRCm38 · NC_000071.6 | 791 bp | — | — |
| *Alligator mississippiensis* | full (outgroup) | GCF_030867095.1 · NC_081828.1 | 818 bp | 81.3% | 98% |
| *Anolis carolinensis* | full | GCF_035594765.1 · NC_085846.1 | 817 bp | 76.4% | 93% |
| *Python bivittatus* | vestigial hindlimbs | GCF_059951505.1 · NW_028277088.1 | 815 bp | 79.4% | 59% |
| *Thamnophis sirtalis* | limbless (colubrid) | GCF_051295495.1 · NW_028261384.1 | **1222 bp** | 83.0% | 96% |
| *Notechis scutatus* | limbless (elapid) | GCF_049901735.1 · NC_142025.1 | 924 bp | 84.4% | 48% |
| *Pantherophis guttatus* | limbless (colubrid) | GCF_059756535.1 | **not found** | — | 6% |

Full 1-based coordinates for each core and each 240 kb locus are in
`data/loci/loci.json`; `data/sequences/manifest.tsv` records strand, identity, coverage and
the Kvon et al. in vivo result per species.

Two retrieval findings stand on their own:

- The **17-bp deletion** of E1 that Kvon et al. report as shared by all snakes examined is
  recovered independently here: aligning the *Anolis* core to the python core leaves a
  single 17-bp gap, `CAAGGAAGTTACCTCAG`.
- No ZRS core passes threshold in the current **corn snake** chromosome-level assembly, as
  in the 2015 assembly Kvon et al. worked with. Whether that is real sequence loss or an
  alignment limit is unresolved; it is reported, not interpreted.

*Notechis scutatus* stands in for the elapid position; the *Naja naja* assembly is GCA-only
with no RefSeq LMBR1 annotation.

## Reading this repo honestly

The three controls are the point of the exercise, not an appendix to it. Before quoting any
number here, note which of them it survives:

- Mean per-base log-likelihood is **not** an enhancer-integrity readout at this scale — Run A
  removes that interpretation for all six species.
- Cross-species comparisons on this locus are **confounded by composition and repeat
  content** — Fig. 4 shows the snake/limbed separation follows 5-mer repetitiveness, and
  divergence time alone would produce a monotonic gradient across this species set.
- Snake intervals other than python are **not established orthologs** — both the alignment
  audit above and the E1 placement audit in `data/e1_site.json` say so.

A design that could actually test the hypothesis needs non-limb conserved noncoding elements
from the same loci as within-species nulls, a composition- and strand-matched calibration set
of validated enhancers with known activity differences, and orthology established by
alignment rather than by coordinate proximity. This pilot is what happens without them: the
metric reports on itself.

## Model

`arcinstitute/evo2_7b` — public, not gated, 13.8 GB checkpoint. The 7B model runs in bf16 and
does **not** require Transformer Engine or FP8, so A100-40GB is sufficient; only the
1B/20B/40B checkpoints need Hopper. Scoring is bidirectional: every sequence is passed
forward and on the reverse complement and the per-base log-probs are averaged
(`modal_ctx.py`). The one-time weight download runs on CPU.

## Layout

```
data/build_loci.py                   NCBI retrieval of 240 kb loci + core placement
data/map_e1.py                       E1/ETS1 site coordinates + placement confidence audit
data/fetch_zrs.py                    first-pass core-only retrieval (superseded)
data/loci/                           per-species 240 kb FASTAs + loci.json (coords, GC)
data/sequences/                      first-pass cores + ±500 bp flanks + manifest.tsv
modal_ctx.py                         Evo 2 7B on Modal: ctxcurve / ism / edits / locus
modal_app.py, score.py               first-pass scoring of bare cores (provenance)
analysis/contextual_stats.py         -> results/controls.md + controls_{A,B,C}_*.csv
analysis/landscape_stats.py          -> results/locus_landscape.csv
analysis/seqops.py                   shuffles, block tiling, edit constructors
analysis/thamnophis_artifact_check.pyorthology split of the snake intervals
analysis/plot_controls.py            -> results/figures/fig1..fig5
analysis/qa_figures.py               layout gate on the Agg renderer
analysis/plot_scores.py              first-pass figure
results/                             CSV/JSON/NPZ outputs, run logs, figures
manuscript/                          course manuscript (methods, controls, legends)
```
