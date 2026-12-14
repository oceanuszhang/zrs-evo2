# Contextual-likelihood controls — Evo 2 7B on Modal

All quantities are nats/base unless noted. Positive Δ = mutation raises likelihood (element looks *less* surprising); negative Δ = mutation lowers it.

## A. Construct validity: is the validated core *more* predictable than its neighborhood?

| species | limb state | context | core | GC-matched windows | Δ(core−win) | dinuc shuffle | Δ(core−shuf) |
|---|---|--:|--:|--:|--:|--:|--:|
| alligator_mississippiensis | limbed | 0 bp | -1.3265 | -1.2649 | -0.0615 | -1.3408 | +0.0143 |
| anolis_carolinensis | limbed | 0 bp | -1.3216 | -1.2027 | -0.1189 | -1.3329 | +0.0113 |
| mus_musculus | limbed | 0 bp | -1.3316 | -1.0158 | -0.3158 | -1.3416 | +0.0100 |
| notechis_scutatus | limbless | 0 bp | -1.1944 | -1.1135 | -0.0808 | -1.3254 | +0.1310 |
| python_bivittatus | vestigial | 0 bp | -1.3287 | -1.1682 | -0.1605 | -1.3415 | +0.0128 |
| thamnophis_sirtalis | limbless | 0 bp | -1.0631 | -1.0757 | +0.0127 | -1.3355 | +0.2724 |
| alligator_mississippiensis | limbed | 1000 bp | -1.3252 | -1.2385 | -0.0866 | -1.3370 | +0.0118 |
| anolis_carolinensis | limbed | 1000 bp | -1.3178 | -1.1627 | -0.1551 | -1.3301 | +0.0123 |
| mus_musculus | limbed | 1000 bp | -1.3299 | -0.9778 | -0.3521 | -1.3382 | +0.0083 |
| notechis_scutatus | limbless | 1000 bp | -1.1793 | -1.0804 | -0.0989 | -1.3224 | +0.1431 |
| python_bivittatus | vestigial | 1000 bp | -1.3240 | -1.1362 | -0.1878 | -1.3387 | +0.0147 |
| thamnophis_sirtalis | limbless | 1000 bp | -1.0538 | -1.0359 | -0.0179 | -1.3346 | +0.2807 |
| alligator_mississippiensis | limbed | 8192 bp | -1.3261 | -1.2269 | -0.0993 | -1.3394 | +0.0133 |
| anolis_carolinensis | limbed | 8192 bp | -1.3160 | -1.1425 | -0.1735 | -1.3286 | +0.0126 |
| mus_musculus | limbed | 8192 bp | -1.3323 | -0.9753 | -0.3569 | -1.3395 | +0.0072 |
| notechis_scutatus | limbless | 8192 bp | -1.1776 | -1.0640 | -0.1136 | -1.3224 | +0.1448 |
| python_bivittatus | vestigial | 8192 bp | -1.3225 | -1.1198 | -0.2027 | -1.3411 | +0.0185 |
| thamnophis_sirtalis | limbless | 8192 bp | -1.0327 | -1.0305 | -0.0022 | -1.3370 | +0.3043 |

**Readout.** At 8192 bp of left context the validated core is scored *below* GC-matched windows drawn from its own 240 kb locus in 6/6 species (mean Δ = -0.158 nats/bp, range -0.357 to -0.002), while exceeding its own dinucleotide shuffle by only +0.013 nats/bp in the four species whose intervals are orthologous throughout. A likelihood metric that ranks random nearby DNA above a limb-bud-validated enhancer core is not measuring regulatory function. The one large core-vs-shuffle margin belongs to the two limbless snakes (+0.145 to +0.304): shuffling destroys their k-mer repetitiveness, which is what the model is actually responding to (Fig. 4).

## B. In-silico block mutagenesis: does sensitivity peak on the ETS1 (E1) site?

| species | E1 span | blocks | neutral-block Δ (mean ± SD) | E1-block Δ | z | rank (1 = most damaging) |
|---|---|--:|--:|--:|--:|---|
| mus_musculus | 574–589 | 27 | -0.0241 ± 0.0289 | +0.0021 | +0.99 | 22/27 |
| anolis_carolinensis | 593–610 | 28 | -0.0217 ± 0.0192 | -0.0092 | +0.76 | 22/28 |
| alligator_mississippiensis | 596–612 | 28 | -0.0133 ± 0.0204 | -0.0090 | -0.00 | 17/28 |
| python_bivittatus | 585–602 | 28 | -0.0130 ± 0.0244 | -0.0024 | +0.65 | 21/28 |

**Readout.** E1 is not a sensitivity peak: every |z| ≤ 0.99 against 20 bp blocks placed away from annotated sites, and the E1-containing block ranks 22/27, 22/28, 17/28, 21/28 (1 = most damaging) — less fragile than a typical block of the same element. In the element whose function is known, deleting the block that carries E1 barely moves the likelihood. Note the control on biology, not just on the metric: E1 is not individually essential in mouse either (Kvon et al. 2016), so a flat profile here is uninformative in both directions.

## C0. Where is E1 in each species? Site-placement audit (`data/map_e1.py`)

The resurrection construct is only meaningful if the homologous gap can be placed. Donor = anolis_carolinensis (E1 at core offset 593, `CAAGGAAGTTACCTCAG`). A confident placement needs a single contiguous run of recipient gaps across the block *and* an independent landing of the conserved 16 bp 5' flank on the same spot.

| species | mode | site (core offset) | gap run /17 | matched /17 | flank anchor | anchor mm /16 | used |
|---|---|--:|--:|--:|--:|--:|---|
| mus_musculus | delete | 574 | 2 | 15 | — | — | edit scored |
| alligator_mississippiensis | delete | 596 | 1 | 16 | — | — | edit scored |
| python_bivittatus | insert | 585 | 14 | 3 | 583 | 1 | edit scored |
| thamnophis_sirtalis | insert | 767 | 7 | 5 | 1058 | 6 | excluded — gap_run=7/17, anchor 1058 vs site 767 (6/16 mismatches, 5 clusters) |
| notechis_scutatus | insert | — | 0 | 0 | 814 | 6 | excluded — gap_run=0/17, anchor 814 vs site None (6/16 mismatches, 4 clusters) |

The python gap is unambiguous: 14 of the 17 donor columns are missing as one contiguous run, and the anchor lands 2 bp away. *Thamnophis* and *Notechis* fail the audit — the retrieved cores are inflated (1,222 bp and 924 bp against 791–818 bp in the other species) and *Thamnophis*' core contains a tandem duplication, so the aligner parks the block on the wrong copy ~290 bp from the conserved flank. Those two constructs were scored and are **excluded from the analysis**; the failure of the site to map at all is itself evidence that these particular retrievals are not the orthologous element.

## C. Snake-to-mouse resurrection, against composition- and position-matched nulls

| species | edit | piece | true Δ | z vs site nulls | shuffled piece Δ | z | revcomp Δ | z |
|---|---|---|--:|--:|--:|--:|--:|--:|
| mus_musculus | delete @574 | `CAAGGAAGTTACCTCAG` | -0.0131 | -2.27 |   —   |   —   |   —   |   —   |
| anolis_carolinensis | delete @593 | `CAAGGAAGTTACCTCAG` | -0.0186 | -0.72 |   —   |   —   |   —   |   —   |
| alligator_mississippiensis | delete @596 | `CAAGGAAGTTACCTCAG` | -0.0075 | -0.52 |   —   |   —   |   —   |   —   |
| python_bivittatus | insert @585 | `CAAGGAAGTTACCTCAG` | +0.0126 | +1.89 | +0.0119 | +1.80 | +0.0153 | +2.24 |

**Readout.** The anole E1 17-mer fills a gap that is 14 of the 17 donor alignment columns missing in python (vs 15 of 17 present in mouse, 16 of 17 in alligator). Inserting it raises the local likelihood of the python element by +0.0126 nats/bp (z=+1.89 vs 12 position-matched insertions of the same 17-mer) — but a *dinucleotide-shuffled* copy with identical composition at the same site gives +0.0119 (z=+1.80) and the reverse complement gives +0.0153 (z=+2.24). The true piece sits -0.35 null SD behind its own controls: the apparent resurrection prices out as 17 bp of the right base composition, not as restored regulatory information.


**Excluded.** *thamnophis* (insert @767) — see the audit above; their site coordinates are not defensible, so their constructs are reported in `results/ctx/edits2.json` but not interpreted.


Deleting the site from elements where it is intact moves likelihood by -0.0131 (mus, z=-2.27), -0.0186 (anolis, z=-0.72), -0.0075 (alligator, z=-0.52). Only mouse separates from its own deletion nulls, anolis and alligator do not, so the one nominal signal does not replicate across the three species that carry the site.
