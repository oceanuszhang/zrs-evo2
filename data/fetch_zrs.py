"""Fetch ZRS orthologs from NCBI and save one FASTA per species.

Strategy:
  1. Fetch the mouse ZRS (mm10 = GRCm38 chr5:29,314,718-29,316,469) as the query.
  2. For each species, look up LMBR1 in NCBI Gene (current RefSeq annotation) and
     fetch the gene locus plus flanking sequence from nuccore.
  3. blastn the query against the locus, chain the HSPs, and project the
     amniote-conserved core (CORE_Q) onto the species' sequence. Non-python snakes
     are searched with the python core, which they align to far better than mouse.
  4. Write the core, oriented like the mouse ZRS, to data/sequences/<key>.fasta
     (plus <key>_ext.fasta with EXT_FLANK bp of context each side) and record
     coordinates, identity and coverage in data/sequences/manifest.tsv.

Requires blastn (BLAST+) on PATH.

Usage:
  NCBI_EMAIL=you@example.org python data/fetch_zrs.py
"""

import csv
import os
import subprocess
import tempfile
import time
from pathlib import Path

from Bio import Entrez, SeqIO
from Bio.Seq import Seq

HERE = Path(__file__).resolve().parent
SEQ_DIR = HERE / "sequences"
RAW_DIR = HERE / "raw"  # cache of fetched loci (gitignored)

Entrez.email = os.environ.get("NCBI_EMAIL")
Entrez.tool = "zrs-evo2"

# mm10/GRCm38 chr5 is NC_000071.6; coordinates are 1-based inclusive.
MOUSE_ZRS = {"accession": "NC_000071.6", "start": 29_314_718, "end": 29_316_469}

# Ordered most- to least-limbed. Assemblies are the current NCBI RefSeq reference
# assemblies (the older accessions in the original brief are suppressed/superseded).
# kvon2016 summarises what Kvon et al. 2016 (Cell 167:633) actually reported for
# that species, or its closest tested relative.
SPECIES = [
    dict(key="mus_musculus", species="Mus musculus", common_name="house mouse",
         limb_status="full limbs (query / positive control)", taxid=10090,
         assembly="GRCm38 (mm10)", kvon2016="functional (reference)"),
    dict(key="alligator_mississippiensis", species="Alligator mississippiensis",
         common_name="American alligator", limb_status="full limbs (outgroup)",
         taxid=8496, assembly="GCF_030867095.1",
         kvon2016="not tested (chicken ZRS functional)"),
    dict(key="anolis_carolinensis", species="Anolis carolinensis",
         common_name="green anole", limb_status="full limbs", taxid=28377,
         assembly="GCF_035594765.1", kvon2016="functional (lacZ like mouse)"),
    dict(key="python_bivittatus", species="Python bivittatus",
         common_name="Burmese python", limb_status="vestigial hindlimbs",
         taxid=176946, assembly="GCF_059951505.1",
         kvon2016="lost ZPA activity; knock-in gives severely truncated limbs"),
    dict(key="thamnophis_sirtalis", species="Thamnophis sirtalis",
         common_name="common garter snake", limb_status="limbless (colubrid)",
         taxid=35019, assembly="GCF_051295495.1", kvon2016="not tested", query="python_bivittatus"),
    dict(key="pantherophis_guttatus", species="Pantherophis guttatus",
         common_name="corn snake", limb_status="limbless (colubrid)", taxid=94885,
         assembly="GCF_059756535.1",
         kvon2016="not tested (no ZRS found in 2015 assembly)", query="python_bivittatus"),
    dict(key="notechis_scutatus", species="Notechis scutatus",
         common_name="mainland tiger snake", limb_status="limbless (elapid)",
         taxid=8663, assembly="GCF_049901735.1",
         kvon2016="not tested (king cobra ZRS: no activity, knock-in = null)",
         query="python_bivittatus"),
]

FLANK = 50_000      # bp added each side of LMBR1 in case the annotation is truncated
EXT_FLANK = 500     # extra genomic context written to <key>_ext.fasta for sensitivity checks
EVALUE = 1e-5
CHAIN_GAP = 3_000   # HSPs further than this from the best HSP are not chained
MIN_CORE_COV = 0.25  # below this the "hit" is a fragment, not an ortholog

# The amniote-conserved ZRS core, in 1-based coordinates of the 1752-bp mouse ZRS.
# Outside this interval the mm10 element is mammal-specific (no BLAST hits in
# alligator or anole), so species are compared over the homologous core only.
CORE_Q = (170, 960)


def entrez(fn, retries=4, **kw):
    for attempt in range(retries):
        try:
            handle = fn(**kw)
            try:
                return handle.read() if fn is Entrez.efetch else Entrez.read(handle)
            finally:
                handle.close()
        except Exception as e:  # NCBI is flaky; back off and retry
            if attempt == retries - 1:
                raise
            print(f"    NCBI error ({e}); retrying")
            time.sleep(2 ** attempt)


def fetch_region(accession, start, end):
    """Return the 1-based inclusive region of a nuccore record, cached on disk."""
    cache = RAW_DIR / f"{accession}_{start}_{end}.fasta"
    if not cache.exists():
        RAW_DIR.mkdir(exist_ok=True)
        text = entrez(Entrez.efetch, db="nuccore", id=accession, rettype="fasta",
                      retmode="text", seq_start=start, seq_stop=end)
        cache.write_text(text if isinstance(text, str) else text.decode())
    return str(SeqIO.read(cache, "fasta").seq).upper()


def lmbr1_locus(taxid):
    ids = entrez(Entrez.esearch, db="gene",
                 term=f"LMBR1[sym] AND txid{taxid}[orgn] AND alive[prop]")["IdList"]
    if not ids:
        raise LookupError(f"no LMBR1 gene record for txid{taxid}")
    doc = entrez(Entrez.esummary, db="gene", id=ids[0])
    info = doc["DocumentSummarySet"]["DocumentSummary"][0]["GenomicInfo"][0]
    lo, hi = sorted((int(info["ChrStart"]), int(info["ChrStop"])))  # 0-based
    return ids[0], info["ChrAccVer"], lo + 1, hi + 1


def blast_hsps(query, subject):
    """blastn query vs subject (both plain strings); HSPs sorted by bitscore."""
    with tempfile.TemporaryDirectory() as tmp:
        qf, sf = Path(tmp, "q.fa"), Path(tmp, "s.fa")
        qf.write_text(f">q\n{query}\n")
        sf.write_text(f">s\n{subject}\n")
        out = subprocess.run(
            ["blastn", "-task", "blastn", "-query", qf, "-subject", sf, "-evalue", str(EVALUE),
             "-outfmt", "6 qstart qend sstart send pident length evalue bitscore"],
            check=True, capture_output=True, text=True).stdout
    hsps = []
    for line in out.splitlines():
        qs, qe, ss, se, pid, length, ev, bits = line.split("\t")
        hsps.append(dict(qs=int(qs), qe=int(qe), ss=int(ss), se=int(se), pident=float(pid),
                         length=int(length), evalue=float(ev), bits=float(bits),
                         strand="+" if int(se) >= int(ss) else "-"))
    return sorted(hsps, key=lambda h: -h["bits"])


def locate(query, q_lo, q_hi, subject):
    """Map query interval [q_lo, q_hi] onto subject by chaining BLAST HSPs.

    HSPs on the best HSP's strand and within CHAIN_GAP of it are chained; the
    interval ends are projected from the outermost HSPs (linear offset, so small
    indels in unaligned ends shift the boundary by a few bp). Returns None if
    there is no significant hit.
    """
    hsps = blast_hsps(query, subject)
    if not hsps:
        return None
    top = hsps[0]
    sgn = 1 if top["strand"] == "+" else -1
    lo, hi = sorted((top["ss"], top["se"]))
    chain = [h for h in hsps if h["strand"] == top["strand"]
             and min(h["ss"], h["se"]) > lo - CHAIN_GAP and max(h["ss"], h["se"]) < hi + CHAIN_GAP]
    first = min(chain, key=lambda h: h["qs"])
    last = max(chain, key=lambda h: h["qe"])
    s_a = first["ss"] + sgn * (q_lo - first["qs"])
    s_b = last["se"] + sgn * (q_hi - last["qe"])
    s_lo, s_hi = sorted((s_a, s_b))  # 1-based inclusive, in subject coordinates
    covered = sum(min(h["qe"], q_hi) - max(h["qs"], q_lo) + 1 for h in chain
                  if h["qe"] >= q_lo and h["qs"] <= q_hi)
    ident = sum(h["pident"] * h["length"] for h in chain) / sum(h["length"] for h in chain)
    return dict(strand=top["strand"], s_lo=s_lo, s_hi=s_hi, n_hsps=len(chain),
                core_cov=min(1.0, covered / (q_hi - q_lo + 1)), identity=ident / 100,
                best_evalue=top["evalue"])


def write_fasta(path, header, seq):
    path.write_text(f">{header}\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")


def main():
    SEQ_DIR.mkdir(exist_ok=True)
    mouse = fetch_region(**MOUSE_ZRS)
    print(f"mouse ZRS: {len(mouse)} bp; core = positions {CORE_Q[0]}-{CORE_Q[1]}")
    cores = {}  # key -> core sequence, used as query for later species

    rows = []
    for order, sp in enumerate(SPECIES):
        print(f"[{sp['key']}]")
        row = dict(order=order, key=sp["key"], species=sp["species"],
                   common_name=sp["common_name"], limb_status=sp["limb_status"],
                   kvon2016=sp["kvon2016"], assembly=sp["assembly"],
                   query=sp.get("query", "mus_musculus"), status="ok")
        if sp["key"] == "mus_musculus":
            acc, strand, gene_id = MOUSE_ZRS["accession"], "+", ""
            start = MOUSE_ZRS["start"] + CORE_Q[0] - 1
            end = MOUSE_ZRS["start"] + CORE_Q[1] - 1
            locus_start = start - EXT_FLANK
            locus = fetch_region(acc, locus_start, end + EXT_FLANK)
            hit = dict(identity=1.0, core_cov=1.0, n_hsps=1, best_evalue=0.0)
        else:
            gene_id, acc, g_start, g_end = lmbr1_locus(sp["taxid"])
            locus_start = max(1, g_start - FLANK)
            locus = fetch_region(acc, locus_start, g_end + FLANK)
            print(f"    LMBR1 gene {gene_id} on {acc}:{g_start}-{g_end}; {len(locus):,} bp searched")
            if row["query"] == "mus_musculus":
                hit = locate(mouse, *CORE_Q, locus)
            else:
                q = cores[row["query"]]
                hit = locate(q, 1, len(q), locus)
            if hit is None or hit["core_cov"] < MIN_CORE_COV:
                cov = 0.0 if hit is None else hit["core_cov"]
                print(f"    no ZRS core (best chain covers {cov:.1%} of query); no FASTA written")
                rows.append({**row, "status": "not_found", "lmbr1_gene_id": gene_id,
                             "accession": acc, "core_cov": round(cov, 4)})
                continue
            strand = hit["strand"]
            start, end = locus_start + hit["s_lo"] - 1, locus_start + hit["s_hi"] - 1

        i, j = start - locus_start, end - locus_start + 1  # 0-based slice of locus
        core, ext = locus[i:j], locus[max(0, i - EXT_FLANK):j + EXT_FLANK]
        if strand == "-":  # orient like the mouse ZRS
            core, ext = (str(Seq(x).reverse_complement()) for x in (core, ext))
        cores[sp["key"]] = core
        print(f"    core {acc}:{start}-{end}({strand}) len={len(core)} hsps={hit['n_hsps']} "
              f"id={hit['identity']:.1%} core_cov={hit['core_cov']:.1%} best_e={hit['best_evalue']:.1e}")
        header = f"{sp['key']} {sp['species']} {acc}:{start}-{end}({strand})"
        write_fasta(SEQ_DIR / f"{sp['key']}.fasta", header, core)
        write_fasta(SEQ_DIR / f"{sp['key']}_ext.fasta", f"{header} +/-{EXT_FLANK}bp", ext)
        rows.append({**row, "lmbr1_gene_id": gene_id, "accession": acc, "start": start, "end": end,
                     "strand": strand, "length": len(core), "identity": round(hit["identity"], 4),
                     "core_cov": round(hit["core_cov"], 4), "n_hsps": hit["n_hsps"],
                     "best_evalue": hit["best_evalue"]})

    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(SEQ_DIR / "manifest.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {sum(r['status'] == 'ok' for r in rows)} sequences + manifest to {SEQ_DIR}")


if __name__ == "__main__":
    main()
