"""Sequence operations for the in-context pilot (v2): shuffles, edits, windows.

Everything here is deterministic given a seed so the construct library is
reproducible without re-running inference.

  python -c "from analysis.seqops import *; print(len(dinuc_shuffle('ACGTACGTACG')))
"""

import random
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
LOCUS_DIR = ROOT / "data" / "loci"
SEQ_DIR = ROOT / "data" / "sequences"
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


# ---------------------------------------------------------------- basic I/O
def read_fasta(path):
    lines = Path(path).read_text().splitlines()
    return "".join(l.strip() for l in lines if not l.startswith(">")).upper()


def rc(s):
    return s.translate(COMP)[::-1]


def gc(s):
    s = s.replace("N", "")
    return (s.count("G") + s.count("C")) / max(1, len(s))


def loci():
    """key -> dict(locus=sequence, core_start, core_len, ...) from data/loci/loci.json."""
    import json
    meta = json.loads((LOCUS_DIR / "loci.json").read_text())
    for k, m in meta.items():
        m["locus"] = read_fasta(LOCUS_DIR / f"{k}.fasta")
        m["core"] = m["locus"][m["core_start"]:m["core_start"] + m["core_len"]]
    return meta


# ---------------------------------------------------------------- shuffling
def dinuc_shuffle(seq, rng, tries=20):
    """Altschul-Erikson dinucleotide-preserving shuffle (Eulerian path).

    Mononucleotide composition is preserved exactly and dinucleotide
    frequencies are preserved exactly (same edge multiset), so a gLM cannot
    exploit composition to tell the shuffle from the real sequence.
    """
    seq = seq.upper()
    for _ in range(tries):
        edges = defaultdict(list)
        for a, b in zip(seq, seq[1:]):
            edges[a].append(b)
        for k, v in edges.items():          # keep the last edge out of each node
            head, last = v[:-1], v[-1:]     # so an Eulerian walk still exists
            rng.shuffle(head)
            edges[k] = head + last
        out, cur = [seq[0]], seq[0]
        while edges[cur]:
            cur = edges[cur].pop(0)
            out.append(cur)
        if len(out) == len(seq):
            return "".join(out)
    raise RuntimeError("dinuc_shuffle failed to find an Eulerian path")


def markov_shuffle(seq, rng, order=1):
    """Resample from an order-`order` Markov chain fit to seq (approx. shuffle)."""
    trans = defaultdict(list)
    for i in range(len(seq) - order):
        trans[seq[i:i + order]].append(seq[i + order])
    out = seq[:order]
    for _ in range(len(seq) - order):
        ctx = out[-order:]
        choices = trans.get(ctx)
        out += rng.choice(choices) if choices else rng.choice("ACGT")
    return out


def dinuc_shuffle_seq(seq, seed=0):
    return dinuc_shuffle(seq, random.Random(seed))


# ---------------------------------------------------------------- edits
def block_mutants(seq, block=15, seed=1):
    """Non-overlapping blocks replaced by a dinucleotide shuffle of the whole
    element (so the mutated block keeps element-like composition).

    Returns list of (label, mutant_seq, (start, end)) in core coordinates.
    """
    rng = random.Random(seed)
    pool = dinuc_shuffle(seq, rng)
    out = []
    for s in range(0, len(seq) - block + 1, block):
        mut = seq[:s] + pool[s:s + block] + seq[s + block:]
        out.append((f"blk{s:04d}", mut, (s, s + block)))
    return out


def insert(seq, at, piece):
    return seq[:at] + piece + seq[at:]


def delete(seq, a, b):
    return seq[:a] + seq[b:]


# ---------------------------------------------------------------- windows
def locus_windows(locus, core_start, core_len, n=200, step=None, exclude=None,
                  min_ctx=20_000, allow_n=False):
    """Candidate control windows across a locus, excluding the element itself.

    Windows must sit at least `min_ctx` bases into the locus so every one of them
    is scored with that much real genomic left-context, exactly like the core is.
    """
    L = len(locus)
    step = step or max(1, core_len // 2)
    excl = exclude or [(core_start - core_len, core_start + 2 * core_len)]
    wins = []
    for s in range(min_ctx, L - core_len - min_ctx, step):
        if any(s < b and s + core_len > a for a, b in excl):
            continue
        w = locus[s:s + core_len]
        if not allow_n and w.count("N") > 0:
            continue
        wins.append((s, w))
    return wins


def gc_matched(core, wins, n=60, tol=0.01, rng_seed=7):
    """Pick n windows whose GC is within tol of the core's, spread over the locus."""
    g = gc(core)
    ok = [w for w in wins if abs(gc(w[1]) - g) <= tol]
    if len(ok) < n:
        # widen until we have enough, keeping the closest GC values
        ok = sorted(wins, key=lambda w: abs(gc(w[1]) - g))[:n]
        return ok
    step = max(1, len(ok) // n)
    return ok[::step][:n]
