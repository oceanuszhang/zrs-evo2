"""Build an Overleaf-ready LaTeX package from the plain-text manuscript.

    python manuscript/build_overleaf.py

Writes manuscript/overleaf/ (main.tex, refs.bib, figures/, README.txt) and
manuscript/zrs-evo2-overleaf.zip. The .txt file remains the source of truth for
prose; this script only reformats it, except for the appendix tables, which are
generated from the committed control CSVs so the PDF is self-contained.
"""

import re
import shutil
import zipfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "manuscript" / "limb_loss_manuscript_revised.txt"
OUT = ROOT / "manuscript" / "overleaf"
FIGS = ROOT / "results" / "figures"
RES = ROOT / "results"

SPECIES = ["Mus musculus", "Alligator mississippiensis", "Anolis carolinensis",
           "Python bivittatus", "Thamnophis sirtalis", "Notechis scutatus",
           "Pantherophis guttatus", "Najash rionegrina", "Pachyrhachis problematicus",
           "Tetrapodophis amplectus", "Naja naja", "Boa constrictor"]

# Inline "Author (year)" mentions -> natbib keys.
CITES = [
    (r"Kvon et al\. \(2016\)", r"\\citet{kvon2016}"),
    (r"Kvon et al\., 2016", r"\\citealp{kvon2016}"),
    (r"Leal and Cohn \(2016\)", r"\\citet{leal2016}"),
    (r"Leal \\& Cohn,? 2016", r"\\citealp{leal2016}"),
    (r"Cohn and Tickle \(1999\)", r"\\citet{cohn1999}"),
    (r"Apestegu[ií]a \\& Zaher, 2006", r"\\citealp{apesteguia2006}"),
    (r"Caldwell et al\. \(2021\)", r"\\citet{caldwell2021}"),
    (r"Caldwell et al\., 2021", r"\\citealp{caldwell2021}"),
    (r"Martill et al\. \(2015\)", r"\\citet{martill2015}"),
    (r"Martill et al\., 2015", r"\\citealp{martill2015}"),
    (r"Vidal \\& Hedges, 2005", r"\\citealp{vidal2005}"),
    (r"Vidal \\& Hedges \(2005\)", r"\\citet{vidal2005}"),
    (r"Nguyen et al\., 2026", r"\\citealp{nguyen2026}"),
    (r"Nguyen et al\. \(2026\)", r"\\citet{nguyen2026}"),
]

BIB = r"""@article{apesteguia2006,
  author  = {Apestegu{\'i}a, Sebasti{\'a}n and Zaher, Hussam},
  title   = {A {Cretaceous} terrestrial snake with robust hindlimbs and a sacrum},
  journal = {Nature}, volume = {440}, pages = {1037--1040}, year = {2006},
  doi     = {10.1038/nature04413}
}

@article{caldwell2021,
  author  = {Caldwell, Michael W. and Sim{\~o}es, Tiago R. and Palci, Alessandro
             and Garberoglio, Fernando F. and Reisz, Robert R. and Lee, Michael S. Y.
             and Nydam, Randall L.},
  title   = {{Tetrapodophis amplectus} is not a snake: re-assessment of the osteology,
             phylogeny and functional morphology of an {Early Cretaceous} dolichosaurid lizard},
  journal = {Journal of Systematic Palaeontology}, volume = {19}, pages = {893--952},
  year    = {2021}, doi = {10.1080/14772019.2021.1983044}
}

@article{carroll2008,
  author  = {Carroll, Sean B.},
  title   = {Evo-devo and an expanding evolutionary synthesis: a genetic theory of
             morphological evolution},
  journal = {Cell}, volume = {134}, pages = {25--36}, year = {2008},
  doi     = {10.1016/j.cell.2008.06.030}
}

@article{cohn1999,
  author  = {Cohn, Martin J. and Tickle, Cheryll},
  title   = {Developmental basis of limblessness and axial patterning in snakes},
  journal = {Nature}, volume = {399}, pages = {474--479}, year = {1999},
  doi     = {10.1038/20944}
}

@article{kvon2016,
  author  = {Kvon, Evgeny Z. and Kamneva, Olga K. and Melo, Uira S. and Barozzi, Iros
             and Osterwalder, Marco and Mannion, Brandon J. and others},
  title   = {Progressive loss of function in a limb enhancer during snake evolution},
  journal = {Cell}, volume = {167}, pages = {633--642}, year = {2016},
  doi     = {10.1016/j.cell.2016.09.028}
}

@article{leal2016,
  author  = {Leal, Francisca and Cohn, Martin J.},
  title   = {Loss and re-emergence of legs in snakes by modular evolution of
             {Sonic hedgehog} and {HOXD} enhancers},
  journal = {Current Biology}, volume = {26}, pages = {2966--2973}, year = {2016},
  doi     = {10.1016/j.cub.2016.09.020}
}

@article{martill2015,
  author  = {Martill, David M. and Tischlinger, Helmut and Longrich, Nicholas R.},
  title   = {A four-legged snake from the {Early Cretaceous} of {Gondwana}},
  journal = {Science}, volume = {349}, pages = {416--419}, year = {2015},
  note    = {Interpretation superseded; see \citet{caldwell2021}},
  doi     = {10.1126/science.aaa9208}
}

@article{nguyen2026,
  author  = {Nguyen, Eric and Brixi, Garyk and Durrant, Michael G. and others},
  title   = {Genome modelling and design across all domains of life with {Evo 2}},
  journal = {Nature}, year = {2026},
  note    = {Preprint: bioRxiv 2025.02.18.638918},
  doi     = {10.1038/s41586-026-10176-5}
}

@article{shapiro2004,
  author  = {Shapiro, Michael D. and Marks, Melissa E. and Peichel, Catherine L. and others},
  title   = {Genetic and developmental basis of evolutionary pelvic reduction in
             threespine sticklebacks},
  journal = {Nature}, volume = {428}, pages = {717--723}, year = {2004},
  doi     = {10.1038/nature02415}
}

@article{shubin2009,
  author  = {Shubin, Neil and Tabin, Cliff and Carroll, Sean},
  title   = {Deep homology and the origins of evolutionary novelty},
  journal = {Nature}, volume = {457}, pages = {818--823}, year = {2009},
  doi     = {10.1038/nature07891}
}

@article{vidal2005,
  author  = {Vidal, Nicolas and Hedges, S. Blair},
  title   = {The phylogeny of squamate reptiles inferred from nine nuclear
             protein-coding genes},
  journal = {Comptes Rendus Biologies}, volume = {328}, pages = {1000--1008}, year = {2005},
  doi     = {10.1016/j.crvi.2005.10.001}
}
"""

PREAMBLE = r"""\documentclass[11pt]{article}

\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage{mathptmx}
\usepackage[a4paper,margin=1in]{geometry}
\usepackage{graphicx}
\usepackage{booktabs}
% microtype is present on Overleaf but not in every local install
\IfFileExists{microtype.sty}{\usepackage{microtype}}{}
\usepackage[font=small,labelfont=bf]{caption}
\usepackage[round,authoryear]{natbib}
\usepackage{siunitx}
\usepackage[hidelinks]{hyperref}
\usepackage{url}

\bibliographystyle{plainnat}
\setlength{\parskip}{0.4em}
\setlength{\parindent}{0pt}
\renewcommand{\arraystretch}{1.15}
\sloppy

\title{\textbf{From Limbs to Nothing:\\Regulatory Dismantling in Snake Limblessness}}
\author{Oceanus Z.\\[0.3em]
\normalsize QSB 253 --- Evo-Devo, Fall 2026 \\
\normalsize Dr.\ Amemiya}
\date{\today}

\begin{document}
\maketitle
"""


def esc(t):
    """Escape LaTeX specials in plain prose."""
    for a, b in [("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("$", r"\$"),
                 ("#", r"\#"), ("_", r"\_"), ("{", r"\{"), ("}", r"\}"),
                 ("~", r"\textasciitilde{}"), ("^", r"\textasciicircum{}")]:
        t = t.replace(a, b)
    return t


def prose(t):
    """Escape, then apply typography, species italics and citations."""
    t = esc(t)
    t = t.replace('"', "''")
    # " - " used as an em dash in the source
    t = re.sub(r"(?<=\S) - (?=\S)", "---", t)
    t = re.sub(r"(\d)-(\d)", r"\1--\2", t)             # numeric ranges
    for sp in SPECIES:                                  # full binomials
        t = t.replace(sp, r"\textit{" + sp + "}")
    for g in ["Anolis", "Thamnophis", "Notechis", "Pantherophis", "Najash", "Lerista",
              "Varanus", "Anguis"]:                      # bare genus names
        t = re.sub(rf"(?<!\{{)\b{g}\b(?!\}})(?![a-z])", r"\\textit{" + g + "}", t)
    t = re.sub(r"\\textit\{(\w+)\} \\textit\{\1 (\w+)\}", r"\\textit{\1 \2}", t)
    for pat, rep in CITES:
        t = re.sub(pat, rep, t)
    for g in ["Shh", "SHH", "ZRS", "LMBR1", "HOXD", "HoxD", "Grem1", "Ptch1", "Gli1",
              "Tbx4", "ETS1", "HAND2", "FGF", "AER", "ZPA", "GRN"]:
        pass  # left as plain text; these read fine upright
    return t


def paragraphs(lines):
    """Group hard-wrapped lines into paragraphs, keeping indented blocks apart."""
    blocks, cur, indented = [], [], False
    for ln in lines:
        if not ln.strip():
            if cur:
                blocks.append((indented, cur)); cur, indented = [], False
            continue
        is_ind = ln.startswith("  ")
        if cur and is_ind != indented:
            blocks.append((indented, cur)); cur = []
        indented = is_ind
        cur.append(ln.strip())
    if cur:
        blocks.append((indented, cur))
    return blocks


RUN_IN = re.compile(r"^(The gap|Hypothesis|Rationale for the metric|Pilot study [^.]*|"
                    r"Pilot result|Three controls[^.]*|Control [ABC][^.]*|"
                    r"Expected outcomes|Extension to the full network|"
                    r"Controls and confounds[^.]*|Readout|Excluded)\.\s*")


def body(lines):
    out = []
    for indented, blk in paragraphs(lines):
        if indented:
            out.append(r"\begin{quote}\small\begin{tabbing}")
            out.append(" \\\\\n".join(prose(b) for b in blk))
            out.append(r"\end{tabbing}\end{quote}")
            continue
        text = " ".join(blk)
        m = RUN_IN.match(text)
        if m:
            head = prose(m.group(1))
            out.append(r"\textbf{" + head + ".} " + prose(text[m.end():]))
        else:
            out.append(prose(text))
    return "\n\n".join(out)


def numbered_list(lines):
    items, cur = [], []
    for ln in lines:
        if re.match(r"^\s*\d+\.\s", ln):
            if cur:
                items.append(" ".join(cur))
            cur = [re.sub(r"^\s*\d+\.\s*", "", ln).strip()]
        elif ln.strip() and cur:
            cur.append(ln.strip())
        elif not ln.strip() and cur:
            items.append(" ".join(cur)); cur = []
    if cur:
        items.append(" ".join(cur))
    return ("\\begin{enumerate}\n"
            + "\n".join(r"  \item " + prose(i) for i in items)
            + "\n\\end{enumerate}")


def fig(n, path, caption, label):
    return ("\n\\begin{figure}[htbp]\n  \\centering\n"
            f"  \\includegraphics[width=\\textwidth]{{figures/{path}}}\n"
            f"  \\caption{{{caption}}}\n  \\label{{fig:{label}}}\n"
            + "\\end{figure}\n")


# Canonical presentation order (most- to least-limbed), matching the figures.
SP_ORDER = ["mus_musculus", "alligator_mississippiensis", "anolis_carolinensis",
            "python_bivittatus", "thamnophis_sirtalis", "notechis_scutatus"]


def sp_name(key):
    """mus_musculus -> \textit{Mus musculus}"""
    parts = str(key).split("_")
    return r"\textit{" + " ".join([parts[0].capitalize()] + parts[1:]) + "}"


def table_from_csv(path, cols, header, caption, label, fmt=None, maxrows=None):
    df = pd.read_csv(path)
    if "species" in df.columns:
        df = df.assign(_o=df.species.map({s: i for i, s in enumerate(SP_ORDER)}))
        df = df.sort_values("_o", kind="stable").drop(columns="_o")
    df = df[[c for c in cols if c in df.columns]]
    if maxrows:
        df = df.head(maxrows)
    align = "l" + "r" * (len(df.columns) - 1)
    rows = []
    for _, r in df.iterrows():
        cells = []
        for c in df.columns:
            v = r[c]
            if c == "species":
                cells.append(sp_name(v))
            elif isinstance(v, float) and pd.isna(v):
                cells.append("---")
            elif isinstance(v, float):
                cells.append(f"{v:{fmt.get(c, '.4f')}}" if fmt else f"{v:.4f}")
            else:
                cells.append(prose(str(v).replace("_", " ")))
        rows.append(" & ".join(cells) + r" \\")
    return ("\n\\begin{table}[htbp]\n  \\centering\\small\n"
            f"  \\caption{{{caption}}}\n  \\label{{tab:{label}}}\n"
            f"  \\begin{{tabular}}{{{align}}}\n  \\toprule\n  "
            + " & ".join(header) + r" \\" + "\n  \\midrule\n  "
            + "\n  ".join(rows)
            + "\n  \\bottomrule\n  \\end{tabular}\n\\end{table}\n")


def main():
    txt = SRC.read_text().splitlines()
    # The REVISION NOTES block is an editorial changelog, not part of the paper, and
    # its numbered items ("1. Section 3.3 ...") otherwise match the heading pattern
    # below and clobber the real section indices. Cut it before indexing.
    stop = next((i for i, l in enumerate(txt) if l.startswith("REVISION NOTES")), len(txt))
    txt = txt[:stop]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "figures").mkdir(exist_ok=True)
    for f in sorted(FIGS.glob("fig*.png")):
        shutil.copy2(f, OUT / "figures" / f.name)

    # Index the plain-text headings.
    idx = {}
    for i, ln in enumerate(txt):
        m = re.match(r"^(\d+)\.\s+([A-Z].*)$", ln) or re.match(r"^(\d+\.\d+(?:\.\d+)?)\s+(\S.*)$", ln)
        if m:
            idx.setdefault(m.group(1), (i, m.group(2).strip()))   # first occurrence wins
        elif ln in ("FIGURE LEGENDS", "REFERENCES"):
            idx.setdefault(ln, (i, ln))

    keys = sorted(idx, key=lambda k: idx[k][0])

    def span(key):
        i = idx[key][0]
        nxt = [idx[k][0] for k in keys if idx[k][0] > i]
        return txt[i + 1: (min(nxt) if nxt else len(txt))]

    # Figure captions, lifted from the FIGURE LEGENDS block.
    legend_txt = "\n".join(span("FIGURE LEGENDS"))
    caps = {}
    for m in re.finditer(r"^Fig\. (\d) - (.+?)(?=\n\s*\(results|\Z)", legend_txt,
                         re.S | re.M):
        caps[m.group(1)] = prose(" ".join(m.group(2).split()))

    doc = [PREAMBLE]
    doc.append(r"""
\begin{abstract}
\noindent
This paper synthesizes the fossil, developmental, and genomic evidence for snake
limb loss, and reports a pilot test of whether log-likelihood from a genomic
foundation model (Evo~2 7B) can detect degradation of the ZRS limb enhancer across
a squamate limb-loss gradient. The pilot is a negative result about method: the
metric ranks a functionally validated enhancer core below GC-matched random DNA
from its own locus in six of six species, shows no sensitivity peak at the ETS1
site deleted in all snakes, and cannot distinguish the ancestral 17\,bp block from
a shuffled copy of itself. The biological hypothesis is therefore left untested
rather than rejected, and the control battery such a statistic must pass is
specified.
\end{abstract}
\vspace{0.5em}
""")

    order = ["1", "2", "3", "3.1", "3.2", "3.3", "3.4", "3.5", "4", "5", "6", "7",
             "7.1", "7.2", "7.2.1", "7.2.2", "7.2.3", "7.2.4", "7.3", "7.4", "7.5",
             "7.6", "7.7"]
    for key in order:
        if key not in idx:
            continue
        depth = key.count(".")
        cmd = ["section", "subsection", "subsubsection"][min(depth, 2)]
        title = idx[key][1]
        title = title[0] + title[1:].lower() if title.isupper() else title
        doc.append("\n\\%s{%s}\n" % (cmd, prose(title)))
        lines = span(key)
        if key == "5":
            chunk = "\n".join(lines)
            head, _, tail = chunk.partition("Extension to the full network.")
            doc.append(body(head.splitlines()))
            doc.append(fig("1", "fig1_construct_validity.png", caps.get("1", "Fig. 1"), "construct"))
            doc.append(fig("2", "fig2_ism_e1.png", caps.get("2", "Fig. 2"), "ism"))
            doc.append(fig("3", "fig3_resurrection.png", caps.get("3", "Fig. 3"), "resurrect"))
            doc.append(fig("4", "fig4_complexity_confound.png", caps.get("4", "Fig. 4"), "confound"))
            doc.append(fig("5", "fig5_locus_landscape.png", caps.get("5", "Fig. 5"), "landscape"))
            rest = tail.splitlines()
            cut = next((i for i, l in enumerate(rest) if l.startswith("Expected outcomes")), len(rest))
            doc.append(r"\textbf{Extension to the full network.}")
            doc.append(numbered_list(rest[:cut]))
            doc.append(body(rest[cut:]))
        else:
            doc.append(body(lines))

    # Appendix: control tables, generated from the committed CSVs.
    doc.append("\n\\appendix\n\\section{Control tables}\n")
    doc.append("These tables are generated directly from the committed result CSVs "
               "(\\texttt{results/controls\\_\\{A,B,C\\}\\_*.csv}) so that the PDF is "
               "self-contained; they are the same numbers plotted in Figs.~1--3.\n")
    a = RES / "controls_A_construct_validity.csv"
    if a.exists():
        df = pd.read_csv(a)
        sub = df[df.ctx == df.ctx.max()] if "ctx" in df else df
        sub.to_csv(OUT / "_tmpA.csv", index=False)
        doc.append(table_from_csv(
            OUT / "_tmpA.csv", ["species", "limb", "core", "win_mean", "gap_win", "shuf_mean", "gap_shuf"],
            ["Species", "Limb state", "Core", "GC-matched", "$\\Delta$ win", "Shuffle", "$\\Delta$ shuf"],
            "Control A: core versus GC-matched locus background and dinucleotide "
            "shuffle, at 8\\,kb of left context (nats/base).", "ctrlA"))
        (OUT / "_tmpA.csv").unlink()
    b = RES / "controls_B_ism_sensitivity.csv"
    if b.exists():
        doc.append(table_from_csv(
            b, ["species", "e1_mean", "null_mean", "null_sd", "z", "rank_of_worst", "n_blocks"],
            ["Species", "E1 $\\Delta$", "Null mean", "Null SD", "$z$", "Rank", "Blocks"],
            "Control B: in-silico block mutagenesis at the E1 ETS site against "
            "position-matched control blocks.", "ctrlB",
            fmt={"e1_mean": "+.4f", "null_mean": "+.4f", "null_sd": ".4f", "z": "+.2f",
                 "rank_of_worst": ".0f", "n_blocks": ".0f"}))
    c = RES / "controls_C_resurrection.csv"
    if c.exists():
        doc.append(table_from_csv(
            c, ["species", "edit", "true_local", "true_z", "shuf_local", "shuf_z", "rc_local", "rc_z"],
            ["Species", "Edit", "$\\Delta$", "$z$", "Shuf $\\Delta$", "Shuf $z$",
             "RC $\\Delta$", "RC $z$"],
            "Control C: ancestral-block insertion and deletion against composition- "
            "and position-matched nulls.", "ctrlC",
            fmt={"true_local": "+.4f", "true_z": "+.2f", "shuf_local": "+.4f",
                 "shuf_z": "+.2f", "rc_local": "+.4f", "rc_z": "+.2f"}))

    doc.append("\n\\bibliography{refs}\n\\end{document}\n")

    (OUT / "main.tex").write_text("\n".join(doc))
    (OUT / "refs.bib").write_text(BIB)
    (OUT / "README.txt").write_text(
        "Overleaf package for 'From Limbs to Nothing'.\n\n"
        "Upload the whole folder (or the .zip) to Overleaf via New Project ->\n"
        "Upload Project. Set the main document to main.tex and the compiler to\n"
        "pdfLaTeX. The bibliography uses natbib + BibTeX (refs.bib).\n\n"
        "Source of truth for the prose is\n"
        "manuscript/limb_loss_manuscript_revised.txt in the repo; this LaTeX is\n"
        "generated from it by manuscript/build_overleaf.py. Edit the .txt and\n"
        "re-run that script, or edit main.tex directly once in Overleaf.\n\n"
        "The appendix tables are generated from results/controls_*.csv.\n")

    # Source files only: a local compile leaves .aux/.log/.pdf in OUT, and those
    # must not travel into the Overleaf upload.
    KEEP = {".tex", ".bib", ".txt", ".png", ".pdf_figure"}
    zp = ROOT / "manuscript" / "zrs-evo2-overleaf.zip"
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(OUT.rglob("*")):
            if f.is_file() and f.suffix in KEEP:
                z.write(f, f.relative_to(OUT))
    print(f"wrote {OUT} and {zp}")


if __name__ == "__main__":
    main()
