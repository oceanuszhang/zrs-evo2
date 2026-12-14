Overleaf package for 'From Limbs to Nothing'.

Upload the whole folder (or the .zip) to Overleaf via New Project ->
Upload Project. Set the main document to main.tex and the compiler to
pdfLaTeX. The bibliography uses natbib + BibTeX (refs.bib).

Source of truth for the prose is
manuscript/limb_loss_manuscript_revised.txt in the repo; this LaTeX is
generated from it by manuscript/build_overleaf.py. Edit the .txt and
re-run that script, or edit main.tex directly once in Overleaf.

The appendix tables are generated from results/controls_*.csv.
