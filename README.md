# Finite transitive embeddings of cyclic kites

Nicholas Perry · 26 December 2026 · Research draft for independent review

[Paper (PDF)](cyclic-kites.pdf) · [LaTeX source](cyclic-kites.tex) · [Verification script](check_kites.py)

The paper gives necessary and sufficient conditions for a cyclic kite to embed in a finite transitive Euclidean set. It treats arbitrary host circumradius and the requirement that the host and kite have equal circumradii separately. The criteria use the algebraic conjugates of the normalized kite parameter.

## Verify the examples

For the parameter $1/3$, the script constructs a 180-point permutation orbit and checks its centroid, squared circumradius, the affine identity and all six pairwise distances of the embedded kite. The general argument is in the paper.

Run from the repository root with Python 3.9 or later. Only the standard library is needed.

```sh
python3 -I -B -O check_kites.py
```

## Build the paper

Use TeX Live with pdfLaTeX and the packages listed in the source. Run twice to resolve cross-references.

```sh
pdflatex -interaction=nonstopmode -halt-on-error cyclic-kites.tex
pdflatex -interaction=nonstopmode -halt-on-error cyclic-kites.tex
```

The paper discloses AI assistance in mathematical development, drafting and verification.
