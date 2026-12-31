# A five-agent counterexample for bearing-only formation control

A single backward sensing edge can destabilize a directed leader–first-follower formation. The paper derives a gain threshold for a five-agent family and studies the competing equilibrium.

- [Paper PDF](manuscript/scl/scl-paper.pdf) and [TeX source](manuscript/scl/scl-paper.tex)
- [Supplement PDF](manuscript/scl/scl-proofs.pdf) and [TeX source](manuscript/scl/scl-proofs.tex)

The manuscript and supplements are available to read and download. The code uses the MIT License. [License scope and prior permissions](LICENSE-SCOPE.md)

## Reproduce the checks

Run from the repository root with Python 3.13 and assertions enabled. Use a fresh virtual environment.

```sh
python -m pip install -r requirements.txt
python manuscript/scl/verify_scl.py
python manuscript/verify_counterexample.py
```

The SCL script checks the short paper’s transfer factors and interval certificates. The other script checks the underlying construction. The main script imports the second file, so keep the two directories together.

## Build the PDFs

Use TeX Live with pdfLaTeX.

In [manuscript/scl](manuscript/scl) run

```sh
pdflatex scl-paper.tex
bibtex scl-paper
pdflatex scl-paper.tex
pdflatex scl-paper.tex

pdflatex scl-proofs.tex
pdflatex scl-proofs.tex
pdflatex scl-proofs.tex
```

[Original papers and statements](SOURCES.md)

## Lean checks

From [formal](formal), use Lean 4.36.0 and the pinned Mathlib revision.

```sh
lake exe cache get
lake build
```

The certificates cover algebraic identities and implications of interval bounds. The global dynamical arguments are in the proofs PDF.
