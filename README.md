# Sharp Information Tradeoffs and Stabilization in Ingleton Regions

The Blank Beyond · Version 1.0.0 · Preprint candidate

The paper determines the exact fair-bit Ingleton envelope and its finite optimizers. It proves strict stabilization for nonconstant finite sources with bijective partners, shows that the binary midpoint cost is uniquely largest at the fair prior, and derives the uniform rare-source law and its optimal posterior profiles.

- `publication.pdf` is the paper. `manuscript.tex` is the authoritative editable source.
- `THEOREM_REGISTRY.md` and `DEPENDENCIES.md` describe the statements and dependencies.
- `VERIFICATION.md` explains the proof and computational checks.
- `ORIGINALITY.md` records relevant prior results and the scope of the priority check.
- `PUBLIC-ALLOWLIST.txt` and `SHA256SUMS` identify the package contents.
- `CITATION.cff` supplies citation metadata. The GitHub and Zenodo JSON documents are proposed release metadata.

## Reproduce the manuscript and checks

Use Python 3.12, pdfLaTeX from TeX Live with AMS-LaTeX and Latin Modern, and optionally Lean 4.3.0. Run from the unpacked directory. The packages in the requirements file are obtained separately.

```sh
sha256sum -c SHA256SUMS
python -m venv .venv
. .venv/bin/activate
python -m pip install -r reproduction/requirements.txt
python reproduction/build.py --output /tmp/ingleton-rebuilt.pdf
python -m unittest discover -s reproduction -p test_references.py
python reproduction/check_appendices.py
python reproduction/run.py --exploratory-grid
```

To include both limited Lean checks, add `--lean /path/to/lean` to the last command. The tested pdfTeX engine was 1.40.26. PDF bytes may differ with other TeX installations. References stabilize before the build is accepted. The witness grid is numerical. The Arb-based checks use rigorous intervals within their documented scopes.

## Licenses

See `LICENSE.md` for the Creative Commons and MIT terms.
