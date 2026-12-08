# Sharp Information Tradeoffs and Stabilization in Ingleton Regions

The Blank Beyond · Version 1.0.1 · Preprint

The paper characterizes efficient independent one-copy entropy splits through complementary graph entropies. It proves that the binary midpoint cost is uniquely largest at the fair prior and determines the uniform rare-source cost and optimal posterior profiles. It also gives an alternative analytical proof of the exact fair-bit envelope previously proved by Phal and Gemini, proves the sharp minimum joint support, and gives a quantitative midpoint stability estimate.

- `publication.pdf` is the paper. `manuscript.tex` is the authoritative editable source.
- `THEOREM_REGISTRY.md` and `DEPENDENCIES.md` describe the statements and dependencies.
- `VERIFICATION.md` explains the proof and computational checks.
- `ORIGINALITY.md` records relevant prior results and the scope of the priority check.
- `PUBLIC-ALLOWLIST.txt` and `SHA256SUMS` identify the package contents.
- `CITATION.cff` supplies citation metadata. The GitHub and Zenodo JSON documents contain release metadata.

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

## Version history

- **1.0.0 (7 December 2026)** — Original release. [GitHub release](https://github.com/TheBlankBeyond/Ingleton-regions/releases/tag/v1.0.0) · [Zenodo DOI](https://doi.org/10.5281/zenodo.24960327)
- **1.0.1 (8 December 2026)** — Adds attribution to earlier overlapping work and distinguishes the alternative fair-bit proof from the paper's apparently distinct contributions. The mathematical statements and proofs are unchanged.

## Licenses

See `LICENSE.md` for the Creative Commons and MIT terms.
