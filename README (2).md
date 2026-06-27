# miRNA Hybrid Viewer (MHV) v1.0

[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](./LICENSE)
[![miRBase](https://img.shields.io/badge/miRBase-v22.1-blue.svg)](https://mirbase.org)
[![PRAMĀ Institute](https://img.shields.io/badge/PRAM%C4%80-Institute-purple.svg)](https://prama.institute)

**miRNA Hybrid Viewer v1.0 (MHV)** is a fully client-side, single-file HTML5 application
for mechanistic microRNA–mRNA interaction analysis. It integrates seed-type classification,
nearest-neighbor thermodynamics with physiological salt correction, local structural
accessibility (Zuker-lite), ceRNA sponge modelling, and competitive binding analysis
into an interactive, browser-based workflow — with no installation or server connection
required.

Developed at the [Institute for Fundamentals / PRAMĀ](https://prama.institute).

---

## Features

- **Seed-type scanning** — canonical (8mer, 7mer-m8, 7mer-A1, 6mer) and non-canonical
  (centered ≥11 WC, 3′-compensatory) site detection
- **Nearest-neighbor thermodynamics** — Turner 2004 / Xia 1998 RNA:RNA parameters at
  T = 37 °C, with Owczarzy salt correction for [Na⁺] = 0.01–1.0 M
- **Structural accessibility** — Zuker-lite local MFE within a ±40 nt window
- **Cooperative binding** — ΔΔG = −2.0 kcal/mol bonus for paired sites spaced 13–35 nt
- **ceRNA sponge module** — quadratic equilibrium solution in copy-number space
- **Competitive binding / Dual View v13** — Boltzmann partition function with mRNA
  occupancy shadowing track; comparison of two miRNAs on the same target
- **Cross-species conservation** — hsa / mmu / rno / ath / stu (miRBase v22.1; 6,169 sequences)
- **NCBI auto-fetch** — automatic retrieval by RefSeq accession via E-utilities API
- **SNP perturbation mode** — real-time ΔG update for all four substitutions at any position
- **2D duplex diagrams**, ASCII alignments, MFE arc plots, preliminary 3D model (3Dmol.js)
- **Export:** CSV, TSV, JSON, PDF, DOCX, PNG, PDB

---

## Quick Start

1. Download `index.html`.
2. Open it in any modern browser (Chrome, Firefox, Edge, Safari).
3. Paste or fetch a target mRNA/3′UTR sequence and click **Analyze**.

No installation, no server, no internet connection required (3D visualization and font
loading require connectivity; all computational features work offline).

---

## In Silico Benchmark

A systematic benchmark against TargetScan 8.0 across four oncologically relevant genes
(KRAS, PTEN, BCL2, TP53INP1) demonstrated:

| Metric | Value |
|--------|-------|
| Mean recall (vs. TargetScan 8.0) | **90.0%** (range 76.8–96.9%) |
| Mean F1 score | **76.6** |
| Pearson r (ΔG vs. context++) | 0.24–0.39 |
| Validated interaction recall (n=23) | ≥75%; 100% for KRAS (let-7 family) |

MHV and TargetScan are complementary: TargetScan asks "what has evolution conserved?";
MHV asks "what is the thermodynamic binding strength under physiological ionic conditions?"

---

## Citation

If you use MHV in scientific work, please cite:

> Kukier P, de Norimont M. miRNA Hybrid Viewer v1.0: An Interactive Web Platform
> for Thermodynamic, Structural and Competitive Analysis of miRNA–mRNA Interactions.
> PRAMĀ Institute; 2026. Available from: https://github.com/cukierrro/MHV

For the 3D visualization module, also cite:

> Rego N, Koes D. 3Dmol.js: molecular visualization with WebGL.
> *Bioinformatics*. 2015;31(8):1322–1324.

---

## License

The core MHV source code is released under the **MIT License**.

```
Copyright (c) 2026 Piotr Kukier and Martin de Norimont
```

This article (text, tables, figures) is published under the
**Creative Commons Attribution 4.0 International License (CC-BY 4.0)**.
Full terms: https://creativecommons.org/licenses/by/4.0/

- See [`LICENSE`](https://github.com/cukierrro/MHV/blob/main/LICENSE) for the full MIT license text.
- Third-party libraries (Chart.js, html2canvas, jsPDF, 3Dmol.js) are licensed
  separately under permissive open-source licenses (MIT / BSD 3-Clause).
  See [`THIRD_PARTY_LICENSES.md`](https://github.com/cukierrro/MHV/blob/main/THIRD_PARTY_LICENSES.md) for details.
- miRBase v22.1 sequence data is redistributed in accordance with the
  [miRBase license terms](https://mirbase.org).

---

## Data Sources

| Source | Version | Use in MHV |
|--------|---------|-----------|
| miRBase | v22.1 | Bundled miRNA sequences (6,169 mature sequences across 5 organisms) |
| Turner / Xia NN parameters | 2004 / 1998 | Nearest-neighbor ΔH/ΔS values for RNA:RNA duplexes |
| Owczarzy salt correction | 2004/2008 | Physiological [Na⁺] free-energy adjustment |

---

## Authors

- **Piotr Kukier** — conceptualization, tool development, analysis, writing
- **Martin de Norimont** — methodology, validation, writing review

[PRAMĀ — Institute for Fundamentals](https://prama.institute)
