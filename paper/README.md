# miRNA Hybrid Viewer 2: Zenodo deposit

Preprint, supplementary information, figures, benchmark tables and the built
application for miRNA Hybrid Viewer 2, version 2.1.0.

**Software repository:** https://github.com/cukierrro/MHV
**Live application:** https://cukierrro.github.io/MHV/

## Contents

| File | Description |
|---|---|
| `MHV2_preprint.pdf` | Main manuscript, 24 pages, typeset |
| `MHV2_preprint.docx` | Main manuscript, editable |
| `MHV2_supplementary.pdf` | Supplementary information, 10 pages |
| `MHV2_supplementary.docx` | Supplementary information, editable |
| `MHV2_application_v2.1.0.html` | The application itself, one self-contained file (added when building the Zenodo archive from `dist/index.html`) |
| `figures/` | Figures 1 to 6 and Supplementary Figures S1 to S2, 300 dpi PNG |
| `tables/` | Benchmark result tables in CSV |
| `manuscript.md`, `supplementary.md` | Manuscript sources in Markdown |
| `template.tex`, `template_si.tex` | Typesetting templates |
| `.zenodo.json` | Deposit metadata |
| `CITATION.cff` | Citation metadata |
| `CHECKSUMS.txt` | SHA-256 of every file in the deposit |

## Using the application

Download `MHV2_application_v2.1.0.html` and open it in any modern browser. There is
no installation step, no server and no network requirement. The file contains the
miRNA sequence database, the thermodynamic parameters, the charts and the molecular
viewer.

## Reproducing the results

Every number in the manuscript is produced by the benchmark scripts in the software
repository at version 2.1.0, from a random seed fixed in `bench/benchmark.ts`. See
Supplementary Information Section S4 for the exact commands.

Benchmark datasets are third-party resources and are not redistributed here. The
miRBench datasets are available from Zenodo under CC BY 4.0
(doi:10.5281/zenodo.14501607) and are retrieved by `bench/data/fetch.sh` in the
repository.

## Licensing

- Manuscript, supplementary information, figures and tables: CC BY 4.0
  (`LICENSE-CC-BY-4.0.txt`)
- Software, including `MHV2_application_v2.1.0.html`: MIT (`LICENSE-MIT.txt`)
- Bundled miRNA sequences are from miRBase release 22.1 and are redistributed in
  accordance with the miRBase terms of use.

## Citation

> Kukier P, de Norimont M. miRNA Hybrid Viewer 2: pairing architecture, calibrated
> null models and stoichiometric context for miRNA-mRNA interaction analysis in a
> single offline HTML file. Preprint. 2026.

## Note on version 1.0

Section 4.2 of the manuscript documents a defect in version 1.0 of this software
that rendered its reported free energies uninformative, and quantifies its effect.
Analyses that relied on version 1.0 energies, site ranking or sponge estimates
should be repeated with a corrected implementation.
