# Third-Party Licenses

miRNA Hybrid Viewer (MHV) v1.0 uses the following third-party libraries.
These components are licensed separately from the core MHV source code,
which is released under the MIT License (see `LICENSE`).

---

## Chart.js

- **Name:** Chart.js
- **Version used:** 4.4.0
- **CDN:** `https://cdn.jsdelivr.net/npm/chart.js@4.4.0/dist/chart.umd.min.js`
- **Project:** https://github.com/chartjs/Chart.js
- **License:** MIT License
- **License text:** https://github.com/chartjs/Chart.js/blob/master/LICENSE.md

Used in MHV for rendering ΔG distribution histograms and the sponge-effect
concentration charts in the ceRNA module.

---

## html2canvas

- **Name:** html2canvas
- **Version used:** 1.4.1
- **CDN:** `https://cdnjs.cloudflare.com/ajax/libs/html2canvas/1.4.1/html2canvas.min.js`
- **Project:** https://github.com/niklasvh/html2canvas
- **License:** MIT License
- **License text:** https://github.com/niklasvh/html2canvas/blob/master/LICENSE

Used in MHV for capturing panel screenshots (PNG export) and as the rendering
backend for PDF export via jsPDF.

---

## jsPDF

- **Name:** jsPDF
- **Version used:** 2.5.1
- **CDN:** `https://cdnjs.cloudflare.com/ajax/libs/jspdf/2.5.1/jspdf.umd.min.js`
- **Project:** https://github.com/parallax/jsPDF
- **License:** MIT License
- **License text:** https://github.com/parallax/jsPDF/blob/master/LICENSE

Used in MHV for generating PDF reports from analysis results and Dual View
visualizations.

---

## 3Dmol.js

- **Name:** 3Dmol.js — JavaScript molecular visualization library
- **CDN / source:** `https://3dmol.org/build/3Dmol-min.js`
- **Project:** https://github.com/3dmol/3Dmol.js
- **License:** BSD 3-Clause License
- **License text:** https://github.com/3dmol/3Dmol.js/blob/master/LICENSE

Used in MHV for the preliminary interactive 3D visualization of RNA duplexes
(loaded on demand; requires internet connection). 3Dmol.js incorporates code
from GLmol, Three.js, and jQuery, each licensed under permissive open-source
licenses. When using 3Dmol.js in scientific work, please cite:

> Rego N, Koes D. 3Dmol.js: molecular visualization with WebGL.
> *Bioinformatics*. 2015;31(8):1322–1324.

---

## Google Fonts (Inter, JetBrains Mono, Syne)

- **Service:** Google Fonts API (`https://fonts.googleapis.com`)
- **License:** The font families Inter, JetBrains Mono, and Syne are distributed
  under the **SIL Open Font License 1.1 (OFL)**.
- **OFL text:** https://scripts.sil.org/OFL

Fonts are loaded dynamically from Google's CDN; no font files are bundled in
the MHV source.

---

## Scientific Data and Parameters

MHV incorporates scientific parameters derived from published literature;
these are methods and data, not copyrightable software code. Please cite the
original papers in any scientific work using MHV output:

- **Turner nearest-neighbor parameters:** Turner DH. Thermodynamics of base
  pairing. *Curr Opin Struct Biol*. 2004;7(3):310–316. / Xia T et al.
  *Biochemistry*. 1998;37(42):14719–14735.
- **Owczarzy salt correction:** Owczarzy R et al. *Biochemistry*.
  2008;47(19):5336–5353.
- **miRBase v22.1 sequence data:** Kozomara A, Birgaoanu M, Griffiths-Jones S.
  miRBase: from microRNA sequences to function. *Nucleic Acids Res*.
  2019;47(D1):D155–D162. miRBase v22.1 sequences are redistributed in
  accordance with the miRBase license terms (https://mirbase.org).

---

*Last updated: April 2026*
