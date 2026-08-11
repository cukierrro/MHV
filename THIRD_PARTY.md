# Third-party material

## Runtime

**None.** MHV 2 ships no third-party code. The thermodynamic engine, secondary
structure folding, statistics, null models, charts and the 3D molecular viewer
are all original to this project. The built `dist/index.html` makes no network
requests and loads nothing from a CDN.

(MHV v1 loaded 3Dmol.js from cdnjs while its README stated that no internet
connection was required. That dependency is gone.)

## Bundled data

### miRBase 22.1 — mature miRNA sequences

5,826 mature sequences across 4 organisms (hsa 2,656 · mmu 1,978 · rno 764 ·
ath 428) are embedded in `src/data/mirbase.ts` so the tool works offline.

> Kozomara A, Birgaoanu M, Griffiths-Jones S. miRBase: from microRNA sequences
> to function. *Nucleic Acids Res.* 2019;47(D1):D155–D162.
> https://mirbase.org

miRBase data is redistributed in accordance with the miRBase terms of use.

### Thermodynamic parameters

Numerical parameters are scientific constants from the primary literature, cited
in `src/core/params.ts`:

> Xia T, SantaLucia J Jr, Burkard ME, et al. Thermodynamic parameters for an
> expanded nearest-neighbor model for formation of RNA duplexes with
> Watson-Crick base pairs. *Biochemistry.* 1998;37(42):14719–35.

> Mathews DH, Disney MD, Childs JL, et al. Incorporating chemical modification
> constraints into a dynamic programming algorithm for prediction of RNA
> secondary structure. *PNAS.* 2004;101(19):7287–92.

> Turner DH, Mathews DH. NNDB: the nearest neighbor parameter database.
> *Nucleic Acids Res.* 2010;38:D280–2. https://rna.urmc.rochester.edu/NNDB/

## Development-only

### ViennaRNA — benchmark reference standard

`bench/vienna.py` imports a locally installed ViennaRNA to provide an
independent reference energy for the benchmark. **ViennaRNA is not bundled, not
imported by MHV, and not required to build or run it.** It is used the way a
calibrated standard is used to check an instrument. Nothing from ViennaRNA is
redistributed in this repository.

The ViennaRNA Package licence grants permission for research, educational and
commercial use and modification, provided that the package and derived works are
not redistributed for a fee beyond media costs and that proper credit is given to
the authors and the Institute for Theoretical Chemistry, University of Vienna.

> Lorenz R, Bernhart SH, Höner zu Siederdissen C, et al. ViennaRNA Package 2.0.
> *Algorithms Mol Biol.* 2011;6:26.

### Build and test toolchain

TypeScript, Vite, vite-plugin-singlefile, Vitest, tsx, Playwright — all MIT or
Apache-2.0, all dev dependencies only, none present in the built artefact.
