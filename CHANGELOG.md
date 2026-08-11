# Changelog

## 2.1.0

### Added — pairing architecture

- **Non-canonical site discovery actually works.** v1 advertised centered and
  3'-compensatory detection and v2 inherited the classifier, but both were
  unreachable code: discovery searched only for the seed motif, so a site defined
  by the *absence* of a canonical seed could never be found. Measured on the CLASH
  positives, `centered` was returned zero times. Discovery now scans every anchor
  position when enabled, and adds nucleation-bulge sites (Chi 2012).
- **Region decomposition** computed from the recovered duplex: A1 anchor, seed
  (2-8), central (9-12), 3' supplementary (13-16), 3' tail (17+), each with pair
  counts, longest run and its share of the binding energy.
- **The contiguous 3' run** over positions 11-23, with the affinity tiers measured
  by Hall & Bartel (NAR 2025): < 10 nt not functional, 10-12 nt ~ 6mer, >= 13 nt
  ~ 7mer-m8. v1's 3' thresholds predated these measurements.
- **Central pairing is flagged, not rewarded.** Any nearest-neighbour model
  rewards pairing at positions 9-12; AGO2's central cleft cannot accommodate it,
  so it is destabilising in a loaded RISC (Nat Commun 2025). MHV now states that
  the reported dG is an overestimate for such sites.
- **5' and 3' engagement treated as mutually exclusive** conformational states
  rather than additive contributions (Nat Commun 2025), so compound architectures
  are named rather than summed.
- **Region filters in the UI**: minimum seed pairs, minimum contiguous 3' run,
  maximum central pairs.
- **Benchmark B6.** Architecture adds real signal: the 3' run alone reaches AUC
  0.673 / 0.637, and dG + architecture reaches 0.831 / 0.730 - the best scorer in
  the suite. 3'-driven sites are rare (3.2% of positives vs 0.6% of negatives),
  matching the ~1-1.5% frequency Hall & Bartel report.
- Rarity and slow-association caveats (10-100x slower than seed-matched sites)
  are attached to every 3'-driven call in the UI.

## 2.0.0

Complete rewrite. TypeScript + Vite, building to a single self-contained
`dist/index.html`. 52 unit tests, a four-part benchmark, zero runtime
dependencies.

### Fixed — correctness

- **`calcDG_1M` scored the wrong base pairs.** The target index was mirrored
  (`mrnaRev[len-1-i]` where the antiparallel register requires `mrnaRev[i]`), so
  on a perfectly complementary 22-mer only 1 of 21 nearest-neighbour lookups hit
  the table and the function returned ΔG = **+1.78** kcal/mol instead of −36.8.
  Every reported ΔG, every ranking derived from it, the Boltzmann occupancies and
  the sponge module were affected. Benchmarked against ViennaRNA over 500 pairs,
  the shipped v1 function scored r = 0.196; v2 scores r = 0.990.
- **A missing nearest-neighbour key added zero** instead of a penalty, so
  mismatches, bulges and internal loops were free. Replaced with a
  dynamic-programming intermolecular fold that charges loops properly.
- **Four nearest-neighbour entries disagreed with their own mirror image** (up to
  4.44 kcal/mol in ΔH): `UG/AC`, `AG/UC`, `CG/GC`, `GC/CG`. The same physical
  stack therefore gave a different energy depending on which strand was passed
  first. The table now declares half the stacks and generates the mirrors
  programmatically; a test asserts the invariant.
- **Helix initiation (+4.09 kcal/mol) was missing.** What v1 called `AU_init` is
  Turner's terminal-AU penalty, applied at one end only.
- **The salt correction was not Owczarzy's.** Neither his coefficients nor his
  functional form (his equation is in 1/Tm, not an additive ΔG offset).
  Reimplemented correctly via the 1/Tm route, off by default, and labelled as
  DNA-parameterised and therefore approximate for RNA.

### Added

- **Null models** — mononucleotide shuffle, dinucleotide shuffle
  (Altschul–Erikson) and **synonymous recoding**, which resamples codons so every
  replicate encodes the same protein. z-scores, empirical p-values with the
  (r+1)/(n+1) correction, Benjamini–Hochberg q-values.
- **Seed-family collapsing** — miR-15a/15b/16/195/424/497 share a seed and
  recognise one motif; counting them separately is pseudo-replication.
- **ceRNA stoichiometry** anchored to the measured derepression thresholds of
  Denzler *et al.* (*Mol Cell* 2016) instead of turning ΔG straight into a
  sponging claim.
- **Methods export** generated from the parameters actually used, with the RNG
  seed, ready to paste into a manuscript.
- **Reproducibility** — seeded mulberry32 PRNG throughout; identical inputs and
  seed give identical output.
- **Rebuilt 3D module** — real Arnott A-RNA coordinates and valid PDB export,
  with the partner strand derived by the pseudo-dyad rotation.
- **Benchmark suite** — energy agreement vs ViennaRNA, v1 regression, p-value
  calibration under the null, and a detection power curve.

### Changed

- **The 3D viewer no longer loads 3Dmol.js from a CDN.** v1's README promised
  offline operation while depending on a network fetch. The replacement is an
  original canvas renderer.
- **Web Worker with a main-thread fallback.** Chromium refuses to start a module
  Worker from a `blob:` URL under `file://`, which is exactly how this tool is
  meant to be opened; without the fallback the progress bar never moved.
- **Accessibility** is now defined as RNAup does it — MFE(site constrained
  unpaired) − MFE(free) — and reported in its own column rather than folded
  silently into ΔG.
- **Cooperativity** window corrected to 8–40 nt (Grimson 2007; v1 used 13–35) and
  the bonus reduced from an arbitrary −2.0 to −0.6 kcal/mol.
- **"Cross-species conservation"** renamed. v1 measured whether any mouse, rat or
  *Arabidopsis* miRNA shares the seed — that is conservation of the miRNA, not of
  the binding site, which is what the term means in target prediction.

### Removed

- The "recall 90.0% vs TargetScan 8.0" claim. Recall against another predictor
  rises with how many sites you emit, carries no false-positive control, and
  TargetScan is not ground truth. Replaced by the benchmark suite.
- The README's "6,169 sequences across 5 organisms" claim. The bundle held 5,826
  across 4, with no `stu`. Counts are now generated from the data and asserted by
  a test.
