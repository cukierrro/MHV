# Supplementary Information

## miRNA Hybrid Viewer 2: pairing architecture, calibrated null models and stoichiometric context for miRNA–mRNA interaction analysis in a single offline HTML file

**Piotr Kukier¹, Martin de Norimont¹**

¹ Institute for Fundamentals / PRAMĀ, prama.institute

**Software version:** 2.1.0 · **Preprint version:** 1.0 · **Date:** August 2026

---

## Contents

S1. Thermodynamic parameters as implemented
S2. Site and architecture class definitions
S3. Complete benchmark statistics
S4. Reproduction instructions
S5. Test inventory
S6. Supplementary figures

---

## S1. Thermodynamic parameters as implemented

### S1.1 Helix terms

| Term | ΔG°₃₇ (kcal/mol) | ΔH° (kcal/mol) | Source |
|---|---|---|---|
| Helix initiation | +4.09 | +3.61 | Turner 2004 [23] |
| Terminal AU or GU penalty, per helix end | +0.45 | +3.72 | Turner 2004 [23] |
| Self-complementary symmetry correction | +0.43 | 0 | Turner 2004 [23] |
| Terminal mismatch, unpaired flanks on both strands | −1.10 | not used | averaged constant, see Section 2.5 |
| Dangling end, unpaired flank on one strand | −0.45 | not used | averaged constant, see Section 2.5 |

### S1.2 Watson–Crick nearest-neighbour stacks

Values from Xia et al. [24] at two-decimal precision. Notation is 5′XY3′ over 3′WZ5′. Only ten unique stacks exist; the remaining entries are the 180 degree rotations and are generated programmatically.

| Stack | ΔG°₃₇ | ΔH° |
|---|---|---|
| AA/UU | −0.93 | −6.82 |
| AU/UA | −1.10 | −9.38 |
| UA/AU | −1.33 | −7.69 |
| CU/GA | −2.08 | −10.48 |
| CA/GU | −2.11 | −10.44 |
| GU/CA | −2.24 | −11.40 |
| GA/CU | −2.35 | −12.44 |
| CG/GC | −2.36 | −10.64 |
| GG/CC | −3.26 | −13.39 |
| GC/CG | −3.42 | −14.88 |

Four entries in version 1.0 disagreed with their own 180 degree rotation: UG/AC, AG/UC, CG/GC and GC/CG, by up to 4.44 kcal/mol in enthalpy.

### S1.3 G:U containing stacks

Values from the Turner 2004 tables in the Nearest Neighbor Database [23,25].

| Stack | ΔG°₃₇ | ΔH° |
|---|---|---|
| AG/UU | −0.6 | −3.2 |
| AU/UG | −1.4 | −8.8 |
| CG/GU | −1.4 | −5.6 |
| CU/GG | −2.1 | −12.1 |
| GG/CU | −1.5 | −8.3 |
| GU/CG | −2.5 | −12.6 |
| GA/UU | −1.3 | −12.8 |
| GC/UG | −2.5 | −12.6 |
| GG/UC | −2.1 | −12.1 |
| GG/UU | −0.5 | −13.5 |
| GU/UA | −1.4 | −8.8 |
| GU/UG | +1.3 | −14.6 |
| UG/AU | −1.0 | −7.0 |
| UG/GU | +0.3 | −9.3 |
| UA/GU | −1.0 | −7.0 |
| UC/GG | −1.5 | −8.3 |

### S1.4 Loop terms

| Loop size, nt | Bulge initiation ΔG°₃₇ | Internal loop initiation ΔG°₃₇ | Hairpin initiation ΔG°₃₇ |
|---|---|---|---|
| 1 | 3.8 | not applicable | not applicable |
| 2 | 2.8 | not applicable | not applicable |
| 3 | 3.2 | not applicable | 5.4 |
| 4 | 3.6 | 1.7 | 5.6 |
| 5 | 4.0 | 1.8 | 5.7 |
| 6 | 4.4 | 2.0 | 5.4 |
| 7 | extrapolated | 2.2 | 6.0 |
| 8 | extrapolated | 2.3 | 5.5 |
| 9 | extrapolated | 2.4 | 6.4 |
| 10 | extrapolated | 2.5 | 6.5 |

Beyond the tabulated range, ΔG(*n*) = ΔG(*n*max) + 1.75·R·T·ln(*n*/*n*max).

Additional internal loop terms: asymmetry penalty 0.6 kcal/mol per unit of |*n*₁ − *n*₂|, capped at 3.0; closure penalty 0.7 kcal/mol per AU or GU closing pair; first-mismatch bonus of −1.2 kcal/mol for GA and −0.7 kcal/mol for UU, applied only to loops with at least two unpaired nucleotides on each side. A single-nucleotide bulge retains the stack across the bulge and incurs no terminal AU penalty.

Multiloop terms used by the accessibility fold: closing +9.3, per branch −0.9, per unpaired nucleotide 0.0 kcal/mol.

### S1.5 Terms not implemented

Coaxial stacking; the full 4 × 4 × 6 terminal-mismatch and dangling-end tables; tabulated 1 × 1, 1 × 2 and 2 × 2 internal loops; special hairpin loops including triloop and tetraloop bonuses; loop enthalpies.

---

## S2. Site and architecture class definitions

### S2.1 Canonical site classes

With a₁ denoting the target index facing miRNA position 1, and *m*(*k*) a Watson–Crick pair at miRNA position *k*:

| Class | Condition |
|---|---|
| 8mer | *m*(2–7), *m*(8), target[a₁] = A |
| 7mer-m8 | *m*(2–7), *m*(8), target[a₁] ≠ A |
| 7mer-A1 | *m*(2–7), not *m*(8), target[a₁] = A |
| 6mer | *m*(2–7), not *m*(8), target[a₁] ≠ A |
| offset-6mer | *m*(3–8), not *m*(2–7) |

### S2.2 Non-canonical site classes

| Class | Condition | Source |
|---|---|---|
| centered | at least 11 contiguous Watson–Crick pairs across positions 4–15, no canonical seed | Shin et al. [16] |
| nucleation bulge | positions 2–5 paired, positions 6–8 paired after a single bulged target nucleotide | Chi et al. [17] |
| three prime compensatory | at least 4 of positions 2–8 paired but not a canonical seed, with at least 7 contiguous pairs across positions 12–19 | Bartel [1] |

### S2.3 Architecture classes

Assigned from the recovered minimum free energy structure. Region abbreviations: seed = positions 2–8, central = 9–12, supplementary = 13–16, three prime run = longest contiguous Watson–Crick run within positions 11–23.

| Class | Condition |
|---|---|
| extensive, slicing-like | seed ≥ 6, central ≥ 3 and three prime run ≥ 10 |
| centered | longest helix ≥ 11 with at least 11 pairs across positions 4–15 and seed < 6 |
| seed with three prime supplementary | seed ≥ 6 and supplementary ≥ 3 |
| seed-only | seed ≥ 6 and three prime run < 10 |
| three prime compensatory | three prime run ≥ 10, seed 5 |
| compound, partial seed with three prime | three prime run ≥ 10, seed 3 to 4 |
| three prime only | three prime run ≥ 10, seed < 3 |
| marginal | no region reaches a threshold |

### S2.4 Three prime affinity tiers

| Contiguous run within positions 11–23 | Reported affinity | Source |
|---|---|---|
| < 10 nt | not a functional site | Hall and Bartel [10] |
| 10 to 12 nt | comparable to a 6mer | Hall and Bartel [10] |
| ≥ 13 nt | comparable to a 7mer-m8 | Hall and Bartel [10] |

Where both a partial seed and a three prime block are present, the offset between the two paired blocks is reported. An offset of +2 to +4 nucleotides is optimal [10].

---

## S3. Complete benchmark statistics

### S3.1 Composition of the energy benchmark set

| Subset | n | Description |
|---|---|---|
| Perfectly complementary duplexes | 60 | Human miRNAs of 20 to 24 nt paired to their exact reverse complement |
| Genuine seed sites | 340 | Canonical sites located in GC-rich random sequence, with the surrounding window |
| Non-site controls | 100 | Human miRNAs paired to random sequence of matched length |

### S3.2 Statistical calibration, full results

| Quantity | Value | Expectation |
|---|---|---|
| Trials | 300 | not applicable |
| Replicates per trial | 199 | not applicable |
| miRNAs tested, seed-collapsed | 120 | not applicable |
| Mean p | 0.543 | 0.500 |
| P(p ≤ 0.05) | 0.033 | ≤ 0.050 |
| P(p ≤ 0.10) | 0.057 | ≤ 0.100 |
| Maximum excess over nominal | −0.0067 | ≤ 0 |
| Kolmogorov–Smirnov D | 0.079 | not the applicable criterion, see below |
| Validity, P(p ≤ α) ≤ α for all α | satisfied | required |

The Kolmogorov–Smirnov statistic tests exact uniformity, which a permutation test on an integer-valued statistic cannot satisfy: the p value distribution is atomic and the (r + 1)/(R + 1) correction shifts it upward. The applicable criterion for a significance test is validity, which holds, with the deviation in the conservative direction.

### S3.3 Discrimination benchmark, dataset provenance

| Dataset | Method | Positives | Total pairs | Source |
|---|---|---|---|---|
| AGO2_CLASH_Hejret2023_test | CLASH | 495 | 965 | Hejret et al. [35] |
| AGO2_eCLIP_Klimentova2022_test | chimeric eCLIP | 477 | 954 | Klimentova et al. [37] |
| AGO2_eCLIP_Manakov2022_leftout | chimeric eCLIP | 10,027 | 20,054 | Manakov et al. [36] |

All splits were obtained from the miRBench compilation [34], Zenodo record 14501607, under CC BY 4.0. Only held-out test and left-out splits were used.

### S3.4 Architecture class distribution in the CLASH dataset

| Class | Positives | Negatives |
|---|---|---|
| seed with three prime supplementary | 96 | 12 |
| seed-only | 89 | 22 |
| centered | 11 | 3 |
| compound, partial seed with three prime | 6 | 0 |
| three prime only | 4 | 0 |
| three prime compensatory | 2 | 1 |
| extensive, slicing-like | 2 | 0 |
| marginal | 285 | 432 |

### S3.5 Architecture class distribution in the Klimentova chimeric eCLIP dataset

| Class | Positives | Negatives |
|---|---|---|
| seed with three prime supplementary | 130 | 20 |
| seed-only | 74 | 16 |
| centered | 5 | 2 |
| three prime only | 4 | 1 |
| compound, partial seed with three prime | 1 | 1 |
| three prime compensatory | 1 | 0 |
| extensive, slicing-like | 1 | 0 |
| marginal | 261 | 437 |

---

## S4. Reproduction instructions

All results in the main text are reproducible from the repository at https://github.com/cukierrro/MHV at version 2.1.0.

```
git clone https://github.com/cukierrro/MHV.git
cd MHV
npm install
npm test                                  # 65 unit tests, including Table 1
npm run build                             # produces dist/index.html

# Benchmarks B1 to B4
npx tsx bench/benchmark.ts                # stage 1: pairs, v1 regression, calibration, power
python3 bench/vienna.py                   # stage 2: independent reference, optional
python3 bench/report.py                   # stage 3: statistics, figures, report

# Benchmarks B5 and B6
bash bench/data/fetch.sh                  # retrieves miRBench from Zenodo
npx tsx bench/experimental.ts
python3 bench/experimental_report.py
```

The random seed is fixed inside `bench/benchmark.ts`. The optional reference implementation requires `pip install ViennaRNA`; if it is absent the benchmark completes without the external comparison. ViennaRNA is not a dependency of the software itself and is not redistributed.

Benchmark datasets are not redistributed in the repository. They are retrieved from their published Zenodo record by `bench/data/fetch.sh`, which records the citation alongside.

---

## S5. Test inventory

The implementation is covered by 65 unit tests. Those that verify a published value or an invariant are listed below.

| Test | Asserts |
|---|---|
| Parameter symmetry | ΔG and ΔH of every stack equal those of its 180 degree rotation, across all 36 entries |
| Parameter spot checks | Three values against the published tables, including two that were incorrect in version 1.0 |
| NNDB worked example 1 | Self-complementary duplex 5′-AGCGCU-3′: ΔG°₃₇ = −7.94, ΔH° = −50.31 |
| NNDB worked example 2 | Duplex 5′-GCACG-3′ over 3′-CGUGC-5′: ΔG°₃₇ = −6.04, ΔH° = −43.75 |
| Version 1.0 regression | A perfectly complementary 22-mer yields ΔG < −30 kcal/mol |
| Strand symmetry | duplexMFE(a, b) equals duplexMFE(b, a) |
| Mismatch penalisation | A central three-nucleotide mismatch raises ΔG by more than 3 kcal/mol |
| Dinucleotide shuffling | Dinucleotide counts preserved exactly across 25 independent shuffles |
| Synonymous recoding | The encoded polypeptide is invariant across 30 independent recodings |
| Determinism | Identical seed yields identical output |
| Empirical p value | Uses the (r + 1)/(R + 1) correction and is strictly positive |
| Benjamini–Hochberg | Monotone and bounded by 1 |
| Non-canonical discovery | A centered site with no seed match is found, and is not found by seed search |
| Architecture coverage | Every miRNA position falls in exactly one region |
| Energy decomposition | Region shares plus helix terms reconstruct the reported ΔG to within 0.02 kcal/mol |
| Three prime tiers | Boundaries at 10 and 13 nucleotides follow the published affinities |
| Central pairing warning | A fully complementary duplex raises the destabilisation caveat |
| Duplex geometry | Paired C1′ atoms 10.4 Å apart; rise 2.81 Å per base pair; phosphates at greater radius than bases |
| Stoichiometry thresholds | Below-threshold and above-threshold verdicts follow the published values |
| Bundled database | 5,826 sequences across four organisms, with the −3p and −5p arms of miR-143 carrying different seeds |

---

## S6. Supplementary figures

![](figures/FigureS1_calibration.png)

**Figure S1. Calibration of the empirical p value.** Distribution of p values obtained when the query sequence is itself drawn from the null hypothesis, across 300 trials of 199 replicates against 120 seed-collapsed miRNAs. Left, histogram against the uniform expectation. Right, empirical cumulative distribution against the nominal value.

![](figures/FigureS2_power.png)

**Figure S2. Detection power.** Detection rate at p ≤ 0.05 as a function of the number of implanted 8mer sites in 1,000 nucleotides of random sequence, over 60 trials per condition. The lower dashed line indicates the nominal false-positive rate of 5% and the upper dotted line indicates 80% power.

---

Reference numbers correspond to the reference list of the main manuscript.
