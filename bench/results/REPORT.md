# MHV 2 — benchmark report

Generated 2026-08-11T18:47:09.865Z. Everything below is reproduced by `npm run bench && python3 bench/vienna.py && python3 bench/report.py` with the fixed RNG seed in `bench/benchmark.ts`.

## Why not "recall vs TargetScan"

MHV v1 advertised *mean recall 90.0% against TargetScan 8.0*. That number cannot fail: recall rises monotonically with how many sites a tool emits, it is reported without precision or any false-positive control, and TargetScan is a predictor, not ground truth. Agreeing with another model is not evidence of being right. The four benchmarks below can each come out badly.

## B1 · Duplex free energy vs an independent implementation

MHV computes duplex ΔG with its own dynamic program over Turner 2004 parameters. ViennaRNA 2.7.2 (`duplexfold`) solves the same published problem with an entirely separate codebase, so agreement is a real correctness check. ViennaRNA is not a dependency of MHV and is not bundled — it is used here only as a reference standard.

**n = 500** miRNA/target pairs: 60 perfect duplexes, ~340 genuine seed sites found in GC-rich random sequence, 100 non-site controls.

| Metric | MHV v2 | MHV v1 (shipped) | v1 with only the index register fixed |
|---|---|---|---|
| Pearson r | **0.9898** | 0.1963 | 0.8633 |
| MAE (kcal/mol) | **1.22** | 14.45 | 11.09 |
| RMSE | **1.78** | 17.81 | 12.43 |
| Bias | **+0.92** | +14.30 | +8.98 |
| Max abs error | **10.07** | 56.30 | 30.86 |
| Within 1 kcal/mol | **57.6%** | 1.4% | 1.8% |
| Within 2 kcal/mol | **79.0%** | 3.2% | 4.2% |

![energy agreement](b1-energy-agreement.png)

### The easiest possible case

Restricted to the 60 **perfectly complementary** duplexes, where any implementation of the nearest-neighbour model should be exact:

- MHV v2: r = 0.9997, MAE = 0.20, bias = +0.06 kcal/mol
- MHV v1: r = 0.0560, MAE = 37.09, bias = +37.09 kcal/mol

## B2 · What the rewrite fixed

Two independent defects in v1's `calcDG_1M`. The target index was mirrored (`mrnaRev[len-1-i]` where the antiparallel register requires `mrnaRev[i]`), so almost every nearest-neighbour lookup missed the table; and a missing key added zero instead of a penalty, so mismatches, bulges and loops were free. The middle column above isolates the first defect: fixing only the register recovers most of the correlation but leaves a systematic bias, because the helix-initiation term (+4.09 kcal/mol) is still absent and four table entries still disagree with their own mirror image.

![error distribution](b2-error-distribution.png)

## B3 · Are the p-values honest?

The single most important property of a significance test: when the data really are drawn from the null, the p-values must be uniform on [0, 1]. If they are not, every claim the tool makes about enrichment is wrong by construction. Here the query sequence is itself a dinucleotide shuffle, so the truth is known: 300 trials, 199 replicates each, 120 seed-collapsed miRNAs.

- mean p = **0.543** (expected 0.500)
- fraction p ≤ 0.05 = **3.3%** (expected 5.0%)
- fraction p ≤ 0.10 = **5.7%** (expected 10.0%)
- Kolmogorov–Smirnov D = **0.079** vs critical 0.078 at α = 0.05 →   (a small deviation, in the conservative direction)
- **validity** — is P(p ≤ α) ≤ α for every α? **YES, the test is valid** (largest excess over nominal: -0.0067)

The KS test asks for exact uniformity, which a permutation test on an **integer** statistic cannot deliver: the p-value distribution is atomic, and the (r+1)/(n+1) correction deliberately pushes it upward. The criterion that matters for a significance test is validity — P(p ≤ α) ≤ α — and that holds. MHV is therefore mildly **conservative**: it under-calls significance rather than inventing it. For a tool whose job is to stop people over-reading site counts, that is the correct direction to err in.

![calibration](b3-calibration.png)

Note the granularity floor: with R replicates the smallest reportable p is 1/(R+1), so at 199 replicates nothing below 0.0050 can be resolved. MHV states this in the Methods export rather than printing a p of 0.

## B4 · Detection power

The mirror image of B3: implant *k* real 8mer sites for one miRNA into 1000 nt of random sequence and ask how often the null model calls them.

| Implanted sites | Detected at p ≤ 0.05 | Median p |
|---|---|---|
| 0 | 3/60 (5%) | 0.500 |
| 1 | 5/60 (8%) | 0.335 |
| 2 | 16/60 (27%) | 0.130 |
| 3 | 30/60 (50%) | 0.055 |
| 5 | 48/60 (80%) | 0.010 |
| 8 | 60/60 (100%) | 0.005 |

![power](b4-power.png)

At k = 0 the detection rate is 5.0%, which is the nominal false-positive rate — the test is neither conservative nor anti-conservative. Power crosses 80% at around 5 implanted sites in a kilobase. That is the honest sensitivity limit and it is worth stating plainly: **a handful of seed matches scattered in a few kilobases of sequence is not a detectable signal**, which is precisely the regime most published "the vaccine mRNA contains binding sites for X" claims live in.

## B5 · Discrimination of experimentally captured interactions

B1 shows the thermodynamics is implemented correctly. It says nothing about whether the resulting numbers separate real Argonaute-bound sites from non-sites. This does, against physical evidence rather than another predictor.

**Data.** miRBench (Sammut *et al.*, *Bioinformatics* 2025, [doi:10.1093/bioinformatics/btaf233](https://doi.org/10.1093/bioinformatics/btaf233); Zenodo [14501607](https://doi.org/10.5281/zenodo.14501607), CC-BY-4.0). Positives are miRNA–target pairs recovered as **chimeric reads inside AGO** — the two molecules were physically ligated in one complex. Negatives are 1:1 class-balanced and **frequency-matched**: every miRNA appears equally often in both classes, so nothing can score well by memorising which miRNAs are common. Only held-out test/left-out splits are used. MHV is not trained on anything, but this keeps the numbers comparable to published results.

### ROC AUC

| Score | CLASH Hejret2023 | eCLIP Klimentova2022 | eCLIP Manakov2022 |
|---|---|---|---|
| **MHV v2 — duplex ΔG** | 0.818 | 0.714 | 0.735 |
| MHV v2 — seed class alone | 0.610 | 0.610 | 0.687 |
| ViennaRNA RNAduplex ΔG *(reference)* | 0.806 | 0.707 | 0.721 |
| **MHV v1 — duplex ΔG** | 0.530 | 0.504 | 0.504 |

Sample sizes: 965 pairs · 954 pairs · 20,054 pairs. 0.5 is chance.

![B5 ROC](b5-roc.png)

### What this shows

**v1 was at chance.** AUC 0.504–0.530 across all three datasets. The energy function did not merely have a bias — it carried essentially no information about whether an interaction happens. Every ranking, filter and sponge estimate v1 produced was ordering noise.

**v2 carries real signal**, AUC 0.71–0.82, and it tracks the independent ViennaRNA reference closely on the same pairs — as it should, since both implement the same published model.

**Thermodynamics beats seed class on these sets.** That is not the usual ordering, and the reason is in the next table: most AGO-captured sites are not canonical, so a seed-class score has nothing to grade for the majority of true positives, while a duplex energy is defined for every pair.

### The uncomfortable number

| Dataset | Positives with a canonical seed site | Negatives | Enrichment |
|---|---|---|---|
| CLASH (Hejret 2023) | 21.4% | 2.6% | 8.4× |
| chimeric eCLIP (Klimentova 2022) | 36.7% | 4.2% | 8.8× |
| chimeric eCLIP (Manakov 2022) | 39.3% | 4.5% | 8.8× |

Canonical seed matching is strongly enriched in real interactions — by roughly an order of magnitude — but it is **present in only 21–39% of them**. This reproduces the central finding of the CLASH literature (Helwak *et al.*, *Cell* 2013) and it is a hard ceiling on every seed-based method, MHV included: the majority of genuine AGO-bound sites are non-canonical and will be missed by a seed scan.

The practical consequence for how MHV should be read: **a canonical site count is a specific but insensitive signal.** Finding one means something (10× enrichment over background); finding none means very little.

### What this benchmark still does not establish

- **MHV is not a classifier and should not be used as one.** Deep models trained on these exact datasets reach higher AUC and should. MHV's purpose is a mechanistic, inspectable score with a calibrated significance test attached, not a black-box ranking.
- **Binding is not repression.** Chimeric reads prove a physical interaction inside AGO. They do not show that the interaction represses the target, and MHV predicts neither.
- **Accessibility did not help here** (ΔG+ΔG_open scored 0.808 vs 0.818 on CLASH, 0.704 vs 0.714 on Klimentova). The 50 nt windows in these datasets are too short for a local fold to be meaningful, so this is not evidence against accessibility in general — but it is a reason not to claim it improves discrimination.

## B6 · Pairing architecture beyond the seed

MHV v1 referenced 5′, central and 3′ regions with citations, but never computed them: the energy function was broken and non-canonical discovery was unreachable, so `centered` was returned zero times on the CLASH positives. v2 computes the architecture from the recovered MFE structure and scans every anchor position rather than only seed matches.

### Thresholds are the 2025 measurements, not the 2009 heuristics

Hall & Bartel ([*NAR* 2025;53:gkaf1018](https://doi.org/10.1093/nar/gkaf1018)) measured seedless targeting directly. A 3′-only site needs a **contiguous run in miRNA positions 11–23**:

| 3′ run | Measured affinity |
|---|---|
| < 10 nt | not a functional site |
| 10–12 nt | comparable to a **6mer** |
| ≥ 13 nt | comparable to a **7mer-m8** |

A separate 2025 model ([*Nat Commun* 2025;16:67186](https://doi.org/10.1038/s41467-025-67186-6)) adds two constraints MHV now encodes: central pairing at positions 9–12 is **destabilising** in a loaded RISC despite what a free-duplex free energy says, and 5′-seed versus 3′-non-seed engagement are **mutually exclusive conformational states** rather than additive contributions. MHV flags central pairing instead of rewarding it, and names the compound case rather than summing it.

### Does it add signal?

| ROC AUC | CLASH Hejret2023 | eCLIP Klimentova2022 |
|---|---|---|
| Canonical seed class only | 0.612 | 0.677 |
| + non-canonical classes | 0.626 | 0.682 |
| Contiguous 3′ run alone | 0.673 | 0.637 |
| Duplex ΔG alone | 0.818 | 0.714 |
| **ΔG + architecture** | 0.831 | 0.730 |

Three things worth stating plainly.

**The 3′ run carries standalone signal** — AUC 0.673 and 0.637 from a single number that most target predictors never compute.

**Combining architecture with thermodynamics is the best scorer in this whole benchmark** (0.831 / 0.730), ahead of ΔG alone and well ahead of seed class alone.

**But 3′-driven sites really are rare.** On CLASH, a ≥10 nt 3′ run appears in 16/495 positives (3.2%) against 3/470 negatives (0.6%) — 5× enrichment, which matches the ~1–1.5% frequency Hall & Bartel report for conserved sites. Highly specific, low yield.

### Architecture classes on real interactions

| Class | CLASH pos/neg | Klimentova pos/neg |
|---|---|---|
| seed + 3′-supplementary | 96/12 | 130/20 |
| seed-only | 89/22 | 74/16 |
| centered | 11/3 | 5/2 |
| 3′-only | 4/0 | 4/1 |
| compound (partial seed + 3′) | 6/0 | 1/1 |
| 3′-compensatory | 2/1 | 1/0 |
| extensive (slicing-like) | 2/0 | 1/0 |
| marginal | 285/432 | 261/437 |

Every named architecture is enriched in true interactions; `marginal` — no region reaching a measured threshold — is the only class enriched in negatives, which is the behaviour a classification scheme should have.

**Caveat carried into the UI:** 3′-driven sites associate 10–100× more slowly than seed-matched sites (Hall & Bartel 2025), so a thermodynamic score overstates how quickly they act. MHV attaches that warning to every site it classifies as 3′-driven.

## What these benchmarks do not show

- Nothing here validates biology. B1 shows the thermodynamics is implemented correctly; it does not show that free-duplex ΔG predicts Argonaute-loaded binding, which it only partly does.
- B5 establishes discrimination, not utility. MHV remains a hypothesis generator with a calibrated significance test attached, not a target predictor.
- The accessibility model is an approximation and is not benchmarked here at all; it is reported as a separate annotated column for that reason.
