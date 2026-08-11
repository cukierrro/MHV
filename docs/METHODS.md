# MHV 2 — methods reference

Complete specification of every model in the tool, including what each one omits.
Written so that a reviewer can check the implementation against the primary
literature without reading the source.

- [Site definition](#site-definition)
- [Duplex thermodynamics](#duplex-thermodynamics)
- [Accessibility](#accessibility)
- [Null models](#null-models)
- [Statistics](#statistics)
- [ceRNA stoichiometry](#cerna-stoichiometry)
- [3D geometry](#3d-geometry)
- [Numerical reproducibility](#numerical-reproducibility)
- [References](#references)

---

## Site definition

A site is anchored by `a1`, the index in the target facing miRNA position 1.
Because the duplex is antiparallel, miRNA position *k* (1-based) faces target
index `a1 − (k − 1)`. Every other coordinate is derived from that single anchor.

This is a deliberate design choice. MHV v1 computed the register independently in
`classifySeedSite` and in `calcDG_1M`, and the two disagreed; deriving everything
from one anchor makes that class of bug unrepresentable.

### Classification

Let *m*(k) be true when miRNA position *k* forms a Watson–Crick pair (or a G:U
wobble, if wobbles are permitted).

| Class | Condition |
|---|---|
| **8mer** | m(2..7) ∧ m(8) ∧ target[a1] = A |
| **7mer-m8** | m(2..7) ∧ m(8) ∧ target[a1] ≠ A |
| **7mer-A1** | m(2..7) ∧ ¬m(8) ∧ target[a1] = A |
| **6mer** | m(2..7) ∧ ¬m(8) ∧ target[a1] ≠ A |
| **offset-6mer** | m(3..8) ∧ ¬m(2..7) |
| **centered** | ≥ 11 contiguous WC pairs over positions 4–15 |
| **3′-compensatory** | ≥ 3 WC pairs over positions 13–16 with ≥ 4 seed pairs |

Following Bartel (*Cell* 2009) and Shin *et al.* (*Mol Cell* 2010) for centered
sites. 3′ supplementary pairing is scored over positions 13–16 (Grimson *et al.*,
*Mol Cell* 2007) and reported as a flag rather than folded into the class.

Site discovery uses an exact string search for the reverse complement of miRNA
positions 2–7, then classifies each hit. This is exhaustive for canonical
classes; non-canonical classes are only detected at anchors that already carry a
6mer core, which is a deliberate speed/coverage trade-off and is stated in the
Methods export.

### Non-canonical discovery

Canonical discovery searches for the reverse complement of miRNA positions 2–7.
That cannot find a site whose defining property is the *absence* of a canonical
seed, which is why v1's advertised `centered` class was returned zero times.
With `nonCanonical` enabled, every anchor position is classified instead, adding:

| Class | Definition | Source |
|---|---|---|
| centered | ≥ 11 contiguous WC over positions 4–15, no canonical seed | Shin 2010 |
| nucleation-bulge | seed pairing interrupted by one bulged target nucleotide | Chi 2012 |
| 3′-compensatory | imperfect seed rescued by extensive 3′ pairing | Bartel 2009 |

Cost is O(target × miRNA) rather than a substring search, so it is opt-in. The
null model uses the same setting as the observation; otherwise the comparison
would be meaningless.

---

## Pairing architecture

Regions, 1-based miRNA positions:

| Region | Positions | Role |
|---|---|---|
| A1 anchor | 1 | not base-paired; an A opposite it is read out by the MID pocket |
| Seed | 2–8 | nucleation, pre-organised as A-form by AGO |
| Central | 9–12 | **destabilising** — AGO2's central cleft cannot accommodate a continuous helix |
| 3′ supplementary | 13–16 | improves efficacy when the seed is matched |
| 3′ tail | 17–end | compensatory arm |

**The contiguous 3′ run** is computed over positions **11–23** with the tiers
measured by Hall & Bartel (*NAR* 2025;53:gkaf1018):

| Run | Measured affinity |
|---|---|
| < 10 nt | not a functional site |
| 10–12 nt | comparable to a 6mer |
| ≥ 13 nt | comparable to a 7mer-m8 |

A partial seed of 3–5 nt substantially boosts a 3′ site (compound architecture),
optimally at an offset of +2 to +4 nt between the paired blocks. Position 9 is
typically unpaired in these sites.

**Two corrections MHV encodes that a free-duplex energy model gets wrong.**
Central pairing is *rewarded* by any nearest-neighbour model and *penalised* by
AGO geometry, so MHV flags it and states that the reported ΔG is an overestimate
for such sites. And 5′-seed versus 3′-non-seed engagement are mutually exclusive
conformational states, not additive contributions (*Nat Commun* 2025;16:67186),
because the miRNA 3′ end must first release from PAZ — so the compound case is
named rather than summed.

**Two caveats attached to every 3′-driven call.** These sites are rare, about
1–1.5% of conserved sites (median 0.6% per miRNA), and they associate 10–100×
more slowly than seed-matched sites, so a thermodynamic score overstates how
quickly they act.

Energy decomposition assigns each nearest-neighbour stack to the region of its
5′-most miRNA position; initiation, terminal and loop terms are reported on a
separate line rather than smeared across regions. A test asserts that the region
shares plus the helix line reconstruct the reported ΔG.

---

## Duplex thermodynamics

### Model

An intermolecular minimum-free-energy fold — the same problem RNAduplex solves.
Dynamic program over pairs (i, j) where miRNA position *i* pairs target position
*j*:

```
E[i][j] = min(
    terminal(i,j) + endBonus(i,j),                       // innermost pair
    min over (k,l)  loop(i,j,k,l) + E[k][l]              // stack / bulge / internal loop
)

ΔG = min over (i,j)  helixInit + terminal(i,j) + endBonus(i,j) + E[i][j]
```

Internal loops are bounded at 20 unpaired nucleotides in total. The recursion is
symmetric in the two strands: `duplexMFE(a, b)` and `duplexMFE(b, a)` return the
same energy, asserted by a test.

### Parameters

| Term | Value | Source |
|---|---|---|
| Helix initiation | ΔG°37 = +4.09, ΔH° = +3.61 kcal/mol | Turner 2004 / NNDB |
| Terminal AU/GU penalty (per end) | ΔG°37 = +0.45, ΔH° = +3.72 | Turner 2004 / NNDB |
| Watson–Crick stacks (10 unique) | 2-decimal values | Xia *et al.* 1998 |
| G:U stacks | NNDB tables | Turner 2004 / Chen *et al.* 2012 |
| Bulge initiation, n = 1..6 | 3.8, 2.8, 3.2, 3.6, 4.0, 4.4 | Turner 2004 |
| Internal loop initiation, n = 4..30 | 1.7 … 3.7 | Turner 2004 |
| Loop extrapolation, n > table | ΔG(n) = ΔG(nmax) + 1.75·RT·ln(n/nmax) | Turner 2004 |
| Internal loop asymmetry | 0.6 per unit, capped at 3.0 | Turner 2004 |
| AU/GU loop closure | +0.7 per closing pair | Turner 2004 |
| First-mismatch bonus | GA −1.2, UU −0.7 | Turner 2004 |
| Terminal mismatch (both strands flank) | −1.1 | averaged, see below |
| Dangling end (one strand flanks) | −0.45 | averaged, see below |

Single-nucleotide bulges retain the stack across the bulge and incur no terminal
AU penalty, per Turner.

### The symmetry invariant

A nearest-neighbour stack and its 180° rotation are the same physical object:

```
ΔG(5′XY3′/3′WZ5′) ≡ ΔG(5′ZW3′/3′YX5′)
```

The table therefore **declares half the stacks** and generates the mirrors
programmatically. `test/thermo.test.ts` asserts the invariant across all 36
entries.

This is not decoration. MHV v1 hand-typed both halves, and four entries
disagreed with their own mirror image — `UG/AC`, `AG/UC`, `CG/GC`, `GC/CG`, by up
to 4.44 kcal/mol in ΔH — so the same duplex gave a different energy depending on
which strand the caller passed first.

### What is not modelled

- Coaxial stacking
- Full 4×4×6 terminal-mismatch and dangling-end tables (two averaged constants
  are used instead; without them MHV ran +2.5 kcal/mol too weak against
  ViennaRNA, with them the bias is +0.9)
- Tabulated 1×1, 1×2 and 2×2 internal loops
- Special hairpin loops
- Loop enthalpies — ΔH sums stack and initiation terms only, and is used solely
  for the optional salt correction

### Validation

Reproduces both worked examples published in the NNDB to 2 decimal places:

| Duplex | Published | MHV |
|---|---|---|
| 5′-AGCGCU-3′ (self-complementary) | ΔG°37 = −7.94, ΔH° = −50.31 | identical |
| 5′-GCACG-3′/3′-CGUGC-5′ | ΔG°37 = −6.04, ΔH° = −43.75 | identical |

Against ViennaRNA `RNAduplex` over 500 miRNA/target pairs: **r = 0.990, MAE 1.22
kcal/mol**; restricted to perfectly complementary duplexes, **r = 0.9997, MAE
0.20**. Full report in [`bench/results/REPORT.md`](../bench/results/REPORT.md).

### Salt

Default output is at the Turner 1 M Na⁺ standard state, as RNAduplex and
RNAstructure report. The optional adjustment implements Owczarzy *et al.* (2008)
through the 1/T<sub>m</sub> relation:

```
1/Tm(Na) = 1/Tm(1M) + c    ⟹    ΔS(Na) = ΔS(1M) + ΔH·c
                            ⟹    ΔG(Na) = ΔG(1M) − T·ΔH·c
c = (4.29·fGC − 3.95)×10⁻⁵·ln[Na⁺] + 9.40×10⁻⁶·(ln[Na⁺])²
```

Strand concentration cancels, so none is required. **This parameterisation was
fitted to DNA duplexes.** RNA:RNA duplexes have a related but not identical salt
dependence, so it is an approximation, it is off by default, and it is reported
in its own column.

> MHV v1 cited Owczarzy while applying `(0.324·fGC − 0.468)·ln[Na] + 0.133·ln²[Na]`
> directly to ΔG — neither his coefficients nor his functional form.

---

## Accessibility

ΔG<sub>open</sub> is defined as RNAup defines it:

```
ΔG_open = MFE(sequence with the site constrained single-stranded) − MFE(sequence)
```

computed in a ±40 nt window, so it is ≥ 0 and represents the work needed to
expose the site. The fold is a Zuker minimum-free-energy algorithm with hairpins,
stacks, bulges, internal loops and a linear multiloop model
(closing +9.3, per-branch −0.9, per-unpaired 0.0, ViennaRNA `rna_turner2004.par`
ML parameters).

**Omitted:** dangling ends, coaxial stacking, special hairpin loops, tabulated
1×1/1×2/2×2 internal loops, terminal-mismatch tables.

This is an approximation of ViennaRNA and RNAstructure, not a replacement. It is
reported as a separate annotated column and is added to ΔG only in the explicitly
labelled ΔG<sub>total</sub>. It is not benchmarked, and the Methods export says so.

---

## Null models

### Mononucleotide shuffle

Fisher–Yates permutation. Preserves base composition exactly.

### Dinucleotide shuffle

Altschul–Erikson algorithm: a random Eulerian walk over the dinucleotide graph,
built by choosing a random last-edge spanning tree rooted at the terminal symbol,
shuffling the remaining edges at each vertex, and traversing. Preserves both
mononucleotide and dinucleotide composition **exactly** — asserted by a test over
25 independent shuffles.

### Synonymous recoding

Each codon is replaced by a synonymous codon sampled in proportion to human codon
usage (Codon Usage Database, *Homo sapiens*). The start codon and the stop codon
are held fixed. Every replicate encodes **exactly the same polypeptide**, verified
by translation in a test.

This is the null that makes the question sharp for a coding sequence:

> Of all nucleotide sequences that could encode this protein, is the one that was
> chosen unusual in its miRNA binding-site content?

Uniform sampling over synonymous codons is available as an alternative weighting.

---

## Statistics

**Empirical p-value**, one-sided, with the standard correction:

```
p = (#{null ≥ observed} + 1) / (R + 1)
```

The +1 guarantees p > 0 and gives a valid test; the floor is 1/(R+1), which the
tool reports rather than printing 0.

**z-score** against the null mean and standard deviation, reported alongside p
because with a discrete statistic the two can disagree in the tail.

**Multiple testing** across miRNAs by Benjamini–Hochberg step-up; q-values are
shown in their own column and the UI highlights q ≤ 0.1, not p ≤ 0.05.

**Seed-family collapsing.** miRNAs sharing seed positions 2–8 are reduced to one
representative before testing. Family members recognise an identical motif, so
testing each separately is pseudo-replication: it inflates the site count and the
multiple-testing burden while adding no information.

### Calibration

Validated empirically. Feeding the tool sequences drawn from the null itself
(300 trials × 199 replicates, 120 seed-collapsed miRNAs):

- mean p = 0.543 (uniform expectation 0.500)
- P(p ≤ 0.05) = 3.3%, P(p ≤ 0.10) = 5.7%
- **validity holds**: P(p ≤ α) ≤ α at every α

The distribution is not exactly uniform, and cannot be: the test statistic is an
integer site count, so the p-value distribution is atomic, and the (r+1)/(n+1)
correction pushes it upward. The criterion that matters for a significance test
is validity, and the deviation is in the **conservative** direction — MHV
under-calls significance rather than inventing it.

### Discrimination against experimental data

Scored against miRBench held-out splits (Sammut *et al.*, *Bioinformatics* 2025;
Zenodo 14501607, CC-BY-4.0), in which positives are miRNA–target pairs recovered
as chimeric reads inside Argonaute and negatives are frequency-matched per miRNA:

| ROC AUC | CLASH Hejret2023 | eCLIP Klimentova2022 | eCLIP Manakov2022 |
|---|---|---|---|
| MHV v2 duplex ΔG | 0.818 | 0.714 | 0.735 |
| MHV v2 seed class alone | 0.610 | 0.610 | 0.687 |
| ViennaRNA RNAduplex (reference) | 0.806 | 0.707 | 0.721 |
| MHV v1 duplex ΔG | 0.530 | 0.504 | 0.504 |

Canonical seed sites occur in 21–39% of positives against 2.6–4.5% of negatives —
about tenfold enrichment, but low sensitivity, reproducing the CLASH result that
most AGO-bound sites are non-canonical. Adding ΔG_open did not improve
discrimination on these 50 nt windows (0.808 vs 0.818; 0.704 vs 0.714), which is
reported rather than omitted.

MHV is a mechanistic scorer, not a trained classifier; deep models fitted to these
datasets score higher and should.

### Power

With one miRNA's 8mer sites implanted in 1000 nt of random sequence:

| Implanted | Detected at p ≤ 0.05 |
|---|---|
| 0 | 5.0% (= nominal α) |
| 1 | 8% |
| 2 | 27% |
| 3 | 50% |
| 5 | 80% |
| 8 | 100% |

**A handful of seed matches scattered across a few kilobases is not a detectable
signal.** That is the sensitivity limit, and it is worth knowing before designing
a study around one.

---

## ceRNA stoichiometry

Single-site competitive equilibrium in copy-number space:

```
free + free·S/(Kd + free) = total
⟹ free² + (Kd + S − total)·free − total·Kd = 0
```

where *S* is added sites per cell and *Kd* is converted from the site ensemble's
mean association constant, Kd[copies] = (1/⟨Ka⟩)·N_A·V.

The output that matters is not the occupancy but the comparison against the
**measured** derepression thresholds of Denzler *et al.* (*Mol Cell* 2016):

| System | Added sites per cell for detectable derepression |
|---|---|
| mouse ESC (miR-293, miR-92, miR-294, miR-16) | 0.9–2.8 × 10⁴ |
| primary hepatocyte (miR-122, let-7) | > 2.1 × 10⁵ |

Both exceed the copy number of the miRNA itself. MHV reports the required
competitor copy number explicitly, because that is the quantity an experiment can
measure.

**Not modelled:** RISC loading kinetics, miRNA and target turnover, subcellular
compartmentalisation, tissue-specific miRNA abundance.

---

## 3D geometry

Fibre-idealised A-RNA (Arnott *et al.* 1972; Saenger 1984):

| Parameter | Value |
|---|---|
| Helical twist | 32.7° (11 bp per turn) |
| Rise | 2.81 Å |
| Base-pair inclination | 15.8° |
| Displacement from the helix axis | 4.4 Å |
| C1′–C1′ separation | 10.4 Å |

One nucleotide template is defined in the base-pair frame. The partner
nucleotide is **generated** by the two-fold rotation about the pseudo-dyad,
(x, y, z) → (−x, y, −z), rather than typed out separately, which guarantees the
strands are antiparallel and the duplex symmetric — the same reasoning as the
nearest-neighbour table.

Base and sugar rings are constructed procedurally as planar regular polygons at
standard bond lengths. This is **idealised geometry, not a refined nucleotide
library**, and the structure is not energy-minimised. Loops and bulges are
extruded backbone, not predicted conformations.

Geometry is asserted by tests: C1′–C1′ within 0.3 Å of 10.4, rise within 0.35 Å
of 2.81 per step, phosphates at greater radius than bases.

---

## Numerical reproducibility

- All randomness comes from a seeded mulberry32 PRNG. `Date.now()` and
  `Math.random()` are not used in any analysis path.
- The RNG seed is a user-visible input, recorded in the Methods text and the JSON
  export.
- Identical inputs plus identical seed produce byte-identical output, asserted by
  a test.
- The exported JSON contains the input sequence, every parameter, the seed, all
  sites and the full null distribution, so a run is reproducible from the
  supplementary file alone.

---

## References

**Target recognition**

- Bartel DP. MicroRNAs: target recognition and regulatory functions. *Cell.* 2009;136(2):215–33.
- Bartel DP. Metazoan MicroRNAs. *Cell.* 2018;173(1):20–51.
- Grimson A, Farh KK, Johnston WK, et al. MicroRNA targeting specificity in mammals: determinants beyond seed pairing. *Mol Cell.* 2007;27(1):91–105.
- Shin C, Nam JW, Farh KK, et al. Expanding the microRNA targeting code: functional sites with centered pairing. *Mol Cell.* 2010;38(6):789–802.
- Agarwal V, Bell GW, Nam JW, Bartel DP. Predicting effective microRNA target sites in mammalian mRNAs. *eLife.* 2015;4:e05005.
- Helwak A, Kudla G, Dudnakova T, Tollervey D. Mapping the human miRNA interactome by CLASH reveals frequent noncanonical binding. *Cell.* 2013;153(3):654–65.

**Thermodynamics**

- Xia T, SantaLucia J Jr, Burkard ME, et al. Thermodynamic parameters for an expanded nearest-neighbor model for formation of RNA duplexes with Watson-Crick base pairs. *Biochemistry.* 1998;37(42):14719–35.
- Mathews DH, Disney MD, Childs JL, et al. Incorporating chemical modification constraints into a dynamic programming algorithm for prediction of RNA secondary structure. *PNAS.* 2004;101(19):7287–92.
- Chen JL, Dishler AL, Kennedy SD, et al. Testing the nearest neighbor model for canonical RNA base pairs: revision of GU parameters. *Biochemistry.* 2012;51(16):3508–22.
- Turner DH, Mathews DH. NNDB: the nearest neighbor parameter database. *Nucleic Acids Res.* 2010;38:D280–2.
- Owczarzy R, Moreira BG, You Y, et al. Predicting stability of DNA duplexes in solutions containing magnesium and monovalent cations. *Biochemistry.* 2008;47(19):5336–53.
- Zuker M. Mfold web server for nucleic acid folding and hybridization prediction. *Nucleic Acids Res.* 2003;31(13):3406–15.
- Mückstein U, Tafer H, Hackermüller J, et al. Thermodynamics of RNA-RNA binding. *Bioinformatics.* 2006;22(10):1177–82.
- Lorenz R, Bernhart SH, Höner zu Siederdissen C, et al. ViennaRNA Package 2.0. *Algorithms Mol Biol.* 2011;6:26. *(benchmark reference only — not a dependency)*

**ceRNA and stoichiometry**

- Denzler R, Agarwal V, Stefano J, Bartel DP, Stoffel M. Assessing the ceRNA hypothesis with quantitative measurements of miRNA and target abundance. *Mol Cell.* 2014;54(5):766–76.
- Denzler R, McGeary SE, Title AC, et al. Impact of microRNA levels, target-site complementarity, and cooperativity on competing endogenous RNA-regulated gene expression. *Mol Cell.* 2016;64(3):565–79.
- Ebert MS, Neilson JR, Sharp PA. MicroRNA sponges: competitive inhibitors of small RNAs in mammalian cells. *Nat Methods.* 2007;4(9):721–6.

**Sequence and statistics**

- Kozomara A, Birgaoanu M, Griffiths-Jones S. miRBase: from microRNA sequences to function. *Nucleic Acids Res.* 2019;47(D1):D155–62.
- Altschul SF, Erikson BW. Significance of nucleotide sequence alignments: a method for random sequence permutation that preserves dinucleotide and codon usage. *Mol Biol Evol.* 1985;2(6):526–38.
- Benjamini Y, Hochberg Y. Controlling the false discovery rate. *J R Stat Soc B.* 1995;57(1):289–300.
- Nakamura Y, Gojobori T, Ikemura T. Codon usage tabulated from international DNA sequence databases. *Nucleic Acids Res.* 2000;28(1):292.

**Structure**

- Arnott S, Hukins DW, Dover SD, et al. Structures of synthetic polynucleotides in the A-RNA and A'-RNA conformations. *J Mol Biol.* 1973;81(2):107–22.
- Saenger W. *Principles of Nucleic Acid Structure.* Springer, 1984.
- Schirle NT, Sheu-Gruttadauria J, MacRae IJ. Structural basis for microRNA targeting. *Science.* 2014;346(6209):608–13.
