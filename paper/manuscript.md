# miRNA Hybrid Viewer 2: pairing architecture, calibrated null models and stoichiometric context for miRNA–mRNA interaction analysis in a single offline HTML file

**Piotr Kukier¹, Martin de Norimont¹**

¹ Institute for Fundamentals / PRAMĀ, prama.institute

**Correspondence:** homeobox@prama.institute

**Software version:** 2.1.0 · **Preprint version:** 1.0 · **Date:** August 2026

**Licence:** This preprint is distributed under the Creative Commons Attribution 4.0 International licence (CC BY 4.0). The software described is distributed under the MIT licence.

---

## Abstract

**Background.** Computational identification of microRNA (miRNA) binding sites is routinely used to generate mechanistic hypotheses, yet most tools report a seed class and a binding energy without two elements that determine whether a site count carries information: a null model against which the count can be judged, and the abundance context that decides whether an interaction can matter quantitatively. Recent measurements have also shown that a canonical seed match is absent from the majority of miRNA–target pairs recovered physically from Argonaute, which limits the reach of seed-centred reporting.

**Results.** We describe miRNA Hybrid Viewer 2 (MHV 2), a browser-based application that runs from a single self-contained HTML file with no installation, no server and no network access. MHV 2 combines four elements. First, a dynamic-programming intermolecular duplex model over Turner 2004 nearest-neighbour parameters, which reproduces both worked examples published in the Nearest Neighbor Database to two decimal places and agrees with an independent implementation (ViennaRNA RNAduplex) with Pearson r = 0.990 and a mean absolute error of 1.22 kcal/mol across 500 miRNA–target pairs. Second, decomposition of every site into pairing regions of the miRNA, including the contiguous three prime run over positions 11 to 23 evaluated against recently measured affinity thresholds. Third, three null models, comprising mononucleotide and dinucleotide shuffling and synonymous recoding of coding sequences, with empirical p values that we show to be statistically valid. Fourth, a competitive endogenous RNA module that reports predicted sequestration against published derepression thresholds rather than in isolation.

Benchmarking against 21,973 miRNA–target pairs recovered as chimeric reads inside Argonaute gave a receiver operating characteristic area under the curve (AUC) of 0.714 to 0.818 for duplex free energy alone, rising to 0.730 and 0.831 when pairing architecture was combined with free energy. The same data show that a canonical seed site is present in only 21.4% to 39.3% of experimentally captured interactions, against 2.6% to 4.5% of frequency-matched negatives.

**Conclusions.** MHV 2 is a mechanistic, inspectable scorer with an attached significance test rather than a target classifier. Its design makes the distinction between sequence-level enrichment, physical binding and biological effect explicit at the point of use. We also document a defect in version 1.0 of the software that rendered its reported free energies uninformative, and we quantify its effect, so that analyses generated with that version can be identified and repeated.

**Keywords:** microRNA; miRNA target prediction; RNA thermodynamics; Turner nearest-neighbour model; pairing architecture; three prime pairing; null model; permutation test; competing endogenous RNA; Argonaute; reproducible software

---

## 1. Introduction

MicroRNAs are short non-coding RNAs, typically 21 to 23 nucleotides in length, that guide Argonaute proteins to complementary sites in messenger RNAs and thereby direct translational repression and transcript destabilisation [1,2]. Recognition is dominated by Watson–Crick pairing between nucleotides 2 to 8 of the miRNA, the seed region, which Argonaute pre-organises into an A-form helical conformation and thereby makes available for rapid target sampling [3,4]. Canonical site classes derived from this geometry, namely the 8mer, 7mer-m8, 7mer-A1 and 6mer, remain the basis of the most widely used prediction resources [5,6].

Two developments make seed-centred reporting insufficient on its own.

The first concerns coverage. Transcriptome-wide ligation methods that capture miRNA and target in a single chimeric read, including crosslinking, ligation and sequencing of hybrids (CLASH) and chimeric enhanced crosslinking and immunoprecipitation (eCLIP), consistently recover large numbers of interactions that carry no canonical seed match [7,8,9]. Direct measurement of seedless targeting has since established that pairing confined to the three prime half of the miRNA can produce affinities comparable to canonical sites, provided the contiguous complementary run reaches 10 to 11 nucleotides, with 13 to 14 nucleotides yielding affinity comparable to a 7mer-m8 [10]. A complementary biophysical model reports that five prime seed engagement and three prime non-seed engagement correspond to mutually exclusive conformational states of the loaded complex, and that pairing in the central region, miRNA positions 9 to 12, is sterically disfavoured and reduces affinity despite what a free-duplex free-energy calculation predicts [11]. Neither observation is represented in tools that report a seed class and a duplex energy.

The second concerns inference. Every sequence of appreciable length contains seed matches. A transcript of 4 kilobases contains on the order of 800 heptamer matches across the human miRNA complement, simply because there are approximately 2,656 mature human miRNAs and 16,384 possible heptamers. A reported site count therefore carries no information until it is compared with the count expected for a comparable sequence. This is not a theoretical concern: published analyses regularly present raw site counts in therapeutic or viral sequences as evidence of a designed or unusual property, without such a comparison. Related to this, whether a predicted interaction can produce a measurable effect is governed by abundance rather than affinity. Quantitative titration of added target sites has established that derepression of endogenous targets becomes detectable only above approximately 0.9 to 2.8 × 10⁴ added sites per cell in mouse embryonic stem cells, and above 2.1 × 10⁵ in primary hepatocytes, thresholds that exceed the copy number of the miRNA itself [12,13].

Here we describe miRNA Hybrid Viewer 2 (MHV 2), which addresses both points within a deliberately constrained delivery model: a single HTML file that runs offline in any modern browser. We report a validation suite that tests the implementation against published reference values, against an independent implementation of the same physical model, against the statistical properties a permutation test must satisfy, and against experimentally determined interactions.

We also report, and quantify, a defect in version 1.0 of this software [14]. Its free-energy function evaluated the miRNA against the target base at the opposite end of the alignment window, and lookups that failed contributed zero rather than a penalty. On the benchmark reported here that function achieved r = 0.196 against an independent implementation and an AUC of 0.504 to 0.530 against experimentally captured interactions, which is indistinguishable from chance. Documenting this is a precondition for the present work being useful, and analyses that relied on energies from version 1.0 should be repeated.

---

## 2. Implementation

### 2.1 Design constraints

MHV 2 is written in TypeScript and built with Vite into one self-contained HTML document of approximately 350 kilobytes. The bundled artefact contains the miRNA sequence database, the thermodynamic parameter tables, the charting code and the molecular viewer. It issues no network requests, loads no external scripts or stylesheets, and requires no installation or server. Continuous integration verifies the absence of external references on every commit.

This constraint is not only a convenience. It fixes the analysis environment: a given release of the file produces identical output on any machine, which is a precondition for the reproducibility reporting described in Section 2.10.

Mature miRNA sequences are taken from miRBase release 22.1 [15], comprising 5,826 sequences across four organisms (*Homo sapiens*, 2,656; *Mus musculus*, 1,978; *Rattus norvegicus*, 764; *Arabidopsis thaliana*, 428). Counts are generated from the embedded data and asserted by a unit test so that documentation cannot diverge from the bundle.

### 2.2 Site discovery and seed classification

A site is anchored by a single index, a₁, defined as the position in the target that faces miRNA position 1. Because the duplex is antiparallel, miRNA position *k*, numbered from 1, faces target index a₁ − (*k* − 1). All further coordinates are derived from this anchor. Version 1.0 computed the pairing register independently in its classification and energy routines, and the two disagreed; deriving every coordinate from one anchor removes that class of error by construction.

Canonical classification follows established definitions [1,5]. Let *m*(*k*) denote a Watson–Crick pair at miRNA position *k*, optionally permitting one G:U wobble within the seed:

| Class | Condition |
|---|---|
| 8mer | *m*(2–7) and *m*(8) and target[a₁] = A |
| 7mer-m8 | *m*(2–7) and *m*(8) and target[a₁] ≠ A |
| 7mer-A1 | *m*(2–7) and not *m*(8) and target[a₁] = A |
| 6mer | *m*(2–7) and not *m*(8) and target[a₁] ≠ A |
| offset-6mer | *m*(3–8) and not *m*(2–7) |

Canonical discovery uses an exact search for the reverse complement of miRNA positions 2 to 7, which is exhaustive for these classes.

### 2.3 Non-canonical site discovery

An exact search for the seed motif cannot, by construction, locate a site whose defining property is the absence of a canonical seed. When non-canonical discovery is enabled, every anchor position is classified instead, at a cost of O(target length × miRNA length) rather than a substring search. Three additional classes are recognised:

* **Centered sites**, defined as at least 11 contiguous Watson–Crick pairs across miRNA positions 4 to 15 in the absence of a canonical seed [16].
* **Nucleation-bulge sites**, in which seed pairing is interrupted by a single bulged target nucleotide, classically a guanosine, between miRNA positions 5 and 6 [17].
* **Three prime compensatory sites**, in which an imperfect seed is accompanied by extensive pairing to the miRNA three prime half [1].

The setting is applied identically to the query and to every null replicate. Applying it to only one of the two would invalidate the comparison.

### 2.4 Pairing architecture and region decomposition

Each recovered duplex is decomposed into regions of the miRNA, and each region is reported with its pair counts, its longest contiguous Watson–Crick run and its share of the binding free energy (Figure 6):

| Region | Positions | Basis |
|---|---|---|
| A1 anchor | 1 | Not base-paired; an adenosine opposite this position is read out by the MID pocket [3,5] |
| Seed | 2–8 | Nucleation, pre-organised as an A-form helix by Argonaute [3,4] |
| Central | 9–12 | Sterically disfavoured; pairing here reduces affinity [3,11,18] |
| Three prime supplementary | 13–16 | Improves efficacy when the seed is matched [19,20] |
| Three prime tail | 17 onwards | Compensatory arm [1] |

In addition, the longest contiguous Watson–Crick run within miRNA positions 11 to 23 is computed and evaluated against measured affinity tiers [10]: runs shorter than 10 nucleotides do not constitute a functional site, runs of 10 to 12 nucleotides correspond to affinity comparable to a 6mer, and runs of 13 nucleotides or more correspond to affinity comparable to a 7mer-m8. Where both a partial seed and a three prime block are present, the offset between them is reported, an offset of +2 to +4 nucleotides being optimal [10].

Two consequences of the current structural and biophysical evidence are encoded explicitly rather than left implicit.

First, any nearest-neighbour model rewards pairing in the central region, whereas Argonaute geometry penalises it [3,11,18]. MHV 2 therefore flags central pairing and states in the interface that the reported free energy is an overestimate for such sites.

Second, five prime seed and three prime non-seed engagement are reported as mutually exclusive conformational states rather than additive contributions [11]. Compound architectures are consequently named rather than summed, and sites are classified as seed-only, seed with three prime supplementary pairing, compound, three prime compensatory, three prime only, centered, nucleation bulge, extensively paired, or marginal, each with an explicit rationale.

Every site classified as three prime driven carries two caveats in the interface: such sites constitute approximately 1% to 1.5% of conserved sites, with a median of about 0.6% per miRNA, and they associate 10-fold to 100-fold more slowly than seed-matched sites, so an equilibrium score overstates the rate at which they can act [10].

### 2.5 Duplex thermodynamics

Hybridisation free energy is computed by a dynamic program equivalent in formulation to RNAduplex [21], evaluating an intermolecular structure comprising stacks, bulges and internal loops, with helix initiation and terminal AU or GU penalties. Let E[*i*][*j*] denote the minimum free energy of a hybrid whose outermost pair is miRNA position *i* with target position *j*:

E[*i*][*j*] = min( terminal(*i*,*j*) + end(*i*,*j*), min over (*k*,*l*) of loop(*i*,*j*,*k*,*l*) + E[*k*][*l*] )

ΔG = min over (*i*,*j*) of ( ΔG_init + terminal(*i*,*j*) + end(*i*,*j*) + E[*i*][*j*] )

Internal loops are bounded at 20 unpaired nucleotides in total. The recursion is symmetric in its two arguments, a property asserted by a unit test.

Parameters are Turner 2004 values [22,23], with Watson–Crick stacks at two-decimal precision from Xia et al. [24] and G:U stacks from the Nearest Neighbor Database tables [23,25]. Helix initiation is ΔG°₃₇ = +4.09 kcal/mol and the terminal AU or GU penalty is +0.45 kcal/mol per helix end. End stabilisation is modelled with two averaged constants, −1.1 kcal/mol where unpaired nucleotides flank the terminal pair on both strands and −0.45 kcal/mol where they flank on one strand, in place of the full tabulated terminal-mismatch and dangling-end matrices. This substitution is stated in the interface. Its effect was measured: without these terms the implementation ran 2.50 kcal/mol too weak against the reference implementation, and with them the systematic bias is 0.92 kcal/mol.

A nearest-neighbour stack and its 180 degree rotation describe the same physical object, so ΔG(5′XY3′/3′WZ5′) must equal ΔG(5′ZW3′/3′YX5′). The parameter table therefore declares one half of the stacks and generates the mirror entries programmatically, and a unit test asserts the invariant across all 36 entries. Version 1.0 entered both halves manually, and four entries disagreed with their own mirror image by up to 4.44 kcal/mol in enthalpy, so that the energy reported for a given duplex depended on the order in which the two strands were supplied.

Output is reported at the Turner standard state of 1 M Na⁺, as in RNAduplex and RNAstructure. An optional monovalent salt adjustment implements the relation of Owczarzy et al. [26] through the reciprocal melting-temperature route, in which the strand concentration cancels:

1/T_m(Na) = 1/T_m(1M) + c, hence ΔS(Na) = ΔS(1M) + ΔH·c, hence ΔG(Na) = ΔG(1M) − T·ΔH·c

with c = (4.29·f_GC − 3.95) × 10⁻⁵ · ln[Na⁺] + 9.40 × 10⁻⁶ · (ln[Na⁺])². This parameterisation was fitted to DNA duplexes and is therefore an approximation for RNA. It is disabled by default and reported in a separate column. Version 1.0 cited the same source while applying an expression that corresponded neither to its coefficients nor to its functional form, the published relation being expressed in reciprocal melting temperature rather than as an additive free-energy offset.

### 2.6 Structural accessibility

Local accessibility is defined as in RNAup [27]:

ΔG_open = MFE(sequence with the site constrained to be unpaired) − MFE(sequence)

computed within a window of ±40 nucleotides, so that the quantity is non-negative and represents the work required to expose the site. The underlying fold is a Zuker minimum free energy algorithm [28] with hairpins, stacks, bulges, internal loops and a linear multiloop model. Dangling ends, coaxial stacking, special hairpin loops and the tabulated 1×1, 1×2 and 2×2 internal loops are not implemented. The quantity is reported in its own column and is added to the interaction energy only in an explicitly labelled total.

### 2.7 Null models and statistical inference

Three null models are provided.

**Mononucleotide shuffling** by Fisher–Yates permutation preserves base composition.

**Dinucleotide shuffling** by the Altschul–Erikson algorithm [29] preserves both mononucleotide and dinucleotide composition exactly, verified by a unit test across independent shuffles.

**Synonymous recoding** replaces each codon with a synonymous codon sampled in proportion to human codon usage [30], holding the initiation and termination codons fixed, so that every replicate encodes exactly the same polypeptide. For a codon-optimised coding sequence this is the only null model that poses the question of interest, namely whether the particular nucleotide sequence chosen is unusual among all sequences that could encode the same protein. To our knowledge no other miRNA target prediction tool offers this comparison.

Site counts in the query are compared with the null distribution to give a z score and a one-sided empirical p value with the standard correction, p = (r + 1)/(R + 1), where r is the number of null replicates at least as extreme as the observation and R is the number of replicates. The correction guarantees p > 0; the resolution limit of 1/(R + 1) is stated in the generated methods text rather than being obscured by reporting a p value of zero. Per-miRNA p values are corrected for multiple testing by the Benjamini–Hochberg procedure [31], and the interface emphasises q values rather than uncorrected p values.

miRNAs sharing seed positions 2 to 8 are collapsed to one representative before testing, by default. Family members such as miR-15a-5p, miR-15b-5p, miR-16-5p, miR-195-5p, miR-424-5p and miR-497-5p recognise an identical target motif, so treating them as independent observations constitutes pseudoreplication: it inflates both the apparent site count and the multiple-testing burden without adding information.

### 2.8 Competitive endogenous RNA stoichiometry

Competition is modelled at equilibrium in copy-number space. With S added sites per cell, a total miRNA copy number T and an effective dissociation constant K_d expressed in copies per cell, the free miRNA concentration F satisfies

F² + (K_d + S − T)·F − T·K_d = 0

K_d is obtained from the mean association constant of the site ensemble and the specified cell volume.

The output that carries interpretive weight is not the computed occupancy but the comparison against measured derepression thresholds [13], and in particular the inverse quantity: the number of competitor copies per cell that would be required to reach the threshold at all. That number is directly measurable by digital PCR or single-molecule fluorescence in situ hybridisation, and it converts a qualitative claim into an experimental question. Reaction kinetics, transcript turnover and subcellular compartmentalisation are not modelled.

### 2.9 Three-dimensional duplex model

Duplex geometry is generated from fibre-idealised A-form RNA parameters [32,33]: 32.7 degree helical twist, 2.81 Å rise, 15.8 degree base-pair inclination, 4.4 Å displacement from the helix axis, and a C1′ to C1′ separation of 10.4 Å. One nucleotide template is defined in the base-pair frame and the partner nucleotide is generated by the two-fold rotation about the pseudo-dyad, which guarantees antiparallel, symmetric strands. Coordinates are exported as a valid PDB file. Base and sugar internal geometry is idealised and the structure is not energy-minimised; the model is provided for illustration and as a starting structure, and this is stated in the interface. Rendering uses a dependency-free canvas viewer, replacing the external library loaded by version 1.0, which had contradicted that version's stated ability to operate without a network connection.

### 2.10 Reproducibility and reporting

All stochastic components draw from a seeded mulberry32 pseudorandom generator; neither system time nor an unseeded generator is used in any analysis path. The seed is a user-visible input. Identical inputs and an identical seed produce identical output, asserted by a unit test.

The application generates a methods paragraph from the parameters actually used in a run, including the random seed, the null model, the number of replicates and the stated limitations, in a form suitable for direct inclusion in a manuscript. A JSON export contains the input sequence, every parameter, the seed, all sites and the complete null distribution, so that a deposited run is self-describing.

The implementation is covered by 65 unit tests, including reproduction of published reference values, the parameter symmetry invariant, exact preservation of dinucleotide composition under shuffling, invariance of the encoded protein under synonymous recoding, and geometric assertions on the generated duplex.

---

## 3. Validation and benchmarking

### 3.1 Benchmark design

Version 1.0 reported a mean recall of 90.0% against TargetScan 8.0 as its principal validation. Recall against another predictor is not a test that can fail: it increases monotonically with the number of sites emitted, it carries no false-positive control, and the comparator is itself a prediction rather than ground truth. The suite reported here consists of six components, each of which can produce an adverse result.

All benchmarks are reproducible from a fixed random seed contained in the benchmark script.

### 3.2 Reproduction of published reference values

The thermodynamic implementation reproduces both worked examples published in the Nearest Neighbor Database [23] to two decimal places (Table 1).

### 3.3 Agreement with an independent implementation

MHV 2 was compared with ViennaRNA 2.7.2 `duplexfold`, an independent implementation of the same published model [21], across 500 miRNA–target pairs comprising 60 perfectly complementary duplexes, approximately 340 genuine seed sites located in GC-rich random sequence, and 100 non-site controls (Table 2, Figure 2). ViennaRNA is used only as a reference standard; it is not a dependency of MHV 2, is not distributed with it and is not required to build or run it.

Agreement is close, with Pearson r = 0.990 and a mean absolute error of 1.22 kcal/mol. Restricted to the perfectly complementary duplexes, where any correct implementation of the model should be exact, r = 0.9997 and the mean absolute error is 0.20 kcal/mol. The residual systematic bias of 0.92 kcal/mol is attributable to the simplifications described in Section 2.5.

### 3.4 Comparison with version 1.0

The free-energy function of version 1.0, reproduced verbatim from the released file, was applied to the same 500 pairs (Table 2, Figure 3). It achieved r = 0.196 with a mean absolute error of 14.45 kcal/mol. On the 60 perfectly complementary duplexes it achieved r = 0.056 with a mean absolute error of 37.09 kcal/mol; for a perfectly complementary 22-mer it returned ΔG = +1.78 kcal/mol where the correct value is approximately −36.8 kcal/mol.

Two independent defects account for this. The target index was mirrored, so that miRNA position *i* was evaluated against the target base at the opposite end of the window; on a perfectly complementary 22-mer only 1 of 21 nearest-neighbour lookups matched an entry in the parameter table. Separately, a failed lookup contributed zero rather than a penalty, so mismatches, bulges and internal loops were free of cost. Correcting only the index register recovers much of the correlation, to r = 0.863, but leaves a systematic bias of 8.98 kcal/mol arising from the absent helix initiation term and the asymmetric parameter entries.

### 3.5 Calibration of the statistical test

A significance test must satisfy P(p ≤ α) ≤ α for all α when the data are drawn from the null hypothesis. This was tested directly by supplying query sequences that were themselves dinucleotide shuffles, across 300 trials of 199 replicates each against 120 seed-collapsed miRNAs (Supplementary Figure S1).

The mean p value was 0.543. The observed proportion of p values at or below 0.05 was 3.3%, and at or below 0.10 was 5.7%. Validity therefore holds at every α tested, with a maximum excess over nominal of −0.0067. The distribution is not exactly uniform, and cannot be: the test statistic is an integer site count, so the p value distribution is atomic, and the (r + 1)/(R + 1) correction shifts it upward. The deviation is in the conservative direction, meaning that the test under-reports significance rather than generating it.

### 3.6 Detection power

The complementary property was measured by implanting *k* genuine 8mer sites for a single miRNA into 1,000 nucleotides of random sequence and recording the detection rate at p ≤ 0.05 (Table 3, Supplementary Figure S2). At *k* = 0 the detection rate was 5.0%, equal to the nominal false-positive rate. Power reached 80.0% at five implanted sites per kilobase and 100% at eight.

This establishes the sensitivity limit of the approach and has a direct interpretive consequence: a small number of seed matches distributed across a few kilobases of sequence does not constitute a detectable signal, and should not be reported as one.

### 3.7 Discrimination of experimentally captured interactions

Sections 3.2 to 3.4 establish that the physical model is implemented correctly. They do not establish that the resulting values separate genuine Argonaute-bound sites from non-sites. This was tested against miRBench [34], in which positive examples are miRNA–target pairs recovered as chimeric reads inside Argonaute by CLASH or chimeric eCLIP, and negative examples are class-balanced and frequency-matched per miRNA so that no method can score well by exploiting differences in miRNA representation. Only held-out test and left-out splits were used, totalling 21,973 pairs drawn from three source studies [35,36,37] (Table 4, Figure 4).

Duplex free energy achieved AUC values of 0.818, 0.714 and 0.735 across the three datasets, closely tracking the independent reference implementation on the same pairs (0.806, 0.707 and 0.721). Seed class alone achieved 0.610, 0.610 and 0.687. The free-energy function of version 1.0 achieved 0.530, 0.504 and 0.504, which is indistinguishable from chance.

Structural accessibility did not improve discrimination on these data (0.808 against 0.818, and 0.704 against 0.714). The 50 nucleotide windows supplied by the datasets are short relative to the folding context that determines accessibility, so this result does not generalise to accessibility as a concept; it does, however, preclude any claim that the implemented accessibility term improves discrimination.

The same analysis yields a result that constrains the interpretation of any seed-based method. A canonical seed site was present in 21.4%, 36.7% and 39.3% of experimentally captured positives, against 2.6%, 4.2% and 4.5% of matched negatives (Table 4). The enrichment is approximately eight-fold to nine-fold, but the sensitivity is low. The practical consequence is that the presence of a canonical site is informative whereas its absence is weak evidence, because the majority of genuine Argonaute-bound sites are non-canonical [7,8,10].

### 3.8 Contribution of pairing architecture

Non-canonical discovery and region decomposition were evaluated on the two smaller datasets, where exhaustive anchor scanning is computationally practical (Table 5, Figure 5).

Adding non-canonical classes raised the site-class AUC from 0.612 to 0.626 and from 0.677 to 0.682. The contiguous three prime run alone, a single quantity not computed by seed-based predictors, achieved AUC values of 0.673 and 0.637. Combining pairing architecture with duplex free energy achieved 0.831 and 0.730, the highest values obtained in this suite and higher than free energy alone.

Three prime driven sites are correspondingly rare. A contiguous three prime run of at least 10 nucleotides was present in 3.2% of positives against 0.6% of negatives in the CLASH dataset, and in 2.7% against 0.4% in the chimeric eCLIP dataset, consistent with the reported frequency of approximately 1% to 1.5% among conserved sites [10]. Every named architecture class was enriched among positives; the only class enriched among negatives was the marginal class, defined as no region reaching a measured threshold, which is the expected behaviour of a classification scheme that is functioning correctly.

---

## 4. Discussion

### 4.1 Scope of the inferences supported

A statistically significant enrichment of binding sites indicates that a sequence carries more seed matches than a compositionally matched random sequence. It does not establish binding, occupancy or a biological effect. Physical binding requires Argonaute crosslinking or ligation data, or a reporter assay incorporating a seed-mutant control. A biological effect additionally requires the stoichiometric analysis of Section 2.8 together with a functional readout, and it is worth noting that quantification of miRNA abundance by quantitative PCR or small RNA sequencing does not test sequestration, because a miRNA sequestered in a stable, non-functional duplex may still be detected.

MHV 2 is designed to make these distinctions difficult to elide: the generated methods text states them, and the interface separates the site table, the null-model result and the stoichiometric evaluation into distinct views.

Free-duplex free energy is also not the binding energy of a loaded complex. Argonaute reshapes seed thermodynamics substantially [3,4,11], and no sequence-level tool models this. The reported quantity is a well-defined physical property of the isolated duplex, and the discrimination reported in Section 3.7 indicates that it is informative, but it should not be equated with affinity in a cellular context.

### 4.2 Relationship to version 1.0

Version 1.0 of this software [14] reported free energies that were, on the evidence presented in Sections 3.3, 3.4 and 3.7, uninformative. Its ranking of sites, the occupancy values derived from those energies, and the competing endogenous RNA estimates that exponentiated them were all affected. The version 1.0 file is retained in the repository under `legacy/` so that the comparison reported here can be traced to released code, and the benchmark reimplements its energy function verbatim from that file.

Analyses that used version 1.0 energies, ranking or sponge estimates should be repeated with a corrected implementation before their conclusions are relied upon. Analyses that used version 1.0 only to enumerate canonical seed matches are less affected, since seed classification did not depend on the defective routine, but they remain subject to the absence of a null model discussed in Section 1.

### 4.3 Relationship to existing tools

MHV 2 is not intended to replace established target prediction resources and does not compete with them on their own terms. TargetScan derives its power from evolutionary conservation across orthologous untranslated regions [5,6], which is informative for endogenous transcripts and inapplicable to synthetic or recently introduced sequences. Machine-learning models trained on chimeric read datasets achieve higher discrimination on those datasets than a biophysical scorer, and should be preferred where classification accuracy is the objective [34].

The complementary contribution of MHV 2 is that it is mechanistic and inspectable, that it reports pairing architecture rather than a seed class alone, and that it attaches a calibrated significance test and a stoichiometric evaluation to its output. The synonymous recoding null model addresses a question that arises specifically for engineered coding sequences and that we are not aware of being addressed by other tools.

### 4.4 Limitations

The thermodynamic model omits coaxial stacking, the full terminal-mismatch and dangling-end tables, the tabulated small internal loops and special hairpin loops. Loop enthalpies are not tabulated at the granularity used, so the enthalpy value supports only the optional salt adjustment.

The accessibility model is an approximation of established folding software and, as reported in Section 3.7, did not improve discrimination on the benchmark data available.

The null models control sequence composition, dinucleotide bias or the encoded protein. They do not control expression, chromatin context, subcellular localisation or delivery.

Non-canonical discovery is limited to the three classes described in Section 2.3, together with the region decomposition. It does not enumerate every architecture recovered by ligation methods.

The three-dimensional model uses idealised internal geometry and is not energy-minimised.

Finally, the empirical p value cannot resolve below 1/(R + 1). Analyses intended for publication should use at least 1,000 replicates.

---

## 5. Conclusions

MHV 2 provides seed classification, pairing architecture, duplex thermodynamics, statistical inference against explicit null models and stoichiometric evaluation, in a single self-contained file that runs offline. Its implementation reproduces published reference values and agrees closely with an independent implementation of the same physical model, its significance test is statistically valid, and its scores discriminate experimentally captured Argonaute-bound interactions with an AUC of 0.73 to 0.83 when pairing architecture is included.

The benchmark also quantifies two limits that apply beyond this software. A canonical seed site is present in a minority of genuine interactions, so its absence is weak evidence. And a small number of seed matches distributed across a few kilobases of sequence lies below the detection limit of any comparison against a null model, so such counts should not be reported as findings.

---

## Availability and requirements

**Project name:** miRNA Hybrid Viewer 2
**Project home page:** https://github.com/cukierrro/MHV
**Live application:** https://cukierrro.github.io/MHV/
**Operating systems:** platform independent
**Programming language:** TypeScript
**Other requirements:** a modern web browser; no installation, server or network connection required
**Licence:** MIT for source code; CC BY 4.0 for documentation and this manuscript
**Restrictions for non-academic use:** none

## Data availability

Benchmark datasets are third-party resources and are not redistributed. The miRBench datasets used in Sections 3.7 and 3.8 are available from Zenodo under CC BY 4.0 [34] and are retrieved by the script `bench/data/fetch.sh` in the repository. Thermodynamic parameters are available from the Nearest Neighbor Database [23]. miRNA sequences are from miRBase release 22.1 [15]. All benchmark outputs, including summary statistics and figures, are contained in the repository under `bench/results/`.

## Code availability

Source code, unit tests, benchmark scripts and the built application are available at https://github.com/cukierrro/MHV under the MIT licence. The version described here is 2.1.0.

## Author contributions

P.K.: conceptualisation, software, validation, formal analysis, writing of the original draft. M.d.N.: methodology, validation, review and editing. Both authors read and approved the final manuscript.

## Conflicts of interest

The authors declare no competing interests.

## Funding

This work received no external funding.

## Use of artificial intelligence

Large language model assistance was used during software development, benchmark implementation and manuscript preparation. All numerical results reported here were generated by the benchmark scripts contained in the repository and are reproducible from the stated random seed. All cited references were verified against their primary sources by the authors.

---

## References

1. Bartel DP. MicroRNAs: target recognition and regulatory functions. Cell. 2009;136(2):215–33.
2. Bartel DP. Metazoan MicroRNAs. Cell. 2018;173(1):20–51.
3. Schirle NT, Sheu-Gruttadauria J, MacRae IJ. Structural basis for microRNA targeting. Science. 2014;346(6209):608–13.
4. Wee LM, Flores-Jasso CF, Salomon WE, Zamore PD. Argonaute divides its RNA guide into domains with distinct functions and RNA-binding properties. Cell. 2012;151(5):1055–67.
5. Lewis BP, Burge CB, Bartel DP. Conserved seed pairing, often flanked by adenosines, indicates that thousands of human genes are microRNA targets. Cell. 2005;120(1):15–20.
6. Agarwal V, Bell GW, Nam JW, Bartel DP. Predicting effective microRNA target sites in mammalian mRNAs. eLife. 2015;4:e05005.
7. Helwak A, Kudla G, Dudnakova T, Tollervey D. Mapping the human miRNA interactome by CLASH reveals frequent noncanonical binding. Cell. 2013;153(3):654–65.
8. Moore MJ, Scheel TKH, Luna JM, Park CY, Fak JJ, Nishiuchi E, et al. miRNA-target chimeras reveal miRNA 3'-end pairing as a major determinant of Argonaute target specificity. Nat Commun. 2015;6:8864.
9. Grosswendt S, Filipchyk A, Manzano M, Klironomos F, Schilling M, Herzog M, et al. Unambiguous identification of miRNA:target site interactions by different types of ligation reactions. Mol Cell. 2014;54(6):1042–54.
10. Hall JM, Bartel DP. Functional microRNA targeting without seed pairing. Nucleic Acids Res. 2025;53(19):gkaf1018.
11. A unifying model for microRNA-guided silencing of messenger RNAs. Nat Commun. 2025;16:67186.
12. Denzler R, Agarwal V, Stefano J, Bartel DP, Stoffel M. Assessing the ceRNA hypothesis with quantitative measurements of miRNA and target abundance. Mol Cell. 2014;54(5):766–76.
13. Denzler R, McGeary SE, Title AC, Agarwal V, Bartel DP, Stoffel M. Impact of microRNA levels, target-site complementarity, and cooperativity on competing endogenous RNA-regulated gene expression. Mol Cell. 2016;64(3):565–79.
14. Kukier P, de Norimont M. miRNA Hybrid Viewer v1.0: an interactive web platform for thermodynamic, structural and competitive analysis of miRNA–mRNA interactions. 2026. Available from: https://github.com/cukierrro/MHV
15. Kozomara A, Birgaoanu M, Griffiths-Jones S. miRBase: from microRNA sequences to function. Nucleic Acids Res. 2019;47(D1):D155–62.
16. Shin C, Nam JW, Farh KK, Chiang HR, Shkumatava A, Bartel DP. Expanding the microRNA targeting code: functional sites with centered pairing. Mol Cell. 2010;38(6):789–802.
17. Chi SW, Hannon GJ, Darnell RB. An alternative mode of microRNA target recognition. Nat Struct Mol Biol. 2012;19(3):321–7.
18. Sheu-Gruttadauria J, Xiao Y, Gebert LF, MacRae IJ. Beyond the seed: structural basis for supplementary microRNA targeting by human Argonaute2. EMBO J. 2019;38(13):e101153.
19. Grimson A, Farh KK, Johnston WK, Garrett-Engele P, Lim LP, Bartel DP. MicroRNA targeting specificity in mammals: determinants beyond seed pairing. Mol Cell. 2007;27(1):91–105.
20. McGeary SE, Bisaria N, Pham TM, Wang PY, Bartel DP. MicroRNA 3'-compensatory pairing occurs through two binding modes, with affinity shaped by nucleotide identity and position. eLife. 2022;11:e69803.
21. Lorenz R, Bernhart SH, Höner zu Siederdissen C, Tafer H, Flamm C, Stadler PF, et al. ViennaRNA Package 2.0. Algorithms Mol Biol. 2011;6:26.
22. Mathews DH, Disney MD, Childs JL, Schroeder SJ, Zuker M, Turner DH. Incorporating chemical modification constraints into a dynamic programming algorithm for prediction of RNA secondary structure. Proc Natl Acad Sci U S A. 2004;101(19):7287–92.
23. Turner DH, Mathews DH. NNDB: the nearest neighbor parameter database for predicting stability of nucleic acid secondary structure. Nucleic Acids Res. 2010;38(Database issue):D280–2.
24. Xia T, SantaLucia J Jr, Burkard ME, Kierzek R, Schroeder SJ, Jiao X, et al. Thermodynamic parameters for an expanded nearest-neighbor model for formation of RNA duplexes with Watson-Crick base pairs. Biochemistry. 1998;37(42):14719–35.
25. Chen JL, Dishler AL, Kennedy SD, Yildirim I, Liu B, Turner DH, et al. Testing the nearest neighbor model for canonical RNA base pairs: revision of GU parameters. Biochemistry. 2012;51(16):3508–22.
26. Owczarzy R, Moreira BG, You Y, Behlke MA, Walder JA. Predicting stability of DNA duplexes in solutions containing magnesium and monovalent cations. Biochemistry. 2008;47(19):5336–53.
27. Mückstein U, Tafer H, Hackermüller J, Bernhart SH, Stadler PF, Hofacker IL. Thermodynamics of RNA-RNA binding. Bioinformatics. 2006;22(10):1177–82.
28. Zuker M. Mfold web server for nucleic acid folding and hybridization prediction. Nucleic Acids Res. 2003;31(13):3406–15.
29. Altschul SF, Erikson BW. Significance of nucleotide sequence alignments: a method for random sequence permutation that preserves dinucleotide and codon usage. Mol Biol Evol. 1985;2(6):526–38.
30. Nakamura Y, Gojobori T, Ikemura T. Codon usage tabulated from international DNA sequence databases: status for the year 2000. Nucleic Acids Res. 2000;28(1):292.
31. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol. 1995;57(1):289–300.
32. Arnott S, Hukins DW, Dover SD, Fuller W, Hodgson AR. Structures of synthetic polynucleotides in the A-RNA and A'-RNA conformations. J Mol Biol. 1973;81(2):107–22.
33. Saenger W. Principles of nucleic acid structure. New York: Springer-Verlag; 1984.
34. Sammut S, Gresova K, Tzimotoudis D, Klimentova E, Cechak D, Alexiou P. miRBench: novel benchmark datasets for microRNA binding site prediction that mitigate against prevalent microRNA frequency class bias. Bioinformatics. 2025;41(Suppl 1):i542–51.
35. Hejret V, Varadarajan NM, Klimentova E, Gresova K, Giassa IC, Vanacova S, et al. Analysis of chimeric reads characterises the diverse targetome of AGO2-mediated regulation. Sci Rep. 2023;13:22895.
36. Manakov SA, Shishkin AA, Yee BA, Hoang V, Bortolamiol-Becet D, Shukla CJ, et al. Scalable and deep profiling of mRNA targets for individual microRNAs with chimeric eCLIP. bioRxiv. 2022. doi:10.1101/2022.02.13.480296
37. Klimentova E, Hejret V, Krcmar J, Gresova K, Giassa IC, Alexiou P. miRBind: a deep learning method for miRNA binding classification. Genes (Basel). 2022;13(12):2323.

---

## Tables

**Table 1.** Reproduction of the worked examples published in the Nearest Neighbor Database [23]. Values are free energy at 37 °C and enthalpy, in kcal/mol.

| Duplex | Quantity | Published | MHV 2 |
|---|---|---|---|
| 5′-AGCGCU-3′, self-complementary | ΔG°₃₇ | −7.94 | −7.94 |
| 5′-AGCGCU-3′, self-complementary | ΔH° | −50.31 | −50.31 |
| 5′-GCACG-3′ / 3′-CGUGC-5′ | ΔG°₃₇ | −6.04 | −6.04 |
| 5′-GCACG-3′ / 3′-CGUGC-5′ | ΔH° | −43.75 | −43.75 |

**Table 2.** Agreement of computed duplex free energies with ViennaRNA 2.7.2 `duplexfold` across 500 miRNA–target pairs. Bias is the mean signed difference; a positive value indicates a duplex predicted to be less stable than the reference. The third column isolates the effect of correcting only the index register defect of version 1.0.

| Metric | MHV 2.1.0 | MHV 1.0 as released | MHV 1.0, index register corrected |
|---|---|---|---|
| Pearson r | 0.990 | 0.196 | 0.863 |
| Mean absolute error, kcal/mol | 1.22 | 14.45 | 11.09 |
| Root mean square error, kcal/mol | 1.55 | 17.81 | 12.43 |
| Bias, kcal/mol | +0.92 | +14.30 | +8.98 |
| Within 1 kcal/mol, % | 58.0 | 1.4 | 1.8 |
| Within 2 kcal/mol, % | 79.0 | 3.2 | 4.2 |
| Pearson r, perfectly complementary subset (n = 60) | 0.9997 | 0.056 | not applicable |
| Mean absolute error, perfectly complementary subset | 0.20 | 37.09 | not applicable |

**Table 3.** Detection power. Sites for a single miRNA were implanted in 1,000 nucleotides of random sequence and the null model was evaluated with 199 replicates over 60 independent trials per condition.

| Implanted 8mer sites | Detected at p ≤ 0.05 | Detection rate, % | Median p |
|---|---|---|---|
| 0 | 3 of 60 | 5.0 | 0.500 |
| 1 | 5 of 60 | 8.3 | 0.335 |
| 2 | 16 of 60 | 26.7 | 0.145 |
| 3 | 30 of 60 | 50.0 | 0.050 |
| 5 | 48 of 60 | 80.0 | 0.015 |
| 8 | 60 of 60 | 100.0 | 0.005 |

**Table 4.** Discrimination of experimentally captured miRNA–target interactions from frequency-matched negatives. Values are receiver operating characteristic areas under the curve; 0.500 corresponds to chance. Canonical site presence is the proportion of examples in each class carrying at least a 6mer site.

| Measure | CLASH, Hejret 2023 (n = 965) | Chimeric eCLIP, Klimentova 2022 (n = 954) | Chimeric eCLIP, Manakov 2022 (n = 20,054) |
|---|---|---|---|
| MHV 2, duplex ΔG | 0.818 | 0.714 | 0.735 |
| MHV 2, seed class alone | 0.610 | 0.610 | 0.687 |
| ViennaRNA RNAduplex, reference | 0.806 | 0.707 | 0.721 |
| MHV 1.0, duplex ΔG | 0.530 | 0.504 | 0.504 |
| Canonical site in positives, % | 21.4 | 36.7 | 39.3 |
| Canonical site in negatives, % | 2.6 | 4.2 | 4.5 |

**Table 5.** Contribution of pairing architecture, evaluated on the two datasets for which exhaustive anchor scanning is computationally practical. Values are areas under the curve.

| Score | CLASH, Hejret 2023 | Chimeric eCLIP, Klimentova 2022 |
|---|---|---|
| Canonical seed class only | 0.612 | 0.677 |
| Canonical and non-canonical classes | 0.626 | 0.682 |
| Contiguous three prime run alone | 0.673 | 0.637 |
| Duplex ΔG alone | 0.818 | 0.714 |
| Duplex ΔG combined with architecture | 0.831 | 0.730 |
| Three prime run ≥ 10 nt in positives, % | 3.2 | 2.7 |
| Three prime run ≥ 10 nt in negatives, % | 0.6 | 0.4 |

---

## Figures

![](figures/Figure1_interface.png)

**Figure 1. Application interface.** The single-file application after analysis of an 80 nucleotide coding sequence fragment against a curated panel of 27 miRNAs. The left panel contains target input, miRNA selection, site criteria, pairing architecture controls including region filters, and null model configuration. The main panel shows summary statistics, a linear site map and the site table. Tabs provide the null model result, the stoichiometric evaluation, the three-dimensional duplex and the generated methods text.

![](figures/Figure2_energy_agreement.png)

**Figure 2. Agreement of duplex free energies with an independent implementation.** Computed free energies for 500 miRNA–target pairs plotted against ViennaRNA 2.7.2 `duplexfold`. Left, MHV 2.1.0. Right, MHV 1.0 as released. The diagonal indicates exact agreement.

![](figures/Figure3_error_distribution.png)

**Figure 3. Distribution of the error against the reference implementation.** Signed error for MHV 1.0 as released, MHV 1.0 with the index register defect corrected in isolation, and MHV 2.1.0. Positive values indicate a duplex predicted to be less stable than the reference.

![](figures/Figure4_roc.png)

**Figure 4. Discrimination of experimentally captured interactions.** Receiver operating characteristic curves for three held-out miRBench datasets in which positive examples were recovered as chimeric reads inside Argonaute and negative examples are frequency-matched per miRNA.

![](figures/Figure5_architecture.png)

**Figure 5. Contribution of pairing architecture.** (a) Areas under the curve for site class, the contiguous three prime run, duplex free energy, and free energy combined with architecture. The dashed line indicates chance. (b) Distribution of architecture classes among positive and negative examples in the CLASH dataset.

![](figures/Figure6_architecture_panel.png)

**Figure 6. Pairing architecture panel.** Per-position pairing state, region bands, the contiguous three prime run shown against the 10 and 13 nucleotide affinity thresholds, and the decomposition of the binding free energy by region, for a 7mer-m8 site.
