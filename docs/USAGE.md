# MHV 2 — user guide

A walk through every tab, what the numbers mean, and the mistakes the tool is
built to stop you making.

- [Getting the tool](#getting-the-tool)
- [1 · Loading a target](#1--loading-a-target)
- [2 · Choosing the miRNA set](#2--choosing-the-mirna-set)
- [3 · Site criteria](#3--site-criteria)
- [4 · The null model](#4--the-null-model)
- [5 · Reading the Sites tab](#5--reading-the-sites-tab)
- [6 · Reading the Null model tab](#6--reading-the-null-model-tab)
- [7 · Stoichiometry](#7--stoichiometry)
- [8 · 3D duplex](#8--3d-duplex)
- [9 · Methods and export](#9--methods-and-export)
- [Worked example](#worked-example)
- [Common mistakes](#common-mistakes)
- [Reproducibility checklist](#reproducibility-checklist)

---

## Getting the tool

Three equivalent options:

1. **Run it online** — <https://cukierrro.github.io/MHV/>
2. **Download one file** — `dist/index.html` from the repository or a release.
   Open it by double-clicking. No install, no server, no network.
3. **Build from source** — `npm install && npm run build`.

The downloaded file is self-contained: the miRNA database, the thermodynamic
parameters, the 3D renderer and the charts are all inside it. It makes no
network requests, which you can verify with your browser's network tab.

---

## 1 · Loading a target

Paste a sequence or a FASTA record into the **Target** box. DNA and RNA both
work; `T` is converted to `U`.

The panel underneath reports length, GC content, and whether the sequence is a
clean coding sequence — starts with `ATG`, length divisible by three, a single
stop codon at the end. That last check matters because it decides whether the
**synonymous recoding** null model is available.

**What sequence should you use?**

| Question | Use |
|---|---|
| Canonical miRNA regulation of a human gene | the 3′UTR |
| Off-target potential of a therapeutic mRNA | the full delivered construct, or the CDS |
| A specific integration or fusion fragment | the fragment plus ≥ 30 nt of real flanking sequence on each side |

Flanking sequence is not optional for short fragments. A site near the edge of a
20 nt fragment has nothing to pair with beyond the seed, and the duplex energy
will be an artefact of where you cut.

---

## 2 · Choosing the miRNA set

| Option | When |
|---|---|
| **Single miRNA** | you have one hypothesis |
| **Curated disease panel (27)** | a fast, defensible screen |
| **All human miRNAs (2,656)** | unbiased discovery — this is the honest default for "does this sequence sponge anything?" |
| **Custom list** | names or raw sequences, one per line |

### The arm matters more than anything else on this screen

`miR-143-3p` and `miR-143-5p` are **different molecules with different seeds and
disjoint target sets**. The tumour-suppressor biology attributed to miR-143 —
KRAS, HK2, BCL-2 — belongs to the **-3p** arm. The same is true for miR-200a
(ZEB1/ZEB2 is a **-3p** target), miR-101, miR-124, miR-19a, miR-92a, miR-221 and
miR-222.

```
hsa-miR-143-3p   UGAGAUGAAGCACUGUAGCUC     seed 2-8: GAGAUGA
hsa-miR-143-5p   GGUGCAGUGCUGCAUCUCUGGU    seed 2-8: GUGCAGU
```

Nothing you learn about one tells you anything about the other. The curated
panel uses guide-strand arms deliberately. If you type a name by hand, check the
suffix against miRBase before you build an argument on it.

### Picking a panel is a statistical decision, not a curatorial one

Choosing miRNAs "known to be important in disease" and then reporting that
several have sites is selection on the outcome variable. If the question is
whether a sequence has unusual sponging potential, screen the whole miRNAome and
let the null model rank what comes out.

---

## 3 · Site criteria

**Seed classes.** 8mer > 7mer-m8 > 7mer-A1 > 6mer in efficacy. 6mer sites are
weak and common; they are included in the site table by default but excluded
from the statistical count, because including them mostly adds noise.

**G:U wobble in the seed.** Off by default. Wobble-containing seeds are real but
much less effective, and allowing them roughly doubles the hit rate — including
in the null, so the statistics stay honest either way.

**Cooperativity.** Sites 8–40 nt apart act cooperatively (Grimson *et al.*,
*Mol Cell* 2007). MHV applies −0.6 kcal/mol to each member of such a pair. This
is a heuristic and it affects only ΔG<sub>total</sub>, never the site count or
the statistics.

**ΔG<sub>open</sub> accessibility.** Off by default because it costs a local fold
per site. Turn it on for a final table, not for a first pass.

### Pairing architecture and the 3′ region

This is where MHV differs most from tools that score the seed and stop.

Turn on **Discover non-canonical sites** to scan every position rather than only
seed matches. It finds centered sites, nucleation bulges and 3′-driven sites,
and it is slower because it cannot use a substring search.

Three region filters let you ask architecture-specific questions:

- **Minimum seed pairs (2–8)** — set to 6 for canonical-only, 0 for anything.
- **Minimum contiguous 3′ run (11–23)** — the 2025 measurement. Below 10 nt a
  3′-only site is not functional; 10–12 nt binds like a 6mer; ≥ 13 nt like a
  7mer-m8 (Hall & Bartel, *NAR* 2025).
- **Maximum central pairs (9–12)** — central pairing is *destabilising* in a
  loaded RISC. Any free-energy model rewards it; AGO2's central cleft does not
  accommodate it. Cap this at 2 to exclude sites whose ΔG is flattered by
  pairing that cannot happen in vivo.

The **Pairing architecture** panel under each site shows the per-position pairing
state, the region bands, where the 3′ run sits against the 10 nt and 13 nt
thresholds, and how much of the ΔG each region contributes. The architecture
class — seed-only, seed + 3′-supplementary, compound, 3′-only, centered,
nucleation-bulge or slicing-like — comes with a one-line rationale.

**Read the caveats it attaches.** A 3′-driven site gets a warning that these
sites are rare (~1% of conserved sites) and associate 10–100× more slowly than
seed-matched sites. A site with central pairing gets a warning that the reported
ΔG is an overestimate. Those are not disclaimers; they change what the number
means.

**Salt.** Leave at 1.00 M — the Turner standard state — unless you have a
specific reason. The 0.15 M option applies a DNA-fitted correction to RNA and is
reported in its own column so it can never be mistaken for the primary number.

---

## 4 · The null model

**This is the part that decides whether anything else on the screen means
something.**

Every sequence of every composition contains seed matches. A 4 kb transcript
contains roughly 800 7mer matches across the human miRNAome — not because it was
designed to, but because there are 2,656 miRNAs and 16,384 possible 7mers. The
only question worth asking is whether *this* sequence contains more than a
comparable sequence would.

| Null | Preserves | Use when |
|---|---|---|
| **Mononucleotide shuffle** | base composition | you want the weakest baseline |
| **Dinucleotide shuffle** | composition + dinucleotide bias | default; the right choice for UTRs and non-coding sequence |
| **Synonymous recoding** | **the encoded protein** | the target is a coding sequence, especially a codon-optimised one |

### Why synonymous recoding is the interesting one

For a codon-optimised therapeutic mRNA, "does it contain miRNA binding sites?"
has a trivial answer: yes, like every transcript. The question that is not
trivial is:

> Of all the nucleotide sequences that could encode this exact protein, is the
> one that was chosen unusual in its miRNA binding-site content?

That question is sharp, falsifiable, and directly actionable — if the
distribution is wide, a lower-site variant can be designed, which is exactly what
a "seed-proofreading" step would do. Synonymous recoding answers it. No other
miRNA target tool offers this null.

It also settles artefact questions. A run of three leucines codon-optimised as
`CTG-CTG-CTG` creates `TGCTGCT`, a perfect 7mer for the miR-15/16 family. Is that
a designed feature or an inevitable consequence of `CTG` being 97% of leucine
codons in an optimised construct? The synonymous null tells you: if nearly every
recoding also has the site, it is an artefact.

**Replicates.** 200 is fine for exploration. Use ≥ 1,000 for anything published:
the smallest resolvable p-value is 1/(R+1), so 200 replicates cannot report
anything below 0.005.

**RNG seed.** Recorded and exported. Same seed plus same inputs gives byte-identical
output, so a reviewer can reproduce the run exactly.

**Collapse miRNAs sharing a seed.** On by default. miR-15a-5p, miR-15b-5p,
miR-16-5p, miR-195-5p, miR-424-5p and miR-497-5p all carry the seed `AGCAGCA` and
recognise one motif. Counting them as six independent observations turns one
motif into six hits and six p-values. Leave this on unless you have a reason not
to; turning it off will inflate your counts and your multiple-testing burden
without adding information.

---

## 5 · Reading the Sites tab

| Column | Meaning |
|---|---|
| **Seed** | canonical class of the site |
| **Position** | 1-based span in the target |
| **ΔG** | minimum free energy of hybridisation, 37 °C, 1 M Na⁺, kcal/mol |
| **ΔG<sub>salt</sub>** | shown only when salt ≠ 1 M |
| **ΔG<sub>open</sub>** | work required to unpair the site in its local structure; ≥ 0 |
| **ΔG<sub>total</sub>** | ΔG + ΔG<sub>open</sub>, plus any cooperativity bonus |
| **AU%** | AU content of the 30 nt flanks; high AU correlates with efficacy |
| **Flags** | 3′ supplementary pairing, cooperativity, G:U wobbles in the seed |

Clicking a row loads that duplex into the 3D builder.

**Ranking by ΔG alone is a mistake.** Seed class is the stronger predictor of
repression. A 7mer-m8 at −13 kcal/mol usually beats a 6mer at −18: the second
number is dominated by 3′ pairing, which contributes much less to silencing than
the seed does. Sort by seed class first, then by ΔG within class.

---

## 6 · Reading the Null model tab

Four numbers at the top:

- **Observed sites** — canonical classes only, seed-collapsed if that option is on
- **Null expectation** — mean ± SD across replicates
- **z-score** — how many SDs the observation sits from the null mean
- **Empirical p** — one-sided, with the (r+1)/(n+1) correction

Then a verdict sentence, the null histogram with the observation marked, and a
per-miRNA table with BH-corrected q-values.

### How to interpret it

| Result | What it licenses you to say |
|---|---|
| p > 0.05 | "the site content is what a comparable sequence would contain" — nothing more |
| p ≤ 0.05, q > 0.1 for every miRNA | the aggregate is elevated, but no individual miRNA survives correction |
| q ≤ 0.1 for specific miRNAs | those are worth an experiment |

**A canonical site is specific but insensitive.** Benchmarked against 22,000
experimentally captured AGO interactions, a canonical seed site appears in only
21–39% of real interactions versus 2.6–4.5% of matched negatives. So finding one
carries real weight — roughly tenfold enrichment — but **finding none is weak
evidence of absence**, because most genuine AGO-bound sites are non-canonical.
Never argue from the absence of canonical sites.

**Watch the q column, not the p column.** With 1,200 distinct seeds you expect 60
p-values below 0.05 by chance. In the built-in example, miR-15a-5p has p = 0.045
and q = 0.627 — that is a null result, and the tool shows both numbers side by
side so the distinction cannot be skipped.

**Depletion is a result too.** A negative z means fewer sites than chance. MHV
reports it rather than hiding it, because a sequence with *below-random* site
content is a meaningful finding — and a common one for GC-rich codon-optimised
constructs.

---

## 7 · Stoichiometry

Affinity does not decide whether an exogenous transcript sponges a miRNA.
Abundance does.

Denzler *et al.* (*Mol Cell* 2016) titrated added target sites and measured where
derepression of endogenous targets becomes detectable:

- mouse embryonic stem cells: **0.9–2.8 × 10⁴ added sites per cell**
- primary hepatocytes: **> 2.1 × 10⁵ added sites per cell**

Both thresholds exceed the copy number of the miRNA itself. Sponging is a
stoichiometric phenomenon.

**Inputs:** miRNA copies per cell (reference values are one click away),
competitor copies per cell, sites per competitor molecule, site ΔG, cell volume.

**Outputs:** added sites, fraction of the threshold, equilibrium sequestration,
and — the number worth reporting — **how many competitor copies per cell would be
needed** to reach the threshold at all.

That inverse number is what turns a hypothesis into something measurable. If a
transcript carries 2 sites for a miRNA family, roughly 5,000 sustained copies per
cell are needed to reach even the permissive mESC threshold. Whether a delivery
system achieves that is an experimental question with a single answer, and it is
the answer the whole argument rests on.

---

## 8 · 3D duplex

Idealised Arnott A-RNA geometry: 32.7° twist, 2.81 Å rise, 15.8° inclination,
4.4 Å displacement, C1′–C1′ 10.4 Å. Drag to rotate, shift-drag to pan, wheel to
zoom. Export PNG or PDB.

**This is an illustration, not evidence.** Helical parameters are the published
fibre values, but base and sugar internal geometry is idealised, and loops are
extruded backbone rather than predicted conformations. The structure is not
energy-minimised. Use it for a figure or as a starting structure for real
software — never as an argument about binding geometry.

---

## 9 · Methods and export

The **Methods** tab generates a paragraph from the parameters actually used in
the run, including the RNG seed and the limitations. Copy it into a manuscript.

Exports: sites as CSV or TSV, the null draws as CSV, and a full JSON containing
inputs, every parameter, the seed, all sites and the complete null distribution.
The JSON is self-describing — attach it as supplementary data and the run is
reproducible without any further explanation.

---

## Worked example

The example button loads an 80 nt fragment of the BNT162b2 Spike ORF —
the region reported as integrated into chromosome 19 in a published case report.
With the curated panel and default settings:

**Sites tab** — three sites, all 7mer-m8, all at target position 24–31, for
`hsa-miR-15a-5p`, `hsa-miR-15b-5p` and `hsa-miR-16-5p`. Best ΔG −13.69 kcal/mol.
They are the same motif: those three miRNAs share the seed `AGCAGCA`.

**Null model tab** — with seed collapsing on, 1 observed site against a null
expectation of 0.2, z = 1.56, **p = 0.209**. Indistinguishable from chance.

Turn seed collapsing off and the same data gives 3 observed sites and p = 0.045 —
apparently significant. Nothing about the sequence changed; only whether one
motif was counted once or three times. That is the pseudo-replication trap, and
it is why the option defaults to on.

Now look at the per-miRNA table: miR-15a-5p has p = 0.045 and **q = 0.627**. Even
the uncorrected hit does not survive multiple testing across the panel.

**Stoichiometry tab** — with 2 sites per transcript, reaching even the permissive
mESC threshold needs ~4,500 sustained copies per cell.

The honest summary of this fragment: it contains one canonical miR-15/16-family
site, at a frequency entirely consistent with chance for a sequence of this
length and composition, and reaching a sponging threshold would require a copy
number that has not been measured.

---

## Common mistakes

**Reporting a site count without a null.** "The sequence contains binding sites
for 38 tumour-suppressor miRNAs" is not a finding. Every 4 kb sequence does.

**Counting seed-family members separately.** One motif, six miRNAs, six p-values.

**Using the wrong arm.** Predicting sites for `-5p` and citing `-3p` biology is
the most common error in this literature and the easiest to catch.

**Calling a synthetic sequence "conserved".** A construct designed in 2020 has no
evolutionary history. If two independently codon-optimised constructs share a
motif, the explanation is usually that both encode the same protein and both used
the dominant human codon.

**Treating ΔG as binding.** Free-duplex ΔG is not Argonaute-loaded binding
energy. AGO reshapes seed thermodynamics substantially; no sequence-level tool
models that.

**Measuring miRNA abundance to test sponging.** Sequestration into a stable
non-functional duplex need not change the level detected by qPCR or small RNA-seq
at all. Use a functional reporter.

**p-value inversion.** The null hypothesis is *no enrichment above chance*, never
"the interaction occurs". A high p-value does not support an interaction.

---

## Reproducibility checklist

Before submitting anything based on an MHV run:

- [ ] RNG seed recorded (it is in the JSON and the Methods text)
- [ ] ≥ 1,000 null replicates
- [ ] Null model appropriate to the sequence type — synonymous for a CDS
- [ ] Seed-collapsing state stated explicitly
- [ ] q-values reported, not just p-values
- [ ] miRNA arms verified against miRBase
- [ ] Stoichiometry evaluated, with the required copy number stated
- [ ] Methods paragraph exported and included
- [ ] Full JSON attached as supplementary data
- [ ] Claims limited to sequence-level enrichment unless there is experimental support
