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
