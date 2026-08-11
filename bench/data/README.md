# Benchmark data

The B5 benchmark uses **miRBench**, held-out test splits only.

> Sammut S, Gresova K, Tzimotoudis D, Klimentova E, Cechak D, Alexiou P.
> miRBench: novel benchmark datasets for microRNA binding site prediction that
> mitigate against prevalent microRNA frequency class bias.
> *Bioinformatics.* 2025;41(Suppl 1):i542. doi:10.1093/bioinformatics/btaf233
> Data: Zenodo https://doi.org/10.5281/zenodo.14501607 — CC-BY-4.0

Positives are miRNA–target pairs recovered as chimeric reads inside Argonaute
(CLASH and chimeric eCLIP): physical evidence of an interaction, not a
prediction. Negatives are 1:1 class-balanced and frequency-matched per miRNA.

The files are **not committed here** — they belong to their authors and are one
command away. Fetch them with:

```bash
bash bench/data/fetch.sh
```

| File | Size | Positives | Method |
|---|---|---|---|
| `AGO2_CLASH_Hejret2023_test.tsv.gz` | 28 KB | 495 | CLASH |
| `AGO2_eCLIP_Klimentova2022_test.tsv.gz` | 27 KB | 477 | chimeric eCLIP |
| `AGO2_eCLIP_Manakov2022_leftout.tsv.gz` | 667 KB | 10,027 | chimeric eCLIP |

Columns used: `gene` (50 nt binding site, 5′→3′), `noncodingRNA` (mature miRNA,
5′→3′), `noncodingRNA_fam`, `label`.

Then:

```bash
npx tsx bench/experimental.ts       # score every pair with MHV v2 and v1
python3 bench/experimental_report.py # add the ViennaRNA reference, ROC, report
```
