# Legacy — MHV v1.0

Kept for provenance and so the benchmark's v1 regression numbers can be traced to
real released code.

- `mhv-v1.html` — the released single-file application (was `index (10).html`)
- `README-v1.md`, `THIRD_PARTY_LICENSES-v1.md` — its documentation

**Do not use v1 for analysis.** Its `calcDG_1M` scored miRNA position *i* against
the target base at the opposite end of the window, so on a perfectly
complementary 22-mer it returned ΔG = +1.78 kcal/mol instead of −36.8, and every
energy, ranking and sponge estimate derived from it is unreliable. See
[`../CHANGELOG.md`](../CHANGELOG.md) and
[`../bench/results/REPORT.md`](../bench/results/REPORT.md).

`bench/mhv1.ts` reproduces v1's energy function verbatim from this file so the
comparison is against what actually shipped.
