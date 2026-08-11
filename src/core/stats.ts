/**
 * Statistics for null-model comparison.
 *
 * This module exists because it is the single thing whose absence invalidated
 * the analyses MHV was originally written to support: counting binding sites in
 * a sequence tells you nothing until you know how many sites a comparable
 * sequence would have by chance.
 */

export interface NullSummary {
  observed: number
  nullMean: number
  nullSd: number
  z: number
  /** one-sided empirical p for enrichment, with the +1 correction */
  pEnriched: number
  /** one-sided empirical p for depletion */
  pDepleted: number
  /** two-sided empirical p */
  pTwoSided: number
  n: number
  /** percentile of the observation within the null distribution, 0-100 */
  percentile: number
}

export function summariseNull(observed: number, nullDraws: number[]): NullSummary {
  const n = nullDraws.length
  if (n === 0) {
    return {
      observed, nullMean: NaN, nullSd: NaN, z: NaN,
      pEnriched: NaN, pDepleted: NaN, pTwoSided: NaN, n: 0, percentile: NaN,
    }
  }
  const mean = nullDraws.reduce((a, b) => a + b, 0) / n
  const varr = nullDraws.reduce((a, b) => a + (b - mean) ** 2, 0) / Math.max(1, n - 1)
  const sd = Math.sqrt(varr)
  const ge = nullDraws.filter((x) => x >= observed).length
  const le = nullDraws.filter((x) => x <= observed).length
  const lt = nullDraws.filter((x) => x < observed).length
  const pEnriched = (ge + 1) / (n + 1)
  const pDepleted = (le + 1) / (n + 1)
  return {
    observed,
    nullMean: mean,
    nullSd: sd,
    z: sd > 0 ? (observed - mean) / sd : 0,
    pEnriched,
    pDepleted,
    pTwoSided: Math.min(1, 2 * Math.min(pEnriched, pDepleted)),
    n,
    percentile: (lt / n) * 100,
  }
}

/** Benjamini-Hochberg step-up. Returns q-values in the input order. */
export function benjaminiHochberg(pvalues: number[]): number[] {
  const m = pvalues.length
  if (m === 0) return []
  const order = pvalues.map((p, i) => ({ p, i })).sort((a, b) => a.p - b.p)
  const q = new Array<number>(m)
  let prev = 1
  for (let rank = m; rank >= 1; rank--) {
    const { p, i } = order[rank - 1]
    prev = Math.min(prev, (p * m) / rank)
    q[i] = Math.min(1, prev)
  }
  return q
}

/** Wilson score interval for a binomial proportion. */
export function wilsonCI(successes: number, trials: number, z = 1.96): [number, number] {
  if (trials === 0) return [0, 1]
  const p = successes / trials
  const d = 1 + (z * z) / trials
  const centre = p + (z * z) / (2 * trials)
  const half = z * Math.sqrt((p * (1 - p)) / trials + (z * z) / (4 * trials * trials))
  return [Math.max(0, (centre - half) / d), Math.min(1, (centre + half) / d)]
}

export function mean(xs: number[]): number {
  return xs.length ? xs.reduce((a, b) => a + b, 0) / xs.length : NaN
}

export function sd(xs: number[]): number {
  if (xs.length < 2) return NaN
  const m = mean(xs)
  return Math.sqrt(xs.reduce((a, b) => a + (b - m) ** 2, 0) / (xs.length - 1))
}

export function quantile(sorted: number[], q: number): number {
  if (!sorted.length) return NaN
  const pos = (sorted.length - 1) * q
  const lo = Math.floor(pos)
  const hi = Math.ceil(pos)
  return lo === hi ? sorted[lo] : sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo)
}

/** Area under the ROC curve via the Mann-Whitney U statistic (ties = 0.5). */
export function auc(positives: number[], negatives: number[]): number {
  if (!positives.length || !negatives.length) return NaN
  let wins = 0
  for (const p of positives) {
    for (const n of negatives) {
      if (p > n) wins += 1
      else if (p === n) wins += 0.5
    }
  }
  return wins / (positives.length * negatives.length)
}

/** Deterministic, seedable PRNG (mulberry32) so every run is reproducible. */
export function makeRng(seed: number): () => number {
  let a = seed >>> 0
  return () => {
    a |= 0
    a = (a + 0x6d2b79f5) | 0
    let t = Math.imul(a ^ (a >>> 15), 1 | a)
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296
  }
}
