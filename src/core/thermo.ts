/**
 * Intermolecular RNA duplex thermodynamics.
 *
 * WHAT CHANGED FROM MHV v1
 * ------------------------
 * v1 computed dG by walking both strands and summing nearest-neighbour stacks:
 *
 *     for (i = 0; i < len-1; i++) {
 *       const c = mrnaRev[len-1-i], d = mrnaRev[len-2-i]      // <-- wrong register
 *       const k = `${mirna[i]}${mirna[i+1]}/${c}${d}`
 *       if (NN_DH[k] !== undefined) { dH += NN_DH[k]; ... }    // <-- silent 0 otherwise
 *     }
 *
 * Two defects. (1) The target index was mirrored, so miRNA position i was scored
 * against the target base at the opposite end of the window; on a perfectly
 * complementary 22-mer only 1 of 21 lookups hit the table and the function
 * returned dG = +1.78 kcal/mol instead of -36.75. (2) A missing key contributed
 * zero, so every mismatch, bulge and internal loop was free — the model could
 * only ever overestimate stability.
 *
 * v2 replaces this with the standard RNAduplex-style dynamic program: an
 * intermolecular fold with stacks, bulges and internal loops, helix initiation
 * and terminal AU/GU penalties, over Turner 2004 parameters. Loops cost what
 * they cost, and the result is symmetric in the two strands.
 */

import {
  HELIX_INIT_DG, HELIX_INIT_DH, TERMINAL_AU_DG, TERMINAL_AU_DH, RT,
  stackDG, stackDH, canPair, isWeakEnd,
  bulgeInitDG, internalInitDG,
  ASYMMETRY_PER_NT, ASYMMETRY_MAX, LOOP_AU_GU_CLOSURE,
  INTERNAL_GA_BONUS, INTERNAL_UU_BONUS,
  TERMINAL_MISMATCH_DG, DANGLING_END_DG,
} from './params'

/** Maximum total unpaired nucleotides allowed in one internal loop. */
const MAX_LOOP = 20

export interface DuplexPair {
  /** index in the miRNA (5'->3', 0-based) */
  m: number
  /** index in the target (5'->3', 0-based) */
  t: number
}

export interface DuplexResult {
  /** Free energy of hybridisation at 37 C, 1 M Na+, kcal/mol. */
  dG: number
  /** Enthalpy of hybridisation, kcal/mol (stack + initiation terms only). */
  dH: number
  pairs: DuplexPair[]
  /** true when no duplex with negative free energy exists */
  empty: boolean
}

export const toRNA = (s: string): string =>
  s.toUpperCase().replace(/T/g, 'U').replace(/[^ACGU]/g, '')

export const revComp = (s: string): string => {
  const c: Record<string, string> = { A: 'U', U: 'A', G: 'C', C: 'G' }
  let out = ''
  for (let i = s.length - 1; i >= 0; i--) out += c[s[i]] ?? 'N'
  return out
}

/**
 * Stabilisation contributed by nucleotides hanging off a helix end.
 * `left`/`right` say whether an unpaired nucleotide exists on each strand.
 */
function endBonusDG(left: boolean, right: boolean): number {
  if (left && right) return TERMINAL_MISMATCH_DG
  if (left || right) return DANGLING_END_DG
  return 0
}

function terminalPenaltyDG(a: string, b: string): number {
  return isWeakEnd(a, b) ? TERMINAL_AU_DG : 0
}
function terminalPenaltyDH(a: string, b: string): number {
  return isWeakEnd(a, b) ? TERMINAL_AU_DH : 0
}

/**
 * Energy of the loop between an outer pair (i,j) and the next inner pair (k,l).
 * `n1` unpaired bases on the miRNA side, `n2` on the target side.
 */
function loopDG(a: string, b: string, i: number, j: number, k: number, l: number): number {
  const n1 = k - i - 1
  const n2 = j - l - 1

  if (n1 === 0 && n2 === 0) {
    return stackDG(a[i], a[k], b[j], b[l])
  }

  if (n1 === 0 || n2 === 0) {
    const size = n1 + n2
    let e = bulgeInitDG(size)
    if (size === 1) {
      // A single-nucleotide bulge preserves stacking between the closing pairs.
      const st = n1 === 0
        ? stackDG(a[i], a[k], b[j], b[l + 1])
        : stackDG(a[i], a[i + 1], b[j], b[l])
      e += Number.isFinite(st) ? st : 0
    } else {
      if (isWeakEnd(a[i], b[j])) e += TERMINAL_AU_DG
      if (isWeakEnd(a[k], b[l])) e += TERMINAL_AU_DG
    }
    return e
  }

  // Internal loop
  const size = n1 + n2
  if (size > MAX_LOOP) return Infinity
  let e = internalInitDG(size)
  e += Math.min(ASYMMETRY_MAX, ASYMMETRY_PER_NT * Math.abs(n1 - n2))
  if (isWeakEnd(a[i], b[j])) e += LOOP_AU_GU_CLOSURE
  if (isWeakEnd(a[k], b[l])) e += LOOP_AU_GU_CLOSURE
  // First-mismatch bonuses (Turner 2004), only for loops with >= 2 nt per side
  if (n1 >= 2 && n2 >= 2) {
    e += firstMismatchBonus(a[i + 1], b[j - 1])
    e += firstMismatchBonus(b[l + 1], a[k - 1])
  }
  return e
}

function firstMismatchBonus(x: string, y: string): number {
  const p = x + y
  if (p === 'GA' || p === 'AG') return INTERNAL_GA_BONUS
  if (p === 'UU') return INTERNAL_UU_BONUS
  return 0
}

function loopDH(a: string, b: string, i: number, j: number, k: number, l: number): number {
  const n1 = k - i - 1
  const n2 = j - l - 1
  if (n1 === 0 && n2 === 0) {
    const v = stackDH(a[i], a[k], b[j], b[l])
    return Number.isFinite(v) ? v : 0
  }
  // Turner 2004 does not tabulate loop enthalpies at this granularity.
  // Loops contribute 0 to dH here; dH is used only for the optional salt
  // correction and this omission is documented in the methods export.
  return 0
}

/**
 * Minimum free energy hybrid of `mirnaSeq` (5'->3') with `targetSeq` (5'->3').
 * Returns the MFE structure and its traceback.
 */
export function duplexMFE(mirnaSeq: string, targetSeq: string): DuplexResult {
  const a = toRNA(mirnaSeq)
  const b = toRNA(targetSeq)
  const m = a.length
  const n = b.length
  if (m === 0 || n === 0) return { dG: 0, dH: 0, pairs: [], empty: true }

  // E[i][j] = MFE of the hybrid whose OUTERMOST pair is a[i]:b[j],
  // including the terminal penalty at the inner end of the helix.
  const E: Float64Array[] = Array.from({ length: m }, () => new Float64Array(n).fill(Infinity))
  // traceback: -1 means "this pair is the innermost"
  const TB: Int32Array[] = Array.from({ length: m }, () => new Int32Array(n).fill(-1))

  for (let i = m - 1; i >= 0; i--) {
    for (let j = 0; j < n; j++) {
      if (!canPair(a[i], b[j])) continue
      // innermost pair closes the helix here; anything 3' of it on the miRNA and
      // 5' of it on the target dangles off that end
      let best = terminalPenaltyDG(a[i], b[j]) + endBonusDG(i + 1 < m, j - 1 >= 0)
      let bestTb = -1
      const kMax = Math.min(m - 1, i + 1 + MAX_LOOP)
      for (let k = i + 1; k <= kMax; k++) {
        const n1 = k - i - 1
        const lMin = Math.max(0, j - 1 - (MAX_LOOP - n1))
        for (let l = j - 1; l >= lMin; l--) {
          if (!canPair(a[k], b[l])) continue
          const inner = E[k][l]
          if (!Number.isFinite(inner)) continue
          const e = loopDG(a, b, i, j, k, l) + inner
          if (e < best) { best = e; bestTb = k * n + l }
        }
      }
      E[i][j] = best
      TB[i][j] = bestTb
    }
  }

  // Close the helix: add initiation and the outer terminal penalty.
  let bestTotal = Infinity
  let start = -1
  for (let i = 0; i < m; i++) {
    for (let j = 0; j < n; j++) {
      if (!Number.isFinite(E[i][j])) continue
      const total = HELIX_INIT_DG + terminalPenaltyDG(a[i], b[j])
        + endBonusDG(i - 1 >= 0, j + 1 < n) + E[i][j]
      if (total < bestTotal) { bestTotal = total; start = i * n + j }
    }
  }

  if (start < 0 || bestTotal >= 0) {
    return { dG: 0, dH: 0, pairs: [], empty: true }
  }

  // Traceback
  const pairs: DuplexPair[] = []
  let cur = start
  while (cur >= 0) {
    const i = Math.floor(cur / n)
    const j = cur % n
    pairs.push({ m: i, t: j })
    cur = TB[i][j]
  }

  // Enthalpy along the recovered structure
  let dH = HELIX_INIT_DH
  dH += terminalPenaltyDH(a[pairs[0].m], b[pairs[0].t])
  const last = pairs[pairs.length - 1]
  dH += terminalPenaltyDH(a[last.m], b[last.t])
  for (let p = 0; p < pairs.length - 1; p++) {
    dH += loopDH(a, b, pairs[p].m, pairs[p].t, pairs[p + 1].m, pairs[p + 1].t)
  }

  return { dG: round2(bestTotal), dH: round2(dH), pairs, empty: false }
}

/**
 * Free energy of a fully specified helix (no loop search) — used by the unit
 * tests to reproduce the worked examples published in the NNDB.
 * `top` is 5'->3'; `bottom` is given 3'->5' so that bottom[i] pairs top[i].
 */
export function helixDG(top: string, bottom3to5: string, selfComplementary = false): number {
  const t = toRNA(top)
  const b = toRNA(bottom3to5)
  let e = HELIX_INIT_DG
  if (selfComplementary) e += 0.43
  if (isWeakEnd(t[0], b[0])) e += TERMINAL_AU_DG
  if (isWeakEnd(t[t.length - 1], b[b.length - 1])) e += TERMINAL_AU_DG
  for (let i = 0; i < t.length - 1; i++) e += stackDG(t[i], t[i + 1], b[i], b[i + 1])
  return round2(e)
}

export function helixDH(top: string, bottom3to5: string): number {
  const t = toRNA(top)
  const b = toRNA(bottom3to5)
  let e = HELIX_INIT_DH
  if (isWeakEnd(t[0], b[0])) e += TERMINAL_AU_DH
  if (isWeakEnd(t[t.length - 1], b[b.length - 1])) e += TERMINAL_AU_DH
  for (let i = 0; i < t.length - 1; i++) e += stackDH(t[i], t[i + 1], b[i], b[i + 1])
  return round2(e)
}

/**
 * Optional monovalent-salt adjustment (Owczarzy et al., Biochemistry 2008).
 *
 * HONEST LABEL: this parameterisation was fitted to DNA duplexes. RNA:RNA
 * duplexes have a related but not identical salt dependence, so this is an
 * approximation and it is OFF by default in the UI. MHV v1 applied an equation
 * that was neither Owczarzy's coefficients nor Owczarzy's functional form
 * (Owczarzy is an equation in 1/Tm, not an additive dG offset) while citing him.
 *
 * Derivation used here, which needs no strand concentration because it cancels:
 *   1/Tm(Na) = 1/Tm(1M) + c   =>   dS(Na) = dS(1M) + dH * c
 *   =>  dG(Na) = dG(1M) - T * dH * c
 */
export function saltAdjustDG(dG1M: number, dH: number, fGC: number, naMolar: number): number {
  if (!(naMolar > 0) || Math.abs(naMolar - 1) < 1e-9) return dG1M
  const ln = Math.log(naMolar)
  const c = (4.29 * fGC - 3.95) * 1e-5 * ln + 9.4e-6 * ln * ln
  return round2(dG1M - 310.15 * dH * c)
}

/** Boltzmann occupancy of a site at a given free ligand concentration. */
export function occupancy(dG: number, ligandMolar: number): number {
  const kd = Math.exp(dG / RT) // dG in kcal/mol, 1 M standard state
  return ligandMolar / (kd + ligandMolar)
}

/** Association constant in M^-1. */
export const ka = (dG: number): number => Math.exp(-dG / RT)

function round2(x: number): number {
  return Math.round(x * 100) / 100
}

/** Render a duplex as three aligned text rows for display and export. */
export function renderAlignment(
  mirnaSeq: string, targetSeq: string, res: DuplexResult,
): { mirna: string; bonds: string; target: string } {
  const a = toRNA(mirnaSeq)
  const b = toRNA(targetSeq)
  if (res.empty) return { mirna: '', bonds: '', target: '' }
  const pairs = res.pairs
  let rowM = ''
  let rowB = ''
  let rowT = ''
  for (let p = 0; p < pairs.length; p++) {
    const { m: i, t: j } = pairs[p]
    rowM += a[i]
    rowT += b[j]
    rowB += bondChar(a[i], b[j])
    if (p < pairs.length - 1) {
      const n1 = pairs[p + 1].m - i - 1
      const n2 = j - pairs[p + 1].t - 1
      const w = Math.max(n1, n2)
      for (let q = 0; q < w; q++) {
        rowM += q < n1 ? a[i + 1 + q] : '-'
        rowT += q < n2 ? b[j - 1 - q] : '-'
        rowB += ' '
      }
    }
  }
  return { mirna: rowM, bonds: rowB, target: rowT }
}

function bondChar(x: string, y: string): string {
  const p = x + y
  if (p === 'GC' || p === 'CG') return '|'
  if (p === 'AU' || p === 'UA') return '|'
  if (p === 'GU' || p === 'UG') return ':'
  return ' '
}
