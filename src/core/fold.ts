/**
 * Local secondary-structure folding, used to estimate target-site accessibility.
 *
 * SCOPE AND HONEST LIMITS — this is a Zuker/Turner minimum-free-energy fold with
 * hairpins, stacks, bulges, internal loops and a linear multiloop model over
 * Turner 2004 parameters. It deliberately omits: dangling ends, coaxial
 * stacking, special hairpin loops (triloop/tetraloop bonuses), the tabulated
 * 1x1/1x2/2x2 internal loops, and terminal-mismatch tables. It is therefore an
 * approximation of ViennaRNA/RNAstructure, not a replacement, and MHV reports
 * dG_open as a separate annotated column rather than folding it silently into
 * the interaction energy. The methods export states this verbatim.
 *
 * Accessibility is defined the way RNAup defines it:
 *     dG_open = MFE(sequence with the site forced unpaired) - MFE(sequence)
 * which is >= 0 and is the work needed to expose the site.
 */

import {
  stackDG, canPair, isWeakEnd, TERMINAL_AU_DG,
  bulgeInitDG, internalInitDG, hairpinInitDG,
  ASYMMETRY_PER_NT, ASYMMETRY_MAX, LOOP_AU_GU_CLOSURE,
} from './params'
import { toRNA } from './thermo'

const MAX_LOOP = 30
const MIN_HAIRPIN = 3

/** Linear multiloop model (ViennaRNA rna_turner2004.par ML_params). */
const ML_CLOSING = 9.3
const ML_BRANCH = -0.9
const ML_UNPAIRED = 0.0

const INF = 1e9

export interface FoldResult {
  mfe: number
  structure: string
}

interface Ctx {
  s: string
  n: number
  blocked: Uint8Array
}

function hairpinDG(c: Ctx, i: number, j: number): number {
  const size = j - i - 1
  if (size < MIN_HAIRPIN) return INF
  let e = hairpinInitDG(size)
  if (isWeakEnd(c.s[i], c.s[j])) e += LOOP_AU_GU_CLOSURE
  return e
}

function interiorDG(c: Ctx, i: number, j: number, k: number, l: number): number {
  const n1 = k - i - 1
  const n2 = j - l - 1
  if (n1 === 0 && n2 === 0) {
    const v = stackDG(c.s[i], c.s[k], c.s[j], c.s[l])
    return Number.isFinite(v) ? v : INF
  }
  if (n1 === 0 || n2 === 0) {
    const size = n1 + n2
    let e = bulgeInitDG(size)
    if (size === 1) {
      const st = stackDG(c.s[i], c.s[k], c.s[j], c.s[l])
      e += Number.isFinite(st) ? st : 0
    } else {
      if (isWeakEnd(c.s[i], c.s[j])) e += TERMINAL_AU_DG
      if (isWeakEnd(c.s[k], c.s[l])) e += TERMINAL_AU_DG
    }
    return e
  }
  const size = n1 + n2
  if (size > MAX_LOOP) return INF
  let e = internalInitDG(size)
  e += Math.min(ASYMMETRY_MAX, ASYMMETRY_PER_NT * Math.abs(n1 - n2))
  if (isWeakEnd(c.s[i], c.s[j])) e += LOOP_AU_GU_CLOSURE
  if (isWeakEnd(c.s[k], c.s[l])) e += LOOP_AU_GU_CLOSURE
  return e
}

function pairable(c: Ctx, i: number, j: number): boolean {
  if (c.blocked[i] || c.blocked[j]) return false
  return j - i - 1 >= MIN_HAIRPIN && canPair(c.s[i], c.s[j])
}

/**
 * Zuker MFE. `blocked` marks positions that must remain unpaired.
 */
export function fold(seq: string, blocked?: Uint8Array): FoldResult {
  const s = toRNA(seq)
  const n = s.length
  const c: Ctx = { s, n, blocked: blocked ?? new Uint8Array(n) }
  if (n < 5) return { mfe: 0, structure: '.'.repeat(n) }

  const V = new Float64Array(n * n).fill(INF)
  const WM = new Float64Array(n * n).fill(INF)

  for (let d = MIN_HAIRPIN + 1; d < n; d++) {
    for (let i = 0; i + d < n; i++) {
      const j = i + d
      const idx = i * n + j

      if (pairable(c, i, j)) {
        let best = hairpinDG(c, i, j)
        const kMax = Math.min(j - MIN_HAIRPIN - 1, i + MAX_LOOP + 1)
        for (let k = i + 1; k <= kMax; k++) {
          const n1 = k - i - 1
          const lMin = Math.max(k + MIN_HAIRPIN + 1, j - 1 - (MAX_LOOP - n1))
          for (let l = j - 1; l >= lMin; l--) {
            const vi = V[k * n + l]
            if (vi >= INF) continue
            const e = interiorDG(c, i, j, k, l) + vi
            if (e < best) best = e
          }
        }
        // multiloop closed by (i,j): at least two branches inside
        for (let h = i + 2; h < j - 1; h++) {
          const a = WM[(i + 1) * n + (h - 1)]
          const b = WM[h * n + (j - 1)]
          if (a >= INF || b >= INF) continue
          const e = a + b + ML_CLOSING + ML_BRANCH
            + (isWeakEnd(s[i], s[j]) ? TERMINAL_AU_DG : 0)
          if (e < best) best = e
        }
        V[idx] = best
      }

      // WM: at least one branch in i..j
      let wm = INF
      if (V[idx] < INF) {
        wm = V[idx] + ML_BRANCH + (isWeakEnd(s[i], s[j]) ? TERMINAL_AU_DG : 0)
      }
      if (i + 1 <= j && WM[(i + 1) * n + j] < INF) wm = Math.min(wm, WM[(i + 1) * n + j] + ML_UNPAIRED)
      if (j - 1 >= i && WM[i * n + (j - 1)] < INF) wm = Math.min(wm, WM[i * n + (j - 1)] + ML_UNPAIRED)
      for (let h = i + 1; h <= j; h++) {
        const a = WM[i * n + (h - 1)]
        const b = WM[h * n + j]
        if (a < INF && b < INF) wm = Math.min(wm, a + b)
      }
      WM[idx] = wm
    }
  }

  // External loop
  const W = new Float64Array(n + 1).fill(0)
  const back = new Int32Array(n + 1).fill(-1)
  for (let j = 0; j < n; j++) {
    let best = W[j] // j unpaired
    let bi = -1
    for (let i = 0; i <= j - MIN_HAIRPIN - 1; i++) {
      const v = V[i * n + j]
      if (v >= INF) continue
      const e = (i > 0 ? W[i] : 0) + v + (isWeakEnd(s[i], s[j]) ? TERMINAL_AU_DG : 0)
      if (e < best) { best = e; bi = i }
    }
    W[j + 1] = best
    back[j + 1] = bi
  }

  const structure = traceback(c, V, WM, W, back)
  return { mfe: Math.round(W[n] * 100) / 100, structure }
}

function traceback(
  c: Ctx, V: Float64Array, WM: Float64Array, W: Float64Array, back: Int32Array,
): string {
  const { s, n } = c
  const out = new Array<string>(n).fill('.')
  const stack: Array<[number, number, 'V' | 'WM']> = []

  let j = n
  while (j > 0) {
    const i = back[j]
    if (i < 0) { j-- ; continue }
    stack.push([i, j - 1, 'V'])
    j = i
  }

  let guard = 0
  while (stack.length && guard++ < 200000) {
    const [i, jj, kind] = stack.pop()!
    if (i >= jj) continue
    if (kind === 'V') {
      out[i] = '('
      out[jj] = ')'
      const target = V[i * n + jj]
      if (Math.abs(target - hairpinDG(c, i, jj)) < 1e-9) continue
      let done = false
      const kMax = Math.min(jj - MIN_HAIRPIN - 1, i + MAX_LOOP + 1)
      for (let k = i + 1; k <= kMax && !done; k++) {
        const n1 = k - i - 1
        const lMin = Math.max(k + MIN_HAIRPIN + 1, jj - 1 - (MAX_LOOP - n1))
        for (let l = jj - 1; l >= lMin; l--) {
          const vi = V[k * n + l]
          if (vi >= INF) continue
          if (Math.abs(interiorDG(c, i, jj, k, l) + vi - target) < 1e-9) {
            stack.push([k, l, 'V'])
            done = true
            break
          }
        }
      }
      if (done) continue
      for (let h = i + 2; h < jj - 1; h++) {
        const a = WM[(i + 1) * n + (h - 1)]
        const b = WM[h * n + (jj - 1)]
        if (a >= INF || b >= INF) continue
        const e = a + b + ML_CLOSING + ML_BRANCH + (isWeakEnd(s[i], s[jj]) ? TERMINAL_AU_DG : 0)
        if (Math.abs(e - target) < 1e-9) {
          stack.push([i + 1, h - 1, 'WM'])
          stack.push([h, jj - 1, 'WM'])
          break
        }
      }
    } else {
      const target = WM[i * n + jj]
      const vHere = V[i * n + jj] < INF
        ? V[i * n + jj] + ML_BRANCH + (isWeakEnd(s[i], s[jj]) ? TERMINAL_AU_DG : 0)
        : INF
      if (Math.abs(vHere - target) < 1e-9) { stack.push([i, jj, 'V']); continue }
      if (WM[(i + 1) * n + jj] < INF && Math.abs(WM[(i + 1) * n + jj] + ML_UNPAIRED - target) < 1e-9) {
        stack.push([i + 1, jj, 'WM']); continue
      }
      if (WM[i * n + (jj - 1)] < INF && Math.abs(WM[i * n + (jj - 1)] + ML_UNPAIRED - target) < 1e-9) {
        stack.push([i, jj - 1, 'WM']); continue
      }
      for (let h = i + 1; h <= jj; h++) {
        const a = WM[i * n + (h - 1)]
        const b = WM[h * n + jj]
        if (a < INF && b < INF && Math.abs(a + b - target) < 1e-9) {
          stack.push([i, h - 1, 'WM'])
          stack.push([h, jj, 'WM'])
          break
        }
      }
    }
  }
  return out.join('')
}

export interface Accessibility {
  dgOpen: number
  windowStructure: string
  windowStart: number
  pairedFractionInSite: number
  tier: 'high' | 'medium' | 'low'
}

/**
 * dG_open for target positions [start, end] inclusive, computed in a local
 * window of +/- `flank` nucleotides.
 */
export function accessibility(
  target: string, start: number, end: number, flank = 40,
): Accessibility {
  const s = toRNA(target)
  const w0 = Math.max(0, start - flank)
  const w1 = Math.min(s.length - 1, end + flank)
  const win = s.slice(w0, w1 + 1)
  const free = fold(win)

  const blocked = new Uint8Array(win.length)
  for (let i = start - w0; i <= end - w0; i++) if (i >= 0 && i < win.length) blocked[i] = 1
  const constrained = fold(win, blocked)

  const dgOpen = Math.max(0, Math.round((constrained.mfe - free.mfe) * 100) / 100)
  let paired = 0
  let total = 0
  for (let i = start - w0; i <= end - w0; i++) {
    if (i < 0 || i >= win.length) continue
    total++
    if (free.structure[i] !== '.') paired++
  }
  const frac = total ? paired / total : 0
  const tier: Accessibility['tier'] = dgOpen < 2 ? 'high' : dgOpen < 6 ? 'medium' : 'low'

  return {
    dgOpen,
    windowStructure: free.structure,
    windowStart: w0,
    pairedFractionInSite: frac,
    tier,
  }
}
