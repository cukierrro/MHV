/**
 * Seed-type classification.
 *
 * Coordinate convention used throughout MHV v2: a site is anchored by `a1`,
 * the index in the target (5'->3') that faces miRNA position 1. Because the
 * duplex is antiparallel, miRNA position k (1-based) faces target index
 * `a1 - (k - 1)`. Everything else is derived from that single anchor, which
 * removes the class of off-by-one/mirrored-register bug that MHV v1 had in
 * both `classifySeedSite` and `calcDG_1M`.
 */

import { isWC, isGU } from './params'
import { toRNA } from './thermo'

export type SeedType =
  | '8mer' | '7mer-m8' | '7mer-A1' | '6mer' | 'offset-6mer'
  | 'centered' | 'nucleation-bulge' | '3-compensatory' | 'none'

export const CANONICAL: SeedType[] = ['8mer', '7mer-m8', '7mer-A1', '6mer']

/** Ranking used for sorting and for the default confidence tiers. */
export const SEED_RANK: Record<SeedType, number> = {
  '8mer': 6, '7mer-m8': 5, '7mer-A1': 4, '6mer': 3,
  'offset-6mer': 2, centered: 2, 'nucleation-bulge': 2, '3-compensatory': 2, none: 0,
}

export interface SeedCall {
  type: SeedType
  /** number of Watson-Crick pairs within miRNA positions 2-8 */
  seedWC: number
  /** number of G:U wobbles within miRNA positions 2-8 */
  seedGU: number
  /** true when miRNA positions 13-16 contribute >= 3 WC pairs */
  supplementary3p: boolean
}

function facing(a1: number, k: number): number {
  return a1 - (k - 1)
}

/** Does miRNA position k (1-based) form a Watson-Crick pair at this site? */
function wcAt(mir: string, tgt: string, a1: number, k: number): boolean {
  const ti = facing(a1, k)
  if (ti < 0 || ti >= tgt.length || k > mir.length) return false
  return isWC(mir[k - 1], tgt[ti])
}

function guAt(mir: string, tgt: string, a1: number, k: number): boolean {
  const ti = facing(a1, k)
  if (ti < 0 || ti >= tgt.length || k > mir.length) return false
  return isGU(mir[k - 1], tgt[ti])
}

export function classifySite(
  mirnaSeq: string, targetSeq: string, a1: number,
  opts: { allowGUInSeed?: boolean; maxGUInSeed?: number } = {},
): SeedCall {
  const mir = toRNA(mirnaSeq)
  const tgt = toRNA(targetSeq)
  const allowGU = opts.allowGUInSeed ?? false
  const maxGU = opts.maxGUInSeed ?? 1

  let seedWC = 0
  let seedGU = 0
  for (let k = 2; k <= 8; k++) {
    if (wcAt(mir, tgt, a1, k)) seedWC++
    else if (guAt(mir, tgt, a1, k)) seedGU++
  }

  const ok = (k: number) => wcAt(mir, tgt, a1, k) || (allowGU && guAt(mir, tgt, a1, k))
  const m2_7 = ok(2) && ok(3) && ok(4) && ok(5) && ok(6) && ok(7)
  const m3_8 = ok(3) && ok(4) && ok(5) && ok(6) && ok(7) && ok(8)
  const m8 = ok(8)
  const a1Match = tgt[a1] === 'A'

  let supp = 0
  for (let k = 13; k <= 16; k++) if (wcAt(mir, tgt, a1, k)) supp++
  const supplementary3p = supp >= 3

  const guOk = allowGU ? seedGU <= maxGU : seedGU === 0

  let type: SeedType = 'none'
  if (m2_7 && guOk) {
    if (m8 && a1Match) type = '8mer'
    else if (m8) type = '7mer-m8'
    else if (a1Match) type = '7mer-A1'
    else type = '6mer'
  } else if (m3_8 && guOk) {
    type = 'offset-6mer'
  } else {
    // Non-canonical: centered site — 11 contiguous WC pairs over positions 4-15
    let run = 0
    let best = 0
    for (let k = 4; k <= 15; k++) {
      if (wcAt(mir, tgt, a1, k)) { run++; best = Math.max(best, run) } else run = 0
    }
    if (best >= 11) type = 'centered'
    else if (supplementary3p && seedWC >= 4) type = '3-compensatory'
  }

  return { type, seedWC, seedGU, supplementary3p }
}

/**
 * Enumerate every anchor position at which the given miRNA has at least a
 * 6mer-class site. Fast path: literal search for the reverse complement of
 * miRNA positions 2-7, then classify.
 */
export function findSeedAnchors(mirnaSeq: string, targetSeq: string): number[] {
  const mir = toRNA(mirnaSeq)
  const tgt = toRNA(targetSeq)
  if (mir.length < 8) return []
  const comp: Record<string, string> = { A: 'U', U: 'A', G: 'C', C: 'G' }
  // target motif facing miRNA positions 2-7, written 5'->3'
  let motif = ''
  for (let k = 7; k >= 2; k--) motif += comp[mir[k - 1]]
  const anchors: number[] = []
  let from = 0
  for (;;) {
    const idx = tgt.indexOf(motif, from)
    if (idx < 0) break
    // motif occupies target indices idx .. idx+5, which face miRNA positions 7..2
    // so the index facing position 1 is idx + 6
    const a1 = idx + 6
    if (a1 < tgt.length) anchors.push(a1)
    from = idx + 1
  }
  return anchors
}

/** Reverse-complement motif for a given miRNA seed span, for display/export. */
export function seedMotif(mirnaSeq: string, from = 2, to = 8): string {
  const mir = toRNA(mirnaSeq)
  const comp: Record<string, string> = { A: 'U', U: 'A', G: 'C', C: 'G' }
  let motif = ''
  for (let k = to; k >= from; k--) motif += comp[mir[k - 1]] ?? 'N'
  return motif
}
