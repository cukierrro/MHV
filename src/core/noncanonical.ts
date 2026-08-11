/**
 * Non-canonical site discovery.
 *
 * WHY THIS FILE EXISTS
 * --------------------
 * MHV v1 advertised non-canonical site detection ("centered >=11 WC,
 * 3'-compensatory") and v2 inherited the classifier. Both were unreachable
 * code: discovery searched only for the reverse complement of miRNA positions
 * 2-7, so an anchor was created only where a canonical 6mer core already
 * existed. A site whose defining property is the *absence* of a canonical seed
 * could never be found. Measured on the CLASH positives, `centered` was
 * returned zero times.
 *
 * That matters more than it sounds. Benchmark B5 showed that a canonical seed
 * site is present in only 21-39% of miRNA-target pairs that were physically
 * captured together inside Argonaute. The majority of real interactions are
 * non-canonical, so this was the single largest blind spot in the tool.
 *
 * WHAT IS DETECTED HERE
 * ---------------------
 * Discovery walks every anchor position instead of only seed matches, and adds
 * three classes with published definitions:
 *
 *  - centered            11-12 contiguous Watson-Crick pairs across miRNA
 *                        positions 4-15, no canonical seed and no 3' pairing
 *                        requirement. Shin et al., Mol Cell 2010;38:789.
 *  - nucleation-bulge    seed pairing interrupted by a single bulged target
 *                        nucleotide, classically a G, between miRNA positions
 *                        5 and 6. Chi, Hannon & Darnell, NSMB 2012;19:321.
 *  - 3'-compensatory     an imperfect seed rescued by extensive pairing to the
 *                        miRNA 3' half. Bartel, Cell 2009;136:215; the
 *                        lin-4/lin-14 architecture.
 *
 * COST: O(target length x miRNA length) per miRNA instead of a substring
 * search, so it is opt-in. The UI reports which mode produced a result, and
 * the null model uses the same mode as the observation — otherwise the
 * comparison would be meaningless.
 */

import { isWC, isGU } from './params'
import { toRNA } from './thermo'
import { classifySite, type SeedType, type SeedCall } from './seed'

export type NonCanonicalType = 'centered' | 'nucleation-bulge' | '3-compensatory'

export interface AnchorHit {
  anchor: number
  call: SeedCall
  /** how the anchor was found */
  discovery: 'canonical' | NonCanonicalType
}

function pairAt(mir: string, tgt: string, a1: number, k: number, allowGU: boolean): boolean {
  const ti = a1 - (k - 1)
  if (ti < 0 || ti >= tgt.length || k > mir.length) return false
  return isWC(mir[k - 1], tgt[ti]) || (allowGU && isGU(mir[k - 1], tgt[ti]))
}

/** Longest run of contiguous WC pairs within a 1-based miRNA position range. */
function longestRun(mir: string, tgt: string, a1: number, from: number, to: number): number {
  let run = 0
  let best = 0
  for (let k = from; k <= to; k++) {
    if (pairAt(mir, tgt, a1, k, false)) { run++; if (run > best) best = run } else run = 0
  }
  return best
}

function countPairs(mir: string, tgt: string, a1: number, from: number, to: number): number {
  let n = 0
  for (let k = from; k <= to; k++) if (pairAt(mir, tgt, a1, k, false)) n++
  return n
}

/**
 * Centered site: >= 11 contiguous Watson-Crick pairs over miRNA positions 4-15,
 * without a canonical seed match.
 */
export function isCentered(mir: string, tgt: string, a1: number): boolean {
  return longestRun(mir, tgt, a1, 4, 15) >= 11
}

/**
 * 3'-compensatory: the seed is imperfect but the miRNA 3' half pairs extensively.
 * Requires >= 4 of positions 2-8 paired and >= 7 contiguous pairs in 12-19.
 */
export function isThreePrimeCompensatory(mir: string, tgt: string, a1: number): boolean {
  const seed = countPairs(mir, tgt, a1, 2, 8)
  if (seed < 4 || seed === 7) return false
  return longestRun(mir, tgt, a1, 12, Math.min(19, mir.length)) >= 7
}

/**
 * Nucleation bulge: miRNA positions 2-7 pair, but only if one target nucleotide
 * between the pairs opposite miRNA positions 5 and 6 is bulged out. Returns the
 * bulged target index, or -1.
 */
export function nucleationBulge(mir: string, tgt: string, a1: number): number {
  // positions 2-5 pair normally; the target is then shifted by one for 6-7
  for (let k = 2; k <= 5; k++) if (!pairAt(mir, tgt, a1, k, false)) return -1
  for (let k = 6; k <= 8; k++) {
    const ti = a1 - (k - 1) - 1 // one extra target base consumed by the bulge
    if (ti < 0 || ti >= tgt.length || k > mir.length) return -1
    if (!isWC(mir[k - 1], tgt[ti])) return k === 8 ? a1 - 4 : -1
  }
  return a1 - 4
}

/**
 * Exhaustive anchor discovery. Every position is classified; canonical sites are
 * reported as before, non-canonical classes only where no canonical call exists
 * at the same anchor.
 */
export function findAllAnchors(
  mirnaSeq: string, targetSeq: string,
  opts: { allowGUInSeed?: boolean; nonCanonical?: boolean } = {},
): AnchorHit[] {
  const mir = toRNA(mirnaSeq)
  const tgt = toRNA(targetSeq)
  const hits: AnchorHit[] = []
  if (mir.length < 8) return hits
  const canonical = new Set<SeedType>(['8mer', '7mer-m8', '7mer-A1', '6mer', 'offset-6mer'])

  for (let a1 = 0; a1 < tgt.length; a1++) {
    const call = classifySite(mir, tgt, a1, { allowGUInSeed: opts.allowGUInSeed })
    if (canonical.has(call.type)) {
      hits.push({ anchor: a1, call, discovery: 'canonical' })
      continue
    }
    if (!opts.nonCanonical) continue

    if (isCentered(mir, tgt, a1)) {
      hits.push({ anchor: a1, call: { ...call, type: 'centered' }, discovery: 'centered' })
    } else if (nucleationBulge(mir, tgt, a1) >= 0) {
      hits.push({
        anchor: a1,
        call: { ...call, type: 'nucleation-bulge' as SeedType },
        discovery: 'nucleation-bulge',
      })
    } else if (isThreePrimeCompensatory(mir, tgt, a1)) {
      hits.push({
        anchor: a1,
        call: { ...call, type: '3-compensatory' },
        discovery: '3-compensatory',
      })
    }
  }
  return hits
}

/**
 * Ordinal score used for ranking and for the AUC benchmark.
 * Canonical classes keep their established efficacy ordering; non-canonical
 * classes sit below 6mer, which is where the measured evidence puts them.
 */
export const SITE_SCORE: Record<string, number> = {
  '8mer': 4,
  '7mer-m8': 3,
  '7mer-A1': 2,
  '6mer': 1,
  'offset-6mer': 0.6,
  centered: 0.8,
  'nucleation-bulge': 0.7,
  '3-compensatory': 0.6,
  none: 0,
}
