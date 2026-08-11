/**
 * Turner 2004 RNA nearest-neighbour parameters.
 *
 * Sources (verified against the Nearest Neighbor Database, University of Rochester):
 *  - Watson–Crick stacks: Xia et al., Biochemistry 1998, 37:14719 (2-decimal precision)
 *  - GU stacks:           Turner 2004 / Chen et al., Biochemistry 2012, 51:3508
 *  - Loop initiation:     Mathews et al., PNAS 2004, 101:7287 (Turner 2004 rules)
 *  - https://rna.urmc.rochester.edu/NNDB/rna_2004/
 *
 * DESIGN NOTE — this table is deliberately declared as HALF the stacks and the
 * symmetric partners are generated programmatically. A nearest-neighbour stack and
 * its 180-degree rotation are the same physical object, so
 *      dG(5'XY3'/3'WZ5') === dG(5'ZW3'/3'YX5')
 * must hold by construction. MHV v1 hand-typed both halves and four entries
 * disagreed with their own mirror image (up to 4.44 kcal/mol in dH), which made
 * the reported energy depend on which strand the caller passed first.
 * `test/params.test.ts` asserts the invariant.
 */

export type Base = 'A' | 'C' | 'G' | 'U'

/** Helix initiation, Turner 2004. NNDB: dG37 = 4.09, dH = 3.61, dS = -1.5 e.u. */
export const HELIX_INIT_DG = 4.09
export const HELIX_INIT_DH = 3.61

/** Penalty applied once per helix end that is closed by an AU or GU pair. */
export const TERMINAL_AU_DG = 0.45
export const TERMINAL_AU_DH = 3.72

/** Entropic correction for a self-complementary duplex. */
export const SYMMETRY_DG = 0.43

/** Gas constant x 310.15 K, kcal/mol. */
export const RT = 0.0019872 * 310.15

/** Explicitly declared half of the stack table: "XY/WZ" = 5'-XY-3' / 3'-WZ-5'. */
const DECLARED_DG: Record<string, number> = {
  // --- Watson-Crick (Xia 1998) ---
  'AA/UU': -0.93,
  'AU/UA': -1.10,
  'UA/AU': -1.33,
  'CU/GA': -2.08,
  'CA/GU': -2.11,
  'GU/CA': -2.24,
  'GA/CU': -2.35,
  'CG/GC': -2.36,
  'GG/CC': -3.26,
  'GC/CG': -3.42,
  // --- GU-containing (Turner 2004 tables, NNDB) ---
  'AG/UU': -0.6,
  'AU/UG': -1.4,
  'CG/GU': -1.4,
  'CU/GG': -2.1,
  'GG/CU': -1.5,
  'GU/CG': -2.5,
  'GA/UU': -1.3,
  'GC/UG': -2.5,
  'GG/UC': -2.1,
  'GG/UU': -0.5,
  'GU/UA': -1.4,
  'GU/UG': +1.3,
  'UG/AU': -1.0,
  'UG/GU': +0.3,
  'UA/GU': -1.0,
  'UC/GG': -1.5,
}

const DECLARED_DH: Record<string, number> = {
  'AA/UU': -6.82,
  'AU/UA': -9.38,
  'UA/AU': -7.69,
  'CU/GA': -10.48,
  'CA/GU': -10.44,
  'GU/CA': -11.40,
  'GA/CU': -12.44,
  'CG/GC': -10.64,
  'GG/CC': -13.39,
  'GC/CG': -14.88,
  'AG/UU': -3.2,
  'AU/UG': -8.8,
  'CG/GU': -5.6,
  'CU/GG': -12.1,
  'GG/CU': -8.3,
  'GU/CG': -12.6,
  'GA/UU': -12.8,
  'GC/UG': -12.6,
  'GG/UC': -12.1,
  'GG/UU': -13.5,
  'GU/UA': -8.8,
  'GU/UG': -14.6,
  'UG/AU': -7.0,
  'UG/GU': -9.3,
  'UA/GU': -7.0,
  'UC/GG': -8.3,
}

/** "XY/WZ" -> "ZW/YX" (the same stack rotated 180 degrees). */
export function mirrorKey(key: string): string {
  const [top, bot] = key.split('/')
  return `${bot[1]}${bot[0]}/${top[1]}${top[0]}`
}

function expand(declared: Record<string, number>): Record<string, number> {
  const out: Record<string, number> = {}
  for (const [k, v] of Object.entries(declared)) {
    out[k] = v
    out[mirrorKey(k)] = v
  }
  return out
}

export const STACK_DG = expand(DECLARED_DG)
export const STACK_DH = expand(DECLARED_DH)
export const DECLARED_STACK_KEYS = Object.keys(DECLARED_DG)

const PAIRS = new Set(['AU', 'UA', 'GC', 'CG', 'GU', 'UG'])
export const canPair = (a: string, b: string): boolean => PAIRS.has(a + b)
export const isWC = (a: string, b: string): boolean =>
  a + b === 'AU' || a + b === 'UA' || a + b === 'GC' || a + b === 'CG'
export const isGU = (a: string, b: string): boolean => a + b === 'GU' || a + b === 'UG'
/** True for pairs that incur the terminal-AU/GU penalty at a helix end. */
export const isWeakEnd = (a: string, b: string): boolean => !(a + b === 'GC' || a + b === 'CG')

/**
 * Stack free energy for 5'-x1 x2-3' paired to 3'-y1 y2-5'.
 * Returns +Infinity when either pair is not a legal pair.
 */
export function stackDG(x1: string, x2: string, y1: string, y2: string): number {
  const v = STACK_DG[`${x1}${x2}/${y1}${y2}`]
  return v === undefined ? Infinity : v
}

export function stackDH(x1: string, x2: string, y1: string, y2: string): number {
  const v = STACK_DH[`${x1}${x2}/${y1}${y2}`]
  return v === undefined ? Infinity : v
}

/* ------------------------------------------------------------------ *
 * Loop initiation, Turner 2004. Index = loop size in nucleotides.
 * Beyond the tabulated maximum: dG(n) = dG(nMax) + 1.75 * RT * ln(n / nMax)
 * ------------------------------------------------------------------ */

const BULGE_INIT = [Infinity, 3.8, 2.8, 3.2, 3.6, 4.0, 4.4]
const INTERNAL_INIT = [
  Infinity, Infinity, Infinity, Infinity, 1.7, 1.8, 2.0, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8,
  2.9, 2.9, 3.0, 3.1, 3.1, 3.2, 3.3, 3.3, 3.4, 3.4, 3.5, 3.5, 3.5, 3.6, 3.6, 3.7, 3.7,
]
const HAIRPIN_INIT = [
  Infinity, Infinity, Infinity, 5.4, 5.6, 5.7, 5.4, 6.0, 5.5, 6.4, 6.5,
  6.6, 6.7, 6.8, 6.9, 6.9, 7.0, 7.1, 7.1, 7.2, 7.2, 7.3, 7.3, 7.4, 7.4,
  7.5, 7.5, 7.5, 7.6, 7.6, 7.7,
]

function lookupLoop(table: number[], n: number): number {
  if (n < table.length) return table[n]
  const last = table.length - 1
  return table[last] + 1.75 * RT * Math.log(n / last)
}

export const bulgeInitDG = (n: number): number => (n < 1 ? Infinity : lookupLoop(BULGE_INIT, n))
export const internalInitDG = (n: number): number => (n < 4 ? Infinity : lookupLoop(INTERNAL_INIT, n))
export const hairpinInitDG = (n: number): number => (n < 3 ? Infinity : lookupLoop(HAIRPIN_INIT, n))

/** Turner 2004 internal-loop asymmetry term, 0.6 per unit, capped at 3.0. */
export const ASYMMETRY_PER_NT = 0.6
export const ASYMMETRY_MAX = 3.0
/** Penalty per AU/GU closing pair of an internal or hairpin loop. */
export const LOOP_AU_GU_CLOSURE = 0.7
/** Bonus for a GA or UU first mismatch in an internal loop (Turner 2004). */
export const INTERNAL_GA_BONUS = -1.2
export const INTERNAL_UU_BONUS = -0.7

/**
 * End stabilisation of an intermolecular helix.
 *
 * Turner 2004 has full 4x4x6 terminal-mismatch and dangling-end tables. MHV uses
 * two averaged constants instead and says so, rather than shipping a partial
 * table and implying the full model. Benchmarked effect: without these terms MHV
 * ran +2.5 kcal/mol too weak against ViennaRNA on loop-containing duplexes; with
 * them the systematic bias drops to a few tenths (see bench/results/REPORT.md).
 *
 * TERMINAL_MISMATCH — unpaired nucleotides flank the terminal pair on BOTH
 *   strands, so they stack across the end of the helix.
 * DANGLING_END — unpaired nucleotides on one strand only.
 */
export const TERMINAL_MISMATCH_DG = -1.1
export const DANGLING_END_DG = -0.45
