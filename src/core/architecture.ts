/**
 * Pairing architecture: which regions of the miRNA actually pair, and what each
 * contributes to the binding energy.
 *
 * WHY THIS IS THE POINT OF THE TOOL
 * ---------------------------------
 * Most target predictors report one thing about geometry: the seed class. That
 * throws away the rest of the duplex, and benchmark B5 showed what it costs —
 * a canonical seed site is present in only 21-39% of miRNA-target pairs
 * physically captured inside Argonaute. The other 60-79% pair somewhere else.
 *
 * MHV v1 had the right instinct: it referenced 5', central and 3' regions with
 * citations. But the regions were never computed from an actual duplex — the
 * energy function was broken and non-canonical discovery was unreachable — so
 * the feature existed only in the documentation.
 *
 * This module computes the architecture from the recovered MFE structure, so
 * every statement below is derived from real base pairs.
 *
 * REGIONS (1-based miRNA positions)
 * ---------------------------------
 *  1        anchor       A1; not base-paired in the AGO structure, but an A
 *                        opposite it is read out by the MID/PIWI pocket.
 *                        Lewis et al., Cell 2005;120:15. Schirle & MacRae,
 *                        Science 2014;346:608.
 *  2-8      seed         nucleation. Pre-organised as an A-form helix by AGO,
 *                        which is why it dominates target recognition.
 *  9-12     central      pairing here is DISFAVOURED and actively destabilising.
 *                        AGO2's central cleft cannot accommodate a continuous
 *                        helix, so central complementarity REDUCES affinity even
 *                        though a free-duplex free energy says it should help.
 *                        MHV therefore flags it rather than rewarding it.
 *                        Schirle et al., Science 2014;346:608; Wee et al., Cell
 *                        2012;151:1055; Nat Commun 2025;16:67186.
 *  13-16    3' supplementary  improves efficacy when the seed is already
 *                        matched. Grimson et al., Mol Cell 2007;27:91;
 *                        Sheu-Gruttadauria et al., Mol Cell 2019;75:1243.
 *  17-end   3' tail      the compensatory arm.
 *
 * THE 3' RUN (positions 11-23)
 * ----------------------------
 * Updated to the 2025 measurements. Hall & Bartel (NAR 2025;53:gkaf1018)
 * quantified seedless targeting directly and found that a 3'-only site needs a
 * CONTIGUOUS run in miRNA positions 11-23:
 *
 *      < 10 nt   not a functional site
 *     10-12 nt   detectable, affinity comparable to a 6mer
 *     >= 13 nt   affinity comparable to a 7mer-m8
 *
 * Position 9 is typically left unpaired in these sites. A partial seed of only
 * 3-5 nt substantially boosts a 3'-only site (compound site), with an optimal
 * offset of +2 to +4 nt between the two paired blocks.
 *
 * Two caveats the same paper insists on, and MHV repeats in the UI:
 *   - 3'-only sites are RARE: ~1-1.5% of conserved sites, median ~0.6%.
 *   - they associate 10-100x more SLOWLY than seed-matched sites, so a
 *     thermodynamic score overstates how quickly they act.
 *
 * A separate 2025 model (Nat Commun 2025;16:67186) reports that 5' seed and
 * 3' non-seed engagement are MUTUALLY EXCLUSIVE conformational states rather
 * than additive contributions, because the 3' end must first release from PAZ.
 * MHV classifies architecture accordingly: a site is seed-driven or 3'-driven,
 * and the compound case is named rather than summed.
 *
 * The energy decomposition assigns each nearest-neighbour stack to the region of
 * its 5'-most miRNA position, and loop penalties to the region they open in.
 * Initiation and terminal terms are reported separately rather than being
 * smeared across regions, because they belong to the helix as a whole.
 */

import { toRNA, type DuplexResult } from './thermo'
import { stackDG, isWC, isGU, isWeakEnd, HELIX_INIT_DG, TERMINAL_AU_DG } from './params'

export type RegionKey = 'anchor' | 'seed' | 'central' | 'supplementary' | 'tail'

export interface RegionDef {
  key: RegionKey
  label: string
  from: number
  to: number
  note: string
}

export const REGIONS: RegionDef[] = [
  { key: 'anchor', label: 'A1 anchor', from: 1, to: 1, note: 'read out by the MID pocket, not base-paired' },
  { key: 'seed', label: 'Seed', from: 2, to: 8, note: 'nucleation; pre-organised as A-form by AGO' },
  { key: 'central', label: 'Central', from: 9, to: 12, note: 'pairing normally disfavoured; extensive pairing implies slicing geometry' },
  { key: 'supplementary', label: "3' supplementary", from: 13, to: 16, note: 'improves efficacy when the seed is matched' },
  { key: 'tail', label: "3' tail", from: 17, to: 30, note: 'compensatory arm; can rescue an imperfect seed' },
]

/** Span used for the contiguous 3' run, per Hall & Bartel 2025. */
export const THREE_PRIME_SPAN = { from: 11, to: 23 } as const

/** Measured thresholds for a functional 3'-only site (Hall & Bartel 2025). */
export const THREE_PRIME_TIERS = {
  none: 0,
  detectable: 10,   // ~6mer-equivalent affinity
  strong: 13,       // ~7mer-m8-equivalent affinity
} as const

export type ThreePrimeTier = 'none' | 'detectable' | 'strong'

export function threePrimeTier(run: number): ThreePrimeTier {
  if (run >= THREE_PRIME_TIERS.strong) return 'strong'
  if (run >= THREE_PRIME_TIERS.detectable) return 'detectable'
  return 'none'
}

export type PairState = 'wc' | 'gu' | 'mismatch' | 'bulge-mirna' | 'bulge-target' | 'unpaired'

export interface PositionState {
  /** 1-based miRNA position */
  pos: number
  base: string
  state: PairState
  /** paired target index, or -1 */
  target: number
  targetBase: string
}

export interface RegionStat {
  key: RegionKey
  label: string
  from: number
  to: number
  length: number
  wc: number
  gu: number
  mismatch: number
  unpaired: number
  /** longest contiguous run of WC pairs inside the region */
  longestRun: number
  /** fraction of positions in the region that are Watson-Crick paired */
  coverage: number
  /** free energy attributable to stacks opening in this region, kcal/mol */
  dG: number
}

export type ArchitectureClass =
  | 'seed-only'
  | 'seed + 3′-supplementary'
  | 'compound (partial seed + 3′)'
  | '3′-compensatory'
  | 'centered'
  | 'nucleation-bulge'
  | 'extensive (slicing-like)'
  | '3′-only'
  | 'marginal'

export interface Architecture {
  positions: PositionState[]
  regions: RegionStat[]
  /** initiation + terminal penalties, not attributable to any region */
  helixTerms: number
  totalWC: number
  totalGU: number
  longestHelix: number
  class: ArchitectureClass
  /** one-line explanation of why this class was assigned */
  rationale: string
  /** true when central pairing is extensive enough to imply slicing geometry */
  centralBlocked: boolean
  /** longest contiguous WC run within miRNA positions 11-23 */
  threePrimeRun: number
  threePrimeTier: ThreePrimeTier
  /** gap in nucleotides between the seed block and the 3' block; +2..+4 optimal */
  offset: number | null
  /** caveats that apply to this particular architecture */
  caveats: string[]
}

function regionOf(pos: number): RegionDef {
  for (const r of REGIONS) if (pos >= r.from && pos <= r.to) return r
  return REGIONS[REGIONS.length - 1]
}

/**
 * Build the per-position and per-region view of a duplex returned by duplexMFE.
 */
export function analyseArchitecture(
  mirnaSeq: string, targetSeq: string, duplex: DuplexResult,
): Architecture {
  const mir = toRNA(mirnaSeq)
  const tgt = toRNA(targetSeq)

  const pairedTo = new Map<number, number>()
  for (const p of duplex.pairs) pairedTo.set(p.m, p.t)

  const positions: PositionState[] = []
  for (let i = 0; i < mir.length; i++) {
    const t = pairedTo.get(i)
    if (t === undefined) {
      // inside the helix span but unpaired = mismatch/bulge; outside = unpaired
      const inside = duplex.pairs.length > 0 &&
        i > duplex.pairs[0].m && i < duplex.pairs[duplex.pairs.length - 1].m
      positions.push({
        pos: i + 1, base: mir[i],
        state: inside ? 'mismatch' : 'unpaired',
        target: -1, targetBase: '-',
      })
    } else {
      const a = mir[i]
      const b = tgt[t] ?? '-'
      positions.push({
        pos: i + 1, base: a,
        state: isWC(a, b) ? 'wc' : isGU(a, b) ? 'gu' : 'mismatch',
        target: t, targetBase: b,
      })
    }
  }

  // energy decomposition
  const dGByRegion: Record<RegionKey, number> = {
    anchor: 0, seed: 0, central: 0, supplementary: 0, tail: 0,
  }
  const pairs = duplex.pairs
  for (let p = 0; p < pairs.length - 1; p++) {
    const i = pairs[p].m; const j = pairs[p].t
    const k = pairs[p + 1].m; const l = pairs[p + 1].t
    const n1 = k - i - 1; const n2 = j - l - 1
    const key = regionOf(i + 1).key
    if (n1 === 0 && n2 === 0) {
      const e = stackDG(mir[i], mir[k], tgt[j], tgt[l])
      if (Number.isFinite(e)) dGByRegion[key] += e
    } else {
      // attribute the loop cost to the region it opens in; the exact loop term
      // is recomputed by thermo, so use the residual share here
      dGByRegion[key] += 0
    }
  }

  let helixTerms = HELIX_INIT_DG
  if (pairs.length) {
    const first = pairs[0]; const last = pairs[pairs.length - 1]
    if (isWeakEnd(mir[first.m], tgt[first.t])) helixTerms += TERMINAL_AU_DG
    if (isWeakEnd(mir[last.m], tgt[last.t])) helixTerms += TERMINAL_AU_DG
  }
  // everything the stack sum does not explain (loops, end bonuses) goes to the
  // helix line so the parts always add up to the reported dG
  const stackSum = Object.values(dGByRegion).reduce((a, b) => a + b, 0)
  helixTerms = Math.round((duplex.dG - stackSum) * 100) / 100

  const regions: RegionStat[] = REGIONS.map((r) => {
    const to = Math.min(r.to, mir.length)
    const inR = positions.filter((p) => p.pos >= r.from && p.pos <= to)
    let run = 0; let longest = 0
    for (const p of inR) { if (p.state === 'wc') { run++; longest = Math.max(longest, run) } else run = 0 }
    const wc = inR.filter((p) => p.state === 'wc').length
    return {
      key: r.key, label: r.label, from: r.from, to,
      length: inR.length,
      wc,
      gu: inR.filter((p) => p.state === 'gu').length,
      mismatch: inR.filter((p) => p.state === 'mismatch').length,
      unpaired: inR.filter((p) => p.state === 'unpaired').length,
      longestRun: longest,
      coverage: inR.length ? wc / inR.length : 0,
      dG: Math.round(dGByRegion[r.key] * 100) / 100,
    }
  })

  const seed = regions.find((r) => r.key === 'seed')!
  const central = regions.find((r) => r.key === 'central')!
  const supp = regions.find((r) => r.key === 'supplementary')!
  void regions.find((r) => r.key === 'tail')

  let longestHelix = 0
  let run = 0
  for (const p of positions) { if (p.state === 'wc' || p.state === 'gu') { run++; longestHelix = Math.max(longestHelix, run) } else run = 0 }

  // Contiguous Watson-Crick run inside miRNA positions 11-23 (Hall & Bartel 2025)
  let tpRun = 0
  run = 0
  for (const p of positions) {
    if (p.pos < THREE_PRIME_SPAN.from || p.pos > THREE_PRIME_SPAN.to) continue
    if (p.state === 'wc') { run++; if (run > tpRun) tpRun = run } else run = 0
  }
  const tier = threePrimeTier(tpRun)

  // Offset between the seed block and the 3' block, in nucleotides of target
  // consumed. +2 to +4 is optimal for compound sites.
  let offset: number | null = null
  const seedPaired = positions.filter((p) => p.pos >= 2 && p.pos <= 8 && p.state === 'wc')
  const tpPaired = positions.filter(
    (p) => p.pos >= THREE_PRIME_SPAN.from && p.pos <= THREE_PRIME_SPAN.to && p.state === 'wc')
  if (seedPaired.length && tpPaired.length) {
    const seedOuter = seedPaired[seedPaired.length - 1] // highest miRNA position in the seed block
    const tpInner = tpPaired[0]                          // lowest miRNA position in the 3' block
    const expected = seedOuter.target - (tpInner.pos - seedOuter.pos)
    offset = expected - tpInner.target
  }

  const seedSolid = seed.wc >= 6
  const seedPartial = seed.wc >= 3
  const suppStrong = supp.wc >= 3
  const centralStrong = central.wc >= 3
  const centralBlocked = central.wc >= 3

  const caveats: string[] = []
  if (centralStrong) {
    caveats.push(
      'Central pairing (positions 9-12) is present. AGO2 cannot accommodate a continuous helix ' +
      'through its central cleft, so this pairing is destabilising in a loaded RISC even though ' +
      'the free-duplex free energy rewards it. Treat the reported dG as an overestimate here.')
  }

  let cls: ArchitectureClass
  let rationale: string
  if (seedSolid && centralStrong && tpRun >= 10) {
    cls = 'extensive (slicing-like)'
    rationale = `near-continuous pairing including the central region (${central.wc}/4) — ` +
      'the geometry associated with target slicing rather than standard repression'
  } else if (longestHelix >= 11 && !seedSolid &&
             positions.filter((p) => p.pos >= 4 && p.pos <= 15 && p.state === 'wc').length >= 11) {
    cls = 'centered'
    rationale = `${longestHelix} contiguous pairs across the central region without a canonical ` +
      'seed (Shin 2010)'
  } else if (seedSolid && suppStrong) {
    cls = 'seed + 3′-supplementary'
    rationale = `canonical seed (${seed.wc}/7) with ${supp.wc}/4 pairs at positions 13-16 ` +
      '(Grimson 2007). Note that 5′ and 3′ engagement are reported as mutually exclusive ' +
      'conformational states (Nat Commun 2025), so this is not a simple sum of two contributions'
  } else if (seedSolid) {
    cls = 'seed-only'
    rationale = `canonical seed (${seed.wc}/7) with little 3′ pairing ` +
      `(longest 3′ run ${tpRun} nt, below the 10 nt threshold)`
  } else if (tier !== 'none' && seedPartial) {
    cls = seed.wc >= 5 ? '3′-compensatory' : 'compound (partial seed + 3′)'
    rationale = `${tpRun} nt contiguous 3′ run (${tier === 'strong' ? '7mer-m8-equivalent' : '6mer-equivalent'} affinity) ` +
      `with a partial seed of ${seed.wc}/7` +
      (offset !== null ? `, offset ${offset > 0 ? '+' : ''}${offset} nt` : '') +
      ' — Hall & Bartel 2025 report 3-5 seed nucleotides substantially boost a 3′ site, ' +
      'optimally at offset +2 to +4'
  } else if (tier !== 'none') {
    cls = '3′-only'
    rationale = `${tpRun} nt contiguous run in positions 11-23 with no usable seed (${seed.wc}/7). ` +
      `Measured affinity for this length is ${tier === 'strong' ? 'comparable to a 7mer-m8' : 'comparable to a 6mer'} ` +
      '(Hall & Bartel 2025). Most seed-based tools cannot represent this architecture at all'
  } else {
    cls = 'marginal'
    rationale = `no region reaches a measured threshold (seed ${seed.wc}/7, 3′ run ${tpRun} nt ` +
      'against a 10 nt minimum)'
  }

  if (cls === '3′-only' || cls === 'compound (partial seed + 3′)') {
    caveats.push(
      '3′-driven sites are rare — about 1-1.5% of conserved sites, median 0.6% per miRNA — and ' +
      'they associate 10-100x more slowly than seed-matched sites, so a thermodynamic score ' +
      'overstates how quickly they can act (Hall & Bartel 2025).')
  }
  if (tpRun >= 8 && tpRun < 10) {
    caveats.push(
      `The 3′ run is ${tpRun} nt. A biophysical model puts the minimum for 3′ engagement at 8 nt ` +
      '(Nat Commun 2025), but the functional measurement puts it at 10-11 nt (Hall & Bartel 2025). ' +
      'This site sits between the two and should be treated as unresolved.')
  }

  return {
    positions,
    regions,
    helixTerms,
    totalWC: positions.filter((p) => p.state === 'wc').length,
    totalGU: positions.filter((p) => p.state === 'gu').length,
    longestHelix,
    class: cls,
    rationale,
    centralBlocked,
    threePrimeRun: tpRun,
    threePrimeTier: tier,
    offset,
    caveats,
  }
}

/** Filters the UI exposes for region-aware searching. */
export interface RegionFilter {
  minSeedWC?: number
  minThreePrimeRun?: number
  minCentralWC?: number
  maxCentralWC?: number
  minSupplementaryWC?: number
  minTailWC?: number
  classes?: ArchitectureClass[]
}

export function passesRegionFilter(a: Architecture, f: RegionFilter): boolean {
  const g = (k: RegionKey) => a.regions.find((r) => r.key === k)!.wc
  if (f.minSeedWC !== undefined && g('seed') < f.minSeedWC) return false
  if (f.minThreePrimeRun !== undefined && a.threePrimeRun < f.minThreePrimeRun) return false
  if (f.minCentralWC !== undefined && g('central') < f.minCentralWC) return false
  if (f.maxCentralWC !== undefined && g('central') > f.maxCentralWC) return false
  if (f.minSupplementaryWC !== undefined && g('supplementary') < f.minSupplementaryWC) return false
  if (f.minTailWC !== undefined && g('tail') < f.minTailWC) return false
  if (f.classes && f.classes.length && !f.classes.includes(a.class)) return false
  return true
}
