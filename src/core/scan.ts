/**
 * Site scanning: the pipeline that turns (miRNA, target) into annotated sites,
 * and the null-model machinery that turns a pile of sites into a statement that
 * survives review.
 */

import { duplexMFE, toRNA, saltAdjustDG, renderAlignment, type DuplexResult } from './thermo'
import { classifySite, findSeedAnchors, seedMotif, SEED_RANK, type SeedType } from './seed'
import { findAllAnchors } from './noncanonical'
import { analyseArchitecture, passesRegionFilter, type Architecture, type RegionFilter } from './architecture'
import { accessibility } from './fold'
import { generateNull, type NullModel, type RecodeOptions } from './shuffle'
import { summariseNull, benjaminiHochberg, type NullSummary } from './stats'

export interface ScanOptions {
  /** minimum seed class to report */
  minSeed?: SeedType[]
  allowGUInSeed?: boolean
  /** compute dG_open (slow: O(w^3) per site) */
  computeAccessibility?: boolean
  accessibilityFlank?: number
  /** monovalent salt in mol/L; 1.0 = Turner standard state, no adjustment */
  sodiumMolar?: number
  /** window of target sequence handed to the duplex DP around each anchor */
  duplexPadding?: number
  /** cooperativity bonus for sites spaced within this range (Grimson 2007: 8-40 nt) */
  cooperativity?: { minGap: number; maxGap: number; bonus: number } | null
  /**
   * Also discover non-canonical sites (centered, nucleation-bulge,
   * 3'-compensatory). Costs O(target x miRNA) instead of a substring search, so
   * it is off by default. When on, the null model must use the same setting.
   */
  nonCanonical?: boolean
  /** region-aware filtering on the recovered pairing architecture */
  regionFilter?: RegionFilter | null
}

export const DEFAULT_SCAN: Required<Omit<ScanOptions, 'cooperativity' | 'minSeed'>> & {
  cooperativity: NonNullable<ScanOptions['cooperativity']>
  minSeed: SeedType[]
} = {
  minSeed: ['8mer', '7mer-m8', '7mer-A1', '6mer'],
  allowGUInSeed: false,
  computeAccessibility: false,
  accessibilityFlank: 40,
  sodiumMolar: 1.0,
  duplexPadding: 8,
  cooperativity: { minGap: 8, maxGap: 40, bonus: -0.6 },
  nonCanonical: false,
  regionFilter: null,
}

export interface Site {
  mirna: string
  mirnaSeq: string
  transcript: string
  /** target index facing miRNA position 1 */
  anchor: number
  /** 1-based inclusive span of the site in the target, for display */
  from: number
  to: number
  seedType: SeedType
  seedWC: number
  seedGU: number
  supplementary3p: boolean
  seedMotif: string
  dG: number
  dGSalt: number
  dH: number
  dGOpen: number | null
  dGTotal: number
  cooperative: boolean
  alignment: { mirna: string; bonds: string; target: string }
  auContent: number
  duplex: DuplexResult
  architecture: Architecture
}

export function scanOne(
  mirnaName: string, mirnaSeq: string, target: string,
  transcript = 'query', options: ScanOptions = {},
): Site[] {
  const o = { ...DEFAULT_SCAN, ...options }
  const mir = toRNA(mirnaSeq)
  const tgt = toRNA(target)
  const allowed = new Set(o.minSeed)
  if (o.nonCanonical) {
    for (const t of ['centered', 'nucleation-bulge', '3-compensatory'] as SeedType[]) allowed.add(t)
  }
  const hits = o.nonCanonical
    ? findAllAnchors(mir, tgt, { allowGUInSeed: o.allowGUInSeed, nonCanonical: true })
    : findSeedAnchors(mir, tgt).map((a1) => ({
        anchor: a1,
        call: classifySite(mir, tgt, a1, { allowGUInSeed: o.allowGUInSeed }),
      }))
  const sites: Site[] = []

  for (const hit of hits) {
    const a1 = hit.anchor
    const call = hit.call
    if (!allowed.has(call.type)) continue

    const lo = Math.max(0, a1 - mir.length - o.duplexPadding)
    const hi = Math.min(tgt.length, a1 + 1 + o.duplexPadding)
    const window = tgt.slice(lo, hi)
    const duplex = duplexMFE(mir, window)
    if (duplex.empty) continue

    const architecture = analyseArchitecture(mir, window, duplex)
    if (o.regionFilter && !passesRegionFilter(architecture, o.regionFilter)) continue

    const gc = countGC(mir) / mir.length
    const dGSalt = saltAdjustDG(duplex.dG, duplex.dH, gc, o.sodiumMolar)

    const siteStart = Math.max(0, a1 - 7)
    const siteEnd = Math.min(tgt.length - 1, a1)
    const acc = o.computeAccessibility
      ? accessibility(tgt, siteStart, siteEnd, o.accessibilityFlank)
      : null

    sites.push({
      mirna: mirnaName,
      mirnaSeq: mir,
      transcript,
      anchor: a1,
      from: siteStart + 1,
      to: siteEnd + 1,
      seedType: call.type,
      seedWC: call.seedWC,
      seedGU: call.seedGU,
      supplementary3p: call.supplementary3p,
      seedMotif: seedMotif(mir),
      dG: duplex.dG,
      dGSalt,
      dH: duplex.dH,
      dGOpen: acc ? acc.dgOpen : null,
      dGTotal: acc ? Math.round((dGSalt + acc.dgOpen) * 100) / 100 : dGSalt,
      cooperative: false,
      alignment: renderAlignment(mir, window, duplex),
      auContent: auRichness(tgt, siteStart, siteEnd),
      duplex,
      architecture,
    })
  }

  if (o.cooperativity) applyCooperativity(sites, o.cooperativity)
  return sites.sort((a, b) => a.dGTotal - b.dGTotal)
}

function applyCooperativity(
  sites: Site[], coop: NonNullable<ScanOptions['cooperativity']>,
): void {
  const byMir = new Map<string, Site[]>()
  for (const s of sites) {
    const key = `${s.mirna}|${s.transcript}`
    ;(byMir.get(key) ?? byMir.set(key, []).get(key)!).push(s)
  }
  for (const group of byMir.values()) {
    group.sort((a, b) => a.anchor - b.anchor)
    for (let i = 0; i < group.length - 1; i++) {
      const gap = group[i + 1].from - group[i].to - 1
      if (gap >= coop.minGap && gap <= coop.maxGap) {
        for (const s of [group[i], group[i + 1]]) {
          if (!s.cooperative) {
            s.cooperative = true
            s.dGTotal = Math.round((s.dGTotal + coop.bonus) * 100) / 100
          }
        }
      }
    }
  }
}

function countGC(s: string): number {
  let n = 0
  for (const ch of s) if (ch === 'G' || ch === 'C') n++
  return n
}

function auRichness(seq: string, start: number, end: number, win = 30): number {
  const a = Math.max(0, start - win)
  const b = Math.min(seq.length, end + win + 1)
  let au = 0
  for (let i = a; i < b; i++) if (seq[i] === 'A' || seq[i] === 'U') au++
  return Math.round((au / Math.max(1, b - a)) * 1000) / 10
}

/* ------------------------------------------------------------------ *
 * Null-model comparison
 * ------------------------------------------------------------------ */

export interface MiRNARecord { name: string; seq: string; organism?: string }

/**
 * Collapse a miRNA list to one representative per distinct seed (positions 2-8).
 *
 * WHY THIS MATTERS. miR-15a-5p, miR-15b-5p, miR-16-5p, miR-195-5p, miR-424-5p and
 * miR-497-5p all carry the seed AGCAGCA and therefore recognise exactly the same
 * target motif. Counting them as six independent observations turns one motif into
 * six "hits" and six p-values, which is pseudo-replication: it inflates both the
 * apparent site count and the multiple-testing burden while adding no information.
 * The same applies to let-7a/b/c/d/e/f/g/i and miR-98, which share GAGGUAG.
 * Collapsing is on by default for the null statistic; the per-site table still
 * lists every family member so nothing is hidden.
 */
export function collapseBySeed(mirnas: MiRNARecord[]): MiRNARecord[] {
  const seen = new Map<string, MiRNARecord>()
  for (const m of mirnas) {
    const seq = toRNA(m.seq)
    if (seq.length < 8) continue
    const seed = seq.slice(1, 8)
    const prev = seen.get(seed)
    if (!prev || m.name.localeCompare(prev.name) < 0) seen.set(seed, m)
  }
  return [...seen.values()]
}

/** Number of distinct seeds in a miRNA list. */
export function distinctSeeds(mirnas: MiRNARecord[]): number {
  return new Set(mirnas.map((m) => toRNA(m.seq).slice(1, 8)).filter((s) => s.length === 7)).size
}

export interface NullScanOptions extends ScanOptions {
  model: NullModel
  replicates: number
  seed: number
  recode?: RecodeOptions
  /** count only these seed classes towards the statistic */
  countSeedTypes?: SeedType[]
}

export interface PerMiRNAResult {
  mirna: string
  observed: number
  bestDG: number
  summary: NullSummary
  q?: number
}

export interface NullScanResult {
  total: NullSummary
  perMiRNA: PerMiRNAResult[]
  model: NullModel
  replicates: number
  seed: number
  observedSites: Site[]
  elapsedMs: number
}

/** Count sites for one sequence against a whole miRNA panel. */
export function countSites(
  seq: string, mirnas: MiRNARecord[], opts: ScanOptions, countTypes: Set<SeedType>,
): { total: number; perMirna: Map<string, number> } {
  const tgt = toRNA(seq)
  const perMirna = new Map<string, number>()
  let total = 0
  for (const m of mirnas) {
    const mir = toRNA(m.seq)
    if (mir.length < 8) continue
    let c = 0
    const hits = opts.nonCanonical
      ? findAllAnchors(mir, tgt, { allowGUInSeed: opts.allowGUInSeed, nonCanonical: true })
      : findSeedAnchors(mir, tgt).map((a1) => ({
          call: classifySite(mir, tgt, a1, { allowGUInSeed: opts.allowGUInSeed }),
        }))
    for (const h of hits) if (countTypes.has(h.call.type)) c++
    if (c) { perMirna.set(m.name, c); total += c }
  }
  return { total, perMirna }
}

export function runNullScan(
  target: string, mirnas: MiRNARecord[], opts: NullScanOptions,
  onProgress?: (done: number, of: number) => void,
): NullScanResult {
  const t0 = Date.now()
  const countTypes = new Set<SeedType>(opts.countSeedTypes ?? ['8mer', '7mer-m8', '7mer-A1'])
  const obs = countSites(target, mirnas, opts, countTypes)

  const totalDraws: number[] = []
  const perMirnaDraws = new Map<string, number[]>()
  for (const m of mirnas) perMirnaDraws.set(m.name, [])

  for (let r = 0; r < opts.replicates; r++) {
    const nullSeq = generateNull(target, opts.model, opts.seed + r, opts.recode)
    const c = countSites(nullSeq, mirnas, opts, countTypes)
    totalDraws.push(c.total)
    for (const m of mirnas) perMirnaDraws.get(m.name)!.push(c.perMirna.get(m.name) ?? 0)
    onProgress?.(r + 1, opts.replicates)
  }

  const perMiRNA: PerMiRNAResult[] = []
  for (const m of mirnas) {
    const o = obs.perMirna.get(m.name) ?? 0
    const draws = perMirnaDraws.get(m.name)!
    if (o === 0 && draws.every((d) => d === 0)) continue
    perMiRNA.push({
      mirna: m.name,
      observed: o,
      bestDG: NaN,
      summary: summariseNull(o, draws),
    })
  }
  const q = benjaminiHochberg(perMiRNA.map((p) => p.summary.pEnriched))
  perMiRNA.forEach((p, i) => { p.q = q[i] })
  perMiRNA.sort((a, b) => (a.q ?? 1) - (b.q ?? 1) || b.summary.z - a.summary.z)

  const observedSites: Site[] = []
  const top = perMiRNA.slice(0, 40)
  for (const p of top) {
    const rec = mirnas.find((m) => m.name === p.mirna)
    if (!rec) continue
    const s = scanOne(rec.name, rec.seq, target, 'query', opts)
    if (s.length) { p.bestDG = s[0].dGTotal; observedSites.push(...s) }
  }

  return {
    total: summariseNull(obs.total, totalDraws),
    perMiRNA,
    model: opts.model,
    replicates: opts.replicates,
    seed: opts.seed,
    observedSites: observedSites.sort((a, b) => a.dGTotal - b.dGTotal),
    elapsedMs: Date.now() - t0,
  }
}

export { SEED_RANK }
