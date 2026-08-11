/// <reference lib="webworker" />
/**
 * Null-model scanning off the main thread. A full-miRNAome run is
 * 2,656 miRNAs x (1 + replicates) sequence scans; at 1,000 replicates that is
 * ~2.7 million seed searches and would freeze the UI for minutes.
 */

import { countSites, type MiRNARecord } from '../core/scan'
import { generateNull, type NullModel, type RecodeOptions } from '../core/shuffle'
import { summariseNull, benjaminiHochberg } from '../core/stats'
import type { SeedType } from '../core/seed'

export interface ScanRequest {
  kind: 'null-scan'
  target: string
  mirnas: MiRNARecord[]
  model: NullModel
  replicates: number
  seed: number
  allowGUInSeed: boolean
  countSeedTypes: SeedType[]
  recode?: RecodeOptions
}

export interface ScanProgress { kind: 'progress'; done: number; of: number; elapsedMs: number }

export interface ScanDone {
  kind: 'done'
  total: ReturnType<typeof summariseNull>
  nullDraws: number[]
  perMiRNA: Array<{
    mirna: string
    observed: number
    nullMean: number
    nullSd: number
    z: number
    pEnriched: number
    pDepleted: number
    q: number
  }>
  observedTotal: number
  elapsedMs: number
}

self.onmessage = (ev: MessageEvent<ScanRequest>) => {
  const req = ev.data
  if (req.kind !== 'null-scan') return
  const t0 = Date.now()
  const countTypes = new Set<SeedType>(req.countSeedTypes)
  const opts = { allowGUInSeed: req.allowGUInSeed }

  const obs = countSites(req.target, req.mirnas, opts, countTypes)
  const totalDraws: number[] = []
  const per = new Map<string, number[]>()
  for (const m of req.mirnas) per.set(m.name, [])

  let lastPing = 0
  for (let r = 0; r < req.replicates; r++) {
    const nullSeq = generateNull(req.target, req.model, req.seed + r, req.recode)
    const c = countSites(nullSeq, req.mirnas, opts, countTypes)
    totalDraws.push(c.total)
    for (const m of req.mirnas) per.get(m.name)!.push(c.perMirna.get(m.name) ?? 0)
    const now = Date.now()
    if (now - lastPing > 120 || r === req.replicates - 1) {
      lastPing = now
      const msg: ScanProgress = { kind: 'progress', done: r + 1, of: req.replicates, elapsedMs: now - t0 }
      ;(self as unknown as Worker).postMessage(msg)
    }
  }

  const rows: ScanDone['perMiRNA'] = []
  const pvals: number[] = []
  for (const m of req.mirnas) {
    const draws = per.get(m.name)!
    const o = obs.perMirna.get(m.name) ?? 0
    if (o === 0 && draws.every((d) => d === 0)) continue
    const s = summariseNull(o, draws)
    rows.push({
      mirna: m.name,
      observed: o,
      nullMean: s.nullMean,
      nullSd: s.nullSd,
      z: s.z,
      pEnriched: s.pEnriched,
      pDepleted: s.pDepleted,
      q: 1,
    })
    pvals.push(s.pEnriched)
  }
  const q = benjaminiHochberg(pvals)
  rows.forEach((r, i) => { r.q = q[i] })
  rows.sort((a, b) => a.q - b.q || b.z - a.z)

  const done: ScanDone = {
    kind: 'done',
    total: summariseNull(obs.total, totalDraws),
    nullDraws: totalDraws,
    perMiRNA: rows,
    observedTotal: obs.total,
    elapsedMs: Date.now() - t0,
  }
  ;(self as unknown as Worker).postMessage(done)
}
