/**
 * Null-model runner with a transparent fallback.
 *
 * The point of MHV is that you download one HTML file and open it. That means
 * the page runs from a `file://` origin, and Chromium refuses to start a module
 * Worker from a blob: URL in that context — `new Worker(...)` constructs fine
 * and then fails asynchronously via onerror, so a naive implementation just
 * hangs with a progress bar at zero. (Verified in the headless smoke test:
 * "worker onerror" under file://, works under http://.)
 *
 * So: try the worker, and if it does not produce its first progress message
 * quickly, fall back to a chunked main-thread run that yields to the event loop
 * between batches. Same code path, same results, same RNG seed — the only
 * difference is which thread it runs on, which the UI reports honestly.
 */

import { countSites, type MiRNARecord } from './scan'
import { generateNull, type NullModel, type RecodeOptions } from './shuffle'
import { summariseNull, benjaminiHochberg, type NullSummary } from './stats'
import type { SeedType } from './seed'

export interface NullRequest {
  target: string
  mirnas: MiRNARecord[]
  model: NullModel
  replicates: number
  seed: number
  allowGUInSeed: boolean
  countSeedTypes: SeedType[]
  recode?: RecodeOptions
}

export interface NullOutcome {
  total: NullSummary
  nullDraws: number[]
  observedTotal: number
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
  elapsedMs: number
  ranOn: 'worker' | 'main-thread'
}

export interface RunHandle { cancel(): void }

export function runNullModel(
  req: NullRequest,
  makeWorker: () => Worker,
  onProgress: (done: number, of: number) => void,
  onDone: (out: NullOutcome) => void,
  onFallback?: () => void,
): RunHandle {
  let settled = false
  let sawProgress = false
  let worker: Worker | null = null
  let cancelled = false

  const finish = (out: NullOutcome) => {
    if (settled || cancelled) return
    settled = true
    worker?.terminate()
    onDone(out)
  }

  const goMainThread = () => {
    if (settled || cancelled) return
    worker?.terminate()
    worker = null
    onFallback?.()
    runChunked(req, onProgress, (o) => finish({ ...o, ranOn: 'main-thread' }), () => cancelled)
  }

  try {
    worker = makeWorker()
    worker.onerror = goMainThread
    worker.onmessageerror = goMainThread
    worker.onmessage = (ev: MessageEvent) => {
      const d = ev.data as { kind: string } & Record<string, unknown>
      if (d.kind === 'progress') {
        sawProgress = true
        onProgress(d.done as number, d.of as number)
      } else if (d.kind === 'done') {
        finish({ ...(d as unknown as Omit<NullOutcome, 'ranOn'>), ranOn: 'worker' })
      }
    }
    worker.postMessage({ kind: 'null-scan', ...req })
    // If the worker cannot start (file:// blob restriction), onerror may fire
    // without ever delivering a message; this timer catches the silent case too.
    setTimeout(() => { if (!sawProgress && !settled) goMainThread() }, 1500)
  } catch {
    goMainThread()
  }

  return { cancel() { cancelled = true; settled = true; worker?.terminate() } }
}

/** Chunked main-thread implementation that keeps the UI responsive. */
function runChunked(
  req: NullRequest,
  onProgress: (done: number, of: number) => void,
  onDone: (out: Omit<NullOutcome, 'ranOn'>) => void,
  isCancelled: () => boolean,
): void {
  const t0 = Date.now()
  const countTypes = new Set<SeedType>(req.countSeedTypes)
  const opts = { allowGUInSeed: req.allowGUInSeed }
  const obs = countSites(req.target, req.mirnas, opts, countTypes)

  const totalDraws: number[] = []
  const per = new Map<string, number[]>()
  for (const m of req.mirnas) per.set(m.name, [])

  let r = 0
  const BUDGET_MS = 24 // stay well inside one frame

  const step = () => {
    if (isCancelled()) return
    const start = Date.now()
    while (r < req.replicates && Date.now() - start < BUDGET_MS) {
      const nullSeq = generateNull(req.target, req.model, req.seed + r, req.recode)
      const c = countSites(nullSeq, req.mirnas, opts, countTypes)
      totalDraws.push(c.total)
      for (const m of req.mirnas) per.get(m.name)!.push(c.perMirna.get(m.name) ?? 0)
      r++
    }
    onProgress(r, req.replicates)
    if (r < req.replicates) {
      setTimeout(step, 0)
      return
    }

    const rows: NullOutcome['perMiRNA'] = []
    const pvals: number[] = []
    for (const m of req.mirnas) {
      const draws = per.get(m.name)!
      const o = obs.perMirna.get(m.name) ?? 0
      if (o === 0 && draws.every((d) => d === 0)) continue
      const s = summariseNull(o, draws)
      rows.push({
        mirna: m.name, observed: o, nullMean: s.nullMean, nullSd: s.nullSd,
        z: s.z, pEnriched: s.pEnriched, pDepleted: s.pDepleted, q: 1,
      })
      pvals.push(s.pEnriched)
    }
    const q = benjaminiHochberg(pvals)
    rows.forEach((row, i) => { row.q = q[i] })
    rows.sort((a, b) => a.q - b.q || b.z - a.z)

    onDone({
      total: summariseNull(obs.total, totalDraws),
      nullDraws: totalDraws,
      observedTotal: obs.total,
      perMiRNA: rows,
      elapsedMs: Date.now() - t0,
    })
  }
  setTimeout(step, 0)
}
