/**
 * MHV benchmark.
 *
 * The v1 README reported "mean recall 90.0% vs TargetScan 8.0". Recall against
 * another predictor is not a benchmark: it rises monotonically with how many
 * sites you emit, it has no false-positive control, and TargetScan is not
 * ground truth. This suite measures four things that can actually fail:
 *
 *   B1  energy accuracy   — MHV vs ViennaRNA RNAduplex on real miRNA/target
 *                           pairs. External reference implementation.
 *   B2  v1 regression     — the same pairs scored by the shipped v1 function,
 *                           to quantify what the rewrite fixed.
 *   B3  statistical calibration — under the null hypothesis the empirical
 *                           p-values must be uniform. If they are not, every
 *                           significance claim the tool makes is wrong.
 *   B4  detection power   — implant k real seed sites in random sequence and
 *                           measure how often the null model finds them.
 *
 * Stage 1 (this file) writes pairs + MHV/v1 energies to JSON.
 * Stage 2 (bench/vienna.py) adds the ViennaRNA reference.
 * Stage 3 (bench/report.py) computes statistics and writes the report.
 */

import { writeFileSync, mkdirSync } from 'node:fs'
import { duplexMFE, revComp, toRNA } from '../src/core/thermo'
import { findSeedAnchors, classifySite } from '../src/core/seed'
import { countSites, collapseBySeed, type MiRNARecord } from '../src/core/scan'
import { dinucleotideShuffle } from '../src/core/shuffle'
import { makeRng, summariseNull } from '../src/core/stats'
import { byOrganism } from '../src/data/mirbase'
import { v1SiteEnergy, v1SiteEnergyRegisterFixed } from './mhv1'

mkdirSync('bench/results', { recursive: true })

const rng = makeRng(20260811)
const HSA = byOrganism('hsa').filter((m) => m.seq.length >= 20 && m.seq.length <= 24)

function randomSeq(n: number, gc = 0.55): string {
  let s = ''
  for (let i = 0; i < n; i++) {
    const r = rng()
    s += r < gc / 2 ? 'G' : r < gc ? 'C' : r < gc + (1 - gc) / 2 ? 'A' : 'U'
  }
  return s
}

/* ------------------------------------------------------------------ B1/B2 */

interface Pair {
  id: number
  mirna: string
  mirnaSeq: string
  window: string
  seedType: string
  mhv2: number
  v1: number
  v1RegisterFixed: number
}

console.log('B1/B2  building miRNA/target pairs…')
const pairs: Pair[] = []
let id = 0

// (a) perfectly complementary duplexes — the easiest possible case
for (let i = 0; i < 60; i++) {
  const m = HSA[Math.floor(rng() * HSA.length)]
  const seq = toRNA(m.seq)
  pairs.push({
    id: id++, mirna: m.name, mirnaSeq: seq, window: revComp(seq),
    seedType: 'perfect',
    mhv2: duplexMFE(seq, revComp(seq)).dG,
    v1: v1SiteEnergy(seq, revComp(seq)),
    v1RegisterFixed: v1SiteEnergyRegisterFixed(seq, revComp(seq)),
  })
}

// (b) genuine seed sites discovered in random GC-rich sequence, i.e. the
//     realistic case of a seed match with a mismatched 3' end
let guard = 0
while (pairs.length < 400 && guard++ < 200000) {
  const m = HSA[Math.floor(rng() * HSA.length)]
  const seq = toRNA(m.seq)
  const target = randomSeq(300)
  const anchors = findSeedAnchors(seq, target)
  if (!anchors.length) continue
  const a1 = anchors[Math.floor(rng() * anchors.length)]
  const lo = Math.max(0, a1 - seq.length - 6)
  const hi = Math.min(target.length, a1 + 7)
  const win = target.slice(lo, hi)
  if (win.length < seq.length) continue
  pairs.push({
    id: id++, mirna: m.name, mirnaSeq: seq, window: win,
    seedType: classifySite(seq, target, a1).type,
    mhv2: duplexMFE(seq, win).dG,
    v1: v1SiteEnergy(seq, win),
    v1RegisterFixed: v1SiteEnergyRegisterFixed(seq, win),
  })
}

// (c) random non-site pairs
for (let i = 0; i < 100; i++) {
  const m = HSA[Math.floor(rng() * HSA.length)]
  const seq = toRNA(m.seq)
  const win = randomSeq(seq.length + 8)
  pairs.push({
    id: id++, mirna: m.name, mirnaSeq: seq, window: win,
    seedType: 'random',
    mhv2: duplexMFE(seq, win).dG,
    v1: v1SiteEnergy(seq, win),
    v1RegisterFixed: v1SiteEnergyRegisterFixed(seq, win),
  })
}
console.log(`       ${pairs.length} pairs`)

/* ------------------------------------------------------------------ B3 */

console.log('B3     p-value calibration under the null…')
const panel: MiRNARecord[] = collapseBySeed(
  HSA.slice(0, 900).map((m) => ({ name: m.name, seq: m.seq })),
).slice(0, 120)
const countTypes = new Set(['8mer', '7mer-m8', '7mer-A1'] as const) as Set<never>

const calibration: number[] = []
const CAL_TRIALS = 300
const CAL_REPLICATES = 199
for (let t = 0; t < CAL_TRIALS; t++) {
  // Draw the "observed" sequence from the SAME distribution as the null, so
  // any deviation from uniform p is a defect of the machinery, not biology.
  const base = randomSeq(1000)
  const obsSeq = dinucleotideShuffle(base, makeRng(90000 + t))
  const obs = countSites(obsSeq, panel, {}, countTypes as never)
  const draws: number[] = []
  for (let r = 0; r < CAL_REPLICATES; r++) {
    draws.push(countSites(dinucleotideShuffle(base, makeRng(t * 1000 + r)), panel, {}, countTypes as never).total)
  }
  calibration.push(summariseNull(obs.total, draws).pEnriched)
  if ((t + 1) % 50 === 0) console.log(`       ${t + 1}/${CAL_TRIALS}`)
}

/* ------------------------------------------------------------------ B4 */

console.log('B4     detection power…')
interface PowerPoint { implanted: number; detected: number; trials: number; medianP: number }
const power: PowerPoint[] = []
const POWER_TRIALS = 60
const POWER_REPLICATES = 199
const probe = HSA.find((m) => m.name === 'hsa-miR-15a-5p')!
const probePanel = [...panel.slice(0, 119), { name: probe.name, seq: probe.seq }]

for (const k of [0, 1, 2, 3, 5, 8]) {
  let detected = 0
  const ps: number[] = []
  for (let t = 0; t < POWER_TRIALS; t++) {
    const base = randomSeq(1000)
    const motif = revComp(toRNA(probe.seq).slice(1, 8)) + 'A'
    let seq = base
    for (let i = 0; i < k; i++) {
      const at = 40 + Math.floor(rng() * (seq.length - 100))
      seq = seq.slice(0, at) + motif + seq.slice(at + motif.length)
    }
    const obs = countSites(seq, probePanel, {}, countTypes as never)
    const draws: number[] = []
    for (let r = 0; r < POWER_REPLICATES; r++) {
      draws.push(countSites(dinucleotideShuffle(seq, makeRng(t * 7919 + r)), probePanel, {}, countTypes as never).total)
    }
    const p = summariseNull(obs.total, draws).pEnriched
    ps.push(p)
    if (p <= 0.05) detected++
  }
  ps.sort((a, b) => a - b)
  power.push({ implanted: k, detected, trials: POWER_TRIALS, medianP: ps[Math.floor(ps.length / 2)] })
  console.log(`       k=${k}: ${detected}/${POWER_TRIALS} detected at p<=0.05`)
}

writeFileSync('bench/results/stage1.json', JSON.stringify({
  generated: new Date().toISOString(),
  pairs,
  calibration,
  calibrationTrials: CAL_TRIALS,
  calibrationReplicates: CAL_REPLICATES,
  power,
  panelSize: panel.length,
}, null, 1))

console.log('\nwrote bench/results/stage1.json')
