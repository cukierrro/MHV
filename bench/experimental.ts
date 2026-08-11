/**
 * B5 — discrimination against experimentally determined interactions.
 *
 * The gap the earlier benchmark left open. B1 shows the thermodynamics is
 * implemented correctly; it says nothing about whether the resulting numbers
 * separate real AGO-bound sites from non-sites. This does.
 *
 * DATA — miRBench (Sammut, Gresova, Tzimotoudis, Klimentova, Cechak & Alexiou,
 * Bioinformatics 2025, doi:10.1093/bioinformatics/btaf233), Zenodo record
 * 14501607, CC-BY-4.0. Positives are miRNA–target pairs captured as chimeric
 * reads in Argonaute — physical evidence that the two molecules were ligated in
 * one AGO complex, not a prediction:
 *
 *   AGO2_CLASH_Hejret2023_test        495 positives   CLASH
 *   AGO2_eCLIP_Klimentova2022_test    477 positives   chimeric eCLIP
 *   AGO2_eCLIP_Manakov2022_leftout  10027 positives   chimeric eCLIP
 *
 * Each row gives a 50 nt binding-site sequence and the mature miRNA. Negatives
 * are 1:1 class-balanced and, importantly, frequency-matched: each miRNA appears
 * equally often in both classes, so a classifier cannot score well by memorising
 * which miRNAs are common. That bias is exactly what the miRBench authors built
 * these sets to remove, and it is why an older CLASH benchmark would have
 * flattered any method that keys on miRNA identity.
 *
 * ONLY TEST/LEFT-OUT SPLITS ARE USED. MHV is not trained on anything, but using
 * the held-out splits keeps the numbers comparable to published results.
 *
 * WHAT A FAIR EXPECTATION LOOKS LIKE. MHV is a biophysical scorer, not a trained
 * classifier. Deep models fitted to these very datasets will beat it and should.
 * The question here is narrower and still worth answering: do MHV's scores carry
 * real signal above chance, and how much of that signal is seed pairing versus
 * thermodynamics?
 */

import { readFileSync, writeFileSync, existsSync, mkdirSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'
import { duplexMFE, toRNA } from '../src/core/thermo'
import { findSeedAnchors, classifySite, type SeedType } from '../src/core/seed'
import { accessibility } from '../src/core/fold'
import { auc } from '../src/core/stats'
import { v1SiteEnergy } from './mhv1'

const DATASETS = [
  { key: 'Hejret2023_CLASH', file: 'AGO2_CLASH_Hejret2023_test.tsv.gz', accessibility: true },
  { key: 'Klimentova2022_eCLIP', file: 'AGO2_eCLIP_Klimentova2022_test.tsv.gz', accessibility: true },
  { key: 'Manakov2022_eCLIP', file: 'AGO2_eCLIP_Manakov2022_leftout.tsv.gz', accessibility: false },
]

const SEED_SCORE: Record<SeedType, number> = {
  '8mer': 4, '7mer-m8': 3, '7mer-A1': 2, '6mer': 1,
  'offset-6mer': 0.5, centered: 0.5, 'nucleation-bulge': 0.5, '3-compensatory': 0.5, none: 0,
}

interface Row { gene: string; mir: string; mirName: string; fam: string; label: number }

function load(path: string): Row[] {
  const text = gunzipSync(readFileSync(path)).toString('utf8')
  const lines = text.split('\n').filter((l) => l.trim())
  const head = lines[0].split('\t')
  const ix = (n: string) => head.indexOf(n)
  const iG = ix('gene'); const iR = ix('noncodingRNA')
  const iN = ix('noncodingRNA_name'); const iF = ix('noncodingRNA_fam'); const iL = ix('label')
  const rows: Row[] = []
  for (let i = 1; i < lines.length; i++) {
    const c = lines[i].split('\t')
    const gene = toRNA(c[iG] ?? '')
    const mir = toRNA(c[iR] ?? '')
    if (gene.length < 20 || mir.length < 16) continue
    rows.push({ gene, mir, mirName: c[iN] ?? '', fam: c[iF] ?? '', label: Number(c[iL]) })
  }
  return rows
}

interface Scored {
  label: number
  seed: number
  dG: number
  dGopen: number
  dGtotal: number
  v1: number
  nSites: number
}

function score(r: Row, withAccessibility: boolean): Scored {
  const anchors = findSeedAnchors(r.mir, r.gene)
  let bestSeed = 0
  let bestAnchor = -1
  for (const a of anchors) {
    const s = SEED_SCORE[classifySite(r.mir, r.gene, a).type]
    if (s > bestSeed) { bestSeed = s; bestAnchor = a }
  }
  // Duplex energy over the whole 50 nt site — no seed requirement, so the
  // thermodynamic score is measured independently of the seed score.
  const d = duplexMFE(r.mir, r.gene)
  const dG = d.empty ? 0 : d.dG

  let dGopen = 0
  if (withAccessibility && bestAnchor >= 0) {
    const s = Math.max(0, bestAnchor - 7)
    const e = Math.min(r.gene.length - 1, bestAnchor)
    dGopen = accessibility(r.gene, s, e, 40).dgOpen
  }

  return {
    label: r.label,
    seed: bestSeed,
    dG,
    dGopen,
    dGtotal: dG + dGopen,
    v1: v1SiteEnergy(r.mir, r.gene.slice(0, Math.min(r.gene.length, r.mir.length))),
    nSites: anchors.length,
  }
}

const dataDir = 'bench/data'
mkdirSync('bench/results', { recursive: true })
const out: Record<string, unknown> = {}

for (const ds of DATASETS) {
  const path = `${dataDir}/${ds.file}`
  if (!existsSync(path)) {
    console.log(`skip ${ds.key}: ${path} missing (see bench/data/README.md)`)
    continue
  }
  const rows = load(path)
  console.log(`${ds.key}: ${rows.length} rows (${rows.filter((r) => r.label === 1).length} positive)`)

  const scored: Scored[] = []
  const t0 = Date.now()
  for (let i = 0; i < rows.length; i++) {
    scored.push(score(rows[i], ds.accessibility))
    if ((i + 1) % 2000 === 0) console.log(`  ${i + 1}/${rows.length}`)
  }
  const secs = ((Date.now() - t0) / 1000).toFixed(1)

  const pos = scored.filter((s) => s.label === 1)
  const neg = scored.filter((s) => s.label === 0)
  // AUC convention: higher score = more likely positive, so energies are negated.
  const metrics = {
    n: scored.length,
    nPositive: pos.length,
    seconds: Number(secs),
    auc: {
      seedClass: auc(pos.map((s) => s.seed), neg.map((s) => s.seed)),
      dG: auc(pos.map((s) => -s.dG), neg.map((s) => -s.dG)),
      dGtotal: ds.accessibility
        ? auc(pos.map((s) => -s.dGtotal), neg.map((s) => -s.dGtotal))
        : null,
      siteCount: auc(pos.map((s) => s.nSites), neg.map((s) => s.nSites)),
      mhv1_dG: auc(pos.map((s) => -s.v1), neg.map((s) => -s.v1)),
    },
    seedPresence: {
      positivesWithCanonicalSite: pos.filter((s) => s.seed >= 1).length / pos.length,
      negativesWithCanonicalSite: neg.filter((s) => s.seed >= 1).length / neg.length,
      positivesWith7merPlus: pos.filter((s) => s.seed >= 2).length / pos.length,
      negativesWith7merPlus: neg.filter((s) => s.seed >= 2).length / neg.length,
    },
    meanDG: {
      positive: pos.reduce((a, s) => a + s.dG, 0) / pos.length,
      negative: neg.reduce((a, s) => a + s.dG, 0) / neg.length,
    },
  }
  out[ds.key] = metrics
  console.log(`  AUC seed ${metrics.auc.seedClass.toFixed(3)} · dG ${metrics.auc.dG.toFixed(3)}` +
    (metrics.auc.dGtotal !== null ? ` · dG+open ${metrics.auc.dGtotal.toFixed(3)}` : '') +
    ` · v1 dG ${metrics.auc.mhv1_dG.toFixed(3)}  [${secs}s]`)

  // dump raw scores so the ViennaRNA comparison can reuse the same pairs
  writeFileSync(`bench/results/b5-${ds.key}.json`, JSON.stringify({
    dataset: ds.key,
    rows: rows.map((r, i) => ({
      mir: r.mir, gene: r.gene, label: r.label, fam: r.fam,
      seed: scored[i].seed, dG: scored[i].dG, dGtotal: scored[i].dGtotal, v1: scored[i].v1,
    })),
  }))
}

writeFileSync('bench/results/b5-summary.json', JSON.stringify(out, null, 2))
console.log('\nwrote bench/results/b5-summary.json')
