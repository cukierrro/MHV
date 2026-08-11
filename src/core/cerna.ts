/**
 * Competitive endogenous RNA (sponge) stoichiometry.
 *
 * MHV v1 had a "sponge module" that converted dG straight into an association
 * constant and reported near-total sequestration for essentially any input.
 * Two problems: it inherited a dG that was ~4 kcal/mol too favourable before
 * the register bug is even considered (a 1000x error in Ka), and it never
 * compared the result against the measured threshold at which competition
 * actually derepresses targets.
 *
 * v2 keeps the equilibrium model but anchors it to the empirical thresholds
 * from Denzler et al., Mol Cell 2016 (64:565-579), who titrated added target
 * sites in mouse ESCs and primary hepatocytes and measured where derepression
 * of endogenous targets becomes detectable:
 *
 *   embryonic stem cells   ~0.9-2.8 x 10^4 ADDED sites per cell
 *   primary hepatocytes    >2.1 x 10^5 ADDED sites per cell
 *
 * Those thresholds exceed the copy number of the miRNA itself, which is the
 * whole point: sponging is a stoichiometric phenomenon, not an affinity one.
 */

import { ka } from './thermo'

export const AVOGADRO = 6.02214076e23

/** Published derepression thresholds, added target sites per cell. */
export const DENZLER_THRESHOLDS = {
  esc: { low: 0.9e4, high: 2.8e4, label: 'mESC (Denzler 2016)' },
  hepatocyte: { low: 2.1e5, high: 2.1e5, label: 'primary hepatocyte (Denzler 2016)' },
} as const

export type ThresholdKey = keyof typeof DENZLER_THRESHOLDS

export interface SpongeInput {
  /** copies of the miRNA (or miRNA family) per cell */
  mirnaCopies: number
  /** copies of the competing (exogenous) transcript per cell */
  competitorCopies: number
  /** number of binding sites for this miRNA on ONE competitor molecule */
  sitesPerCompetitor: number
  /** free energies of those sites, kcal/mol */
  siteDGs: number[]
  /** cell volume in cubic micrometres (HeLa ~2400, hepatocyte ~5000, lymphocyte ~200) */
  cellVolumeUm3: number
  /** aggregate endogenous site abundance per cell, if known */
  endogenousSites?: number
  threshold?: ThresholdKey
}

export interface SpongeResult {
  addedSites: number
  /** effective dissociation constant of the competitor ensemble, in copies/cell */
  kdCopies: number
  freeMirna: number
  boundMirna: number
  fractionSequestered: number
  /** added sites expressed as a multiple of the Denzler threshold */
  thresholdRatio: number
  thresholdLabel: string
  /** copies of competitor per cell required to reach the threshold */
  copiesNeededForThreshold: number
  verdict: 'below-threshold' | 'near-threshold' | 'above-threshold'
  notes: string[]
}

export function molarToCopies(molar: number, cellVolumeUm3: number): number {
  return molar * AVOGADRO * cellVolumeUm3 * 1e-15
}
export function copiesToMolar(copies: number, cellVolumeUm3: number): number {
  return copies / (AVOGADRO * cellVolumeUm3 * 1e-15)
}

export function analyseSponge(input: SpongeInput): SpongeResult {
  const {
    mirnaCopies, competitorCopies, sitesPerCompetitor, siteDGs,
    cellVolumeUm3, threshold = 'esc',
  } = input

  const notes: string[] = []
  const addedSites = competitorCopies * sitesPerCompetitor

  // Effective Kd of the site ensemble: sites act in parallel, so association
  // constants add. Using the sum makes the strongest site dominate, which is
  // the intended behaviour.
  const sumKa = siteDGs.length
    ? siteDGs.reduce((acc, dg) => acc + ka(dg), 0) / siteDGs.length
    : 0
  const kdMolar = sumKa > 0 ? 1 / sumKa : Infinity
  const kdCopies = Number.isFinite(kdMolar) ? molarToCopies(kdMolar, cellVolumeUm3) : Infinity

  // Single-site competitive equilibrium:
  //   free + free*S/(Kd+free) = total   =>  free^2 + (Kd + S - total)free - total*Kd = 0
  let freeMirna = mirnaCopies
  if (Number.isFinite(kdCopies) && addedSites > 0) {
    const b = kdCopies + addedSites - mirnaCopies
    const c = -mirnaCopies * kdCopies
    const disc = b * b - 4 * c
    freeMirna = disc > 0 ? (-b + Math.sqrt(disc)) / 2 : 0
  }
  freeMirna = Math.max(0, Math.min(mirnaCopies, freeMirna))
  const boundMirna = mirnaCopies - freeMirna

  const t = DENZLER_THRESHOLDS[threshold]
  const thresholdRatio = addedSites / t.low
  const copiesNeededForThreshold = sitesPerCompetitor > 0 ? t.low / sitesPerCompetitor : Infinity

  let verdict: SpongeResult['verdict'] = 'below-threshold'
  if (thresholdRatio >= 1) verdict = 'above-threshold'
  else if (thresholdRatio >= 0.3) verdict = 'near-threshold'

  if (verdict === 'below-threshold') {
    notes.push(
      `Added sites (${fmt(addedSites)}) are below the measured derepression threshold ` +
      `of ${fmt(t.low)} sites/cell in ${t.label}. Under this model the competitor is ` +
      `not expected to produce detectable derepression regardless of affinity.`,
    )
  }
  if (input.endogenousSites && input.endogenousSites > 0) {
    const pct = (addedSites / input.endogenousSites) * 100
    notes.push(
      `Added sites are ${pct.toFixed(2)}% of the stated endogenous site pool. ` +
      `Denzler 2016 found derepression required an addition on the order of ` +
      `10-30% of the aggregate target pool.`,
    )
  }
  if (mirnaCopies > 0 && addedSites < mirnaCopies) {
    notes.push(
      `Added sites (${fmt(addedSites)}) do not even reach the miRNA copy number ` +
      `(${fmt(mirnaCopies)}); the competitor cannot titrate a majority of the pool.`,
    )
  }
  notes.push(
    'Occupancy is computed at equilibrium and ignores RISC loading kinetics, ' +
    'turnover and subcellular compartmentalisation.',
  )

  return {
    addedSites,
    kdCopies,
    freeMirna,
    boundMirna,
    fractionSequestered: mirnaCopies > 0 ? boundMirna / mirnaCopies : 0,
    thresholdRatio,
    thresholdLabel: t.label,
    copiesNeededForThreshold,
    verdict,
    notes,
  }
}

/**
 * Inverse question, which is the one worth reporting in a paper:
 * how many copies of the competitor per cell would be required before this
 * mechanism could matter?
 */
export function copiesRequired(sitesPerCompetitor: number, threshold: ThresholdKey = 'esc'): number {
  const t = DENZLER_THRESHOLDS[threshold]
  return sitesPerCompetitor > 0 ? t.low / sitesPerCompetitor : Infinity
}

/** Reference miRNA abundances for orientation in the UI (copies per cell). */
export const REFERENCE_MIRNA_ABUNDANCE = [
  { label: 'abundant miRNA, e.g. miR-21 in many lines', copies: 30000 },
  { label: 'miR-294 in mESC (Denzler 2016, measured)', copies: 57000 },
  { label: 'miR-122 in hepatocytes (Denzler 2016, measured)', copies: 140000 },
  { label: 'miR-293 in mESC (Denzler 2016, measured)', copies: 2600 },
  { label: 'typical mid-abundance miRNA', copies: 1000 },
]

function fmt(x: number): string {
  if (!Number.isFinite(x)) return 'infinite'
  if (x >= 1e5) return x.toExponential(2)
  return Math.round(x).toLocaleString('en-US')
}
