/**
 * Standard genetic code and Homo sapiens codon usage.
 * Usage frequencies are per-thousand values from the Codon Usage Database
 * (Nakamura et al., NAR 2000), Homo sapiens [gbpri].
 * Used only to weight the synonymous null model.
 */

export const CODON_TABLE: Record<string, string> = (() => {
  const bases = 'TCAG'
  const aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
  const t: Record<string, string> = {}
  let k = 0
  for (const a of bases) for (const b of bases) for (const c of bases) t[a + b + c] = aas[k++]
  return t
})()

export const SYNONYMS: Record<string, string[]> = (() => {
  const s: Record<string, string[]> = {}
  for (const [codon, aa] of Object.entries(CODON_TABLE)) {
    ;(s[aa] ??= []).push(codon)
  }
  return s
})()

export const HUMAN_CODON_USAGE: Record<string, number> = {
  TTT: 17.6, TTC: 20.3, TTA: 7.7, TTG: 12.9,
  CTT: 13.2, CTC: 19.6, CTA: 7.2, CTG: 39.6,
  ATT: 16.0, ATC: 20.8, ATA: 7.5, ATG: 22.0,
  GTT: 11.0, GTC: 14.5, GTA: 7.1, GTG: 28.1,
  TCT: 15.2, TCC: 17.7, TCA: 12.2, TCG: 4.4,
  CCT: 17.5, CCC: 19.8, CCA: 16.9, CCG: 6.9,
  ACT: 13.1, ACC: 18.9, ACA: 15.1, ACG: 6.1,
  GCT: 18.4, GCC: 27.7, GCA: 15.8, GCG: 7.4,
  TAT: 12.2, TAC: 15.3, TAA: 1.0, TAG: 0.8,
  CAT: 10.9, CAC: 15.1, CAA: 12.3, CAG: 34.2,
  AAT: 17.0, AAC: 19.1, AAA: 24.4, AAG: 31.9,
  GAT: 21.8, GAC: 25.1, GAA: 29.0, GAG: 39.6,
  TGT: 10.6, TGC: 12.6, TGA: 1.6, TGG: 13.2,
  CGT: 4.5, CGC: 10.4, CGA: 6.2, CGG: 11.4,
  AGT: 12.1, AGC: 19.5, AGA: 12.2, AGG: 12.0,
  GGT: 10.8, GGC: 22.2, GGA: 16.5, GGG: 16.5,
}

/** Codon Adaptation Index-style relative adaptiveness, per amino acid. */
export function relativeAdaptiveness(codon: string): number {
  const aa = CODON_TABLE[codon]
  if (!aa) return 0
  const fam = SYNONYMS[aa]
  const max = Math.max(...fam.map((c) => HUMAN_CODON_USAGE[c] ?? 0))
  return max > 0 ? (HUMAN_CODON_USAGE[codon] ?? 0) / max : 0
}

/** Codon Adaptation Index of a coding sequence (geometric mean of w). */
export function cai(cds: string): number {
  const seq = cds.toUpperCase().replace(/U/g, 'T')
  let sum = 0
  let n = 0
  for (let i = 0; i + 2 < seq.length; i += 3) {
    const c = seq.slice(i, i + 3)
    const aa = CODON_TABLE[c]
    if (!aa || aa === '*' || SYNONYMS[aa].length === 1) continue
    const w = relativeAdaptiveness(c)
    if (w > 0) { sum += Math.log(w); n++ }
  }
  return n ? Math.exp(sum / n) : NaN
}

export function isCodingSequence(seq: string): boolean {
  const s = seq.toUpperCase().replace(/U/g, 'T').replace(/[^ACGT]/g, '')
  if (s.length < 60 || s.length % 3 !== 0) return false
  if (!s.startsWith('ATG')) return false
  const stops = new Set(['TAA', 'TAG', 'TGA'])
  for (let i = 0; i < s.length - 3; i += 3) if (stops.has(s.slice(i, i + 3))) return false
  return stops.has(s.slice(-3))
}
