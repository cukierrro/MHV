/**
 * Null-model sequence generators.
 *
 * Three nulls, because they answer three different questions:
 *
 *  1. mononucleotide shuffle  — controls base composition only
 *  2. dinucleotide shuffle    — controls composition AND dinucleotide bias
 *                               (Altschul & Erikson 1985 / Kandel et al. 1996)
 *  3. synonymous recoding     — controls the encoded PROTEIN, i.e. it asks
 *                               "of all the sequences that could encode this
 *                               polypeptide, is the one the manufacturer chose
 *                               unusual?" This is the only null that is
 *                               meaningful for a codon-optimised therapeutic
 *                               mRNA, and no existing miRNA target tool has it.
 */

import { makeRng } from './stats'
import { CODON_TABLE, HUMAN_CODON_USAGE, SYNONYMS } from './codon'

export type NullModel = 'mono' | 'dinuc' | 'synonymous'

export function mononucleotideShuffle(seq: string, rng: () => number): string {
  const a = [...seq]
  for (let i = a.length - 1; i > 0; i--) {
    const j = Math.floor(rng() * (i + 1))
    ;[a[i], a[j]] = [a[j], a[i]]
  }
  return a.join('')
}

/**
 * Altschul-Erikson dinucleotide-preserving shuffle.
 * Builds a random Eulerian walk over the dinucleotide graph: pick a random
 * last-edge spanning tree rooted at the final symbol, shuffle the remaining
 * edges of each vertex, then traverse.
 */
export function dinucleotideShuffle(seq: string, rng: () => number): string {
  if (seq.length < 3) return seq
  const first = seq[0]
  const last = seq[seq.length - 1]

  const edges = new Map<string, string[]>()
  for (let i = 0; i < seq.length - 1; i++) {
    const from = seq[i]
    if (!edges.has(from)) edges.set(from, [])
    edges.get(from)!.push(seq[i + 1])
  }

  const vertices = [...edges.keys()]
  let lastEdge = new Map<string, string>()

  // Rejection-sample a last-edge assignment whose paths all reach `last`.
  for (let attempt = 0; attempt < 1000; attempt++) {
    lastEdge = new Map()
    for (const v of vertices) {
      if (v === last) continue
      const opts = edges.get(v)!
      lastEdge.set(v, opts[Math.floor(rng() * opts.length)])
    }
    if (connectedToLast(lastEdge, vertices, last)) break
  }

  const order = new Map<string, string[]>()
  for (const v of vertices) {
    const rest = [...edges.get(v)!]
    const le = lastEdge.get(v)
    if (le !== undefined) {
      const at = rest.indexOf(le)
      if (at >= 0) rest.splice(at, 1)
    }
    for (let i = rest.length - 1; i > 0; i--) {
      const j = Math.floor(rng() * (i + 1))
      ;[rest[i], rest[j]] = [rest[j], rest[i]]
    }
    if (le !== undefined) rest.push(le)
    order.set(v, rest)
  }

  const idx = new Map<string, number>(vertices.map((v) => [v, 0]))
  let out = first
  let cur = first
  for (let step = 0; step < seq.length - 1; step++) {
    const list = order.get(cur)
    if (!list) break
    const k = idx.get(cur)!
    if (k >= list.length) break
    const next = list[k]
    idx.set(cur, k + 1)
    out += next
    cur = next
  }
  return out.length === seq.length ? out : seq
}

function connectedToLast(lastEdge: Map<string, string>, vertices: string[], last: string): boolean {
  for (const v of vertices) {
    if (v === last) continue
    const seen = new Set<string>()
    let cur: string | undefined = v
    while (cur !== undefined && cur !== last) {
      if (seen.has(cur)) return false
      seen.add(cur)
      cur = lastEdge.get(cur)
    }
    if (cur !== last) return false
  }
  return true
}

export interface RecodeOptions {
  /** 'usage' samples codons in proportion to human usage (default);
   *  'uniform' samples synonymous codons uniformly. */
  weighting?: 'usage' | 'uniform'
  /** keep the first codon (start) and the stop codon fixed */
  preserveTermini?: boolean
}

/**
 * Generate a synonymous recoding of a coding sequence: a different nucleotide
 * sequence encoding exactly the same protein.
 */
export function synonymousRecode(
  cds: string, rng: () => number, opts: RecodeOptions = {},
): string {
  const weighting = opts.weighting ?? 'usage'
  const preserve = opts.preserveTermini ?? true
  const seq = cds.toUpperCase().replace(/U/g, 'T')
  const n = Math.floor(seq.length / 3)
  let out = ''
  for (let c = 0; c < n; c++) {
    const codon = seq.slice(c * 3, c * 3 + 3)
    const aa = CODON_TABLE[codon]
    const isTerminus = preserve && (c === 0 || aa === '*')
    if (!aa || isTerminus) { out += codon; continue }
    const options = SYNONYMS[aa]
    if (!options || options.length === 1) { out += codon; continue }
    out += weighting === 'uniform'
      ? options[Math.floor(rng() * options.length)]
      : sampleByUsage(options, rng)
  }
  out += seq.slice(n * 3)
  return out.replace(/T/g, 'U')
}

function sampleByUsage(codons: string[], rng: () => number): string {
  let total = 0
  for (const c of codons) total += HUMAN_CODON_USAGE[c] ?? 0
  if (total <= 0) return codons[Math.floor(rng() * codons.length)]
  let r = rng() * total
  for (const c of codons) {
    r -= HUMAN_CODON_USAGE[c] ?? 0
    if (r <= 0) return c
  }
  return codons[codons.length - 1]
}

/** Translate a coding sequence to single-letter amino acids. */
export function translate(cds: string): string {
  const seq = cds.toUpperCase().replace(/U/g, 'T')
  let out = ''
  for (let i = 0; i + 2 < seq.length; i += 3) out += CODON_TABLE[seq.slice(i, i + 3)] ?? 'X'
  return out
}

export function generateNull(
  seq: string, model: NullModel, seed: number, opts: RecodeOptions = {},
): string {
  const rng = makeRng(seed)
  switch (model) {
    case 'mono': return mononucleotideShuffle(seq, rng)
    case 'dinuc': return dinucleotideShuffle(seq, rng)
    case 'synonymous': return synonymousRecode(seq, rng, opts)
  }
}

/** Composition check used by the tests and shown in the UI as a sanity readout. */
export function composition(seq: string): Record<string, number> {
  const c: Record<string, number> = { A: 0, C: 0, G: 0, U: 0 }
  for (const ch of seq.toUpperCase().replace(/T/g, 'U')) if (ch in c) c[ch]++
  return c
}

export function dinucleotideCounts(seq: string): Record<string, number> {
  const s = seq.toUpperCase().replace(/T/g, 'U')
  const c: Record<string, number> = {}
  for (let i = 0; i < s.length - 1; i++) {
    const k = s.slice(i, i + 2)
    c[k] = (c[k] ?? 0) + 1
  }
  return c
}
