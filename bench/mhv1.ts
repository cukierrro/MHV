/**
 * MHV v1 energy function, reproduced verbatim from the released
 * `index.html` (github.com/cukierrro/MHV, v1.0) so that the benchmark
 * compares against what actually shipped rather than a paraphrase.
 *
 * Only the identifiers were renamed and the code translated from inline JS to
 * a module; the arithmetic, the table values and the index expressions are
 * byte-for-byte the originals, including `NN_DH['UG/AC'] = -14.88` and the
 * `mrnaRev[len-1-i]` register.
 */

const NN_DH: Record<string, number> = {
  'AA/UU': -6.82, 'AU/UA': -9.38, 'UA/AU': -7.69, 'CU/GA': -10.48, 'AC/UG': -11.40,
  'CA/GU': -10.44, 'GU/CA': -11.40, 'UC/AG': -10.48, 'GA/CU': -12.44, 'UG/AC': -14.88,
  'AG/UC': -13.39, 'GG/CC': -13.39, 'CG/GC': -14.88, 'GC/CG': -14.35, 'CC/GG': -13.39,
  'GU/UG': -13.47, 'UG/GU': -14.59, 'GG/UU': -12.83, 'UU/GG': -12.11,
  AU_init: 3.72, GC_init: 0.0,
}
const NN_DS: Record<string, number> = {
  'AA/UU': -19.0, 'AU/UA': -26.7, 'UA/AU': -20.5, 'CU/GA': -27.2, 'AC/UG': -29.5,
  'CA/GU': -26.9, 'GU/CA': -29.5, 'UC/AG': -27.2, 'GA/CU': -32.5, 'UG/AC': -36.9,
  'AG/UC': -32.7, 'GG/CC': -32.7, 'CG/GC': -36.9, 'GC/CG': -34.9, 'CC/GG': -32.7,
  'GU/UG': -32.5, 'UG/GU': -51.3, 'GG/UU': -37.3, 'UU/GG': -31.4,
  AU_init: 10.5, GC_init: 0.0,
}
const T = 310.15

export function calcDG_1M_v1(mirna: string, mrnaRev: string): number {
  const len = Math.min(mirna.length, mrnaRev.length)
  if (len < 2) return 0
  let dH = 0
  let dS = 0
  const e = mirna[0]
  if (e === 'G' || e === 'C') { dH += NN_DH['GC_init'] || 0; dS += NN_DS['GC_init'] || 0 }
  else { dH += NN_DH['AU_init'] || 3.72; dS += NN_DS['AU_init'] || 10.5 }
  for (let i = 0; i < len - 1; i++) {
    const a = mirna[i]
    const b = mirna[i + 1]
    const c = mrnaRev[len - 1 - i]
    const d = mrnaRev[len - 2 - i]
    if (!c || !d) continue
    const k = `${a}${b}/${c}${d}`
    if (NN_DH[k] !== undefined) { dH += NN_DH[k]; dS += NN_DS[k] }
  }
  return Math.round((dH - T * (dS / 1000)) * 100) / 100
}

export function correctDGForSalt_v1(
  dg1M: number, gcPairs: number, duplexLen: number, targetNa: number,
): number {
  if (!targetNa || Math.abs(targetNa - 1.0) < 0.001) return dg1M
  const fGC = gcPairs / Math.max(duplexLen, 1)
  const lnT = Math.log(targetNa)
  const correction = (0.324 * fGC - 0.468) * lnT + 0.133 * (lnT * lnT)
  return Math.round((dg1M + correction) * 100) / 100
}

/**
 * v1's site scan called calcDG_1M with `tgt` = the target window reversed:
 *   const tgt = mrna.slice(pos, pos+len).split('').reverse().join('')
 * so this wrapper reproduces the full call path from a (miRNA, window) pair.
 */
export function v1SiteEnergy(mirna: string, window: string): number {
  const len = Math.min(mirna.length, window.length)
  const tgt = window.slice(0, len).split('').reverse().join('')
  return calcDG_1M_v1(mirna.slice(0, len), tgt)
}

/** The index expression the register bug turned on, for the corrected variant. */
export function v1SiteEnergyRegisterFixed(mirna: string, window: string): number {
  const len = Math.min(mirna.length, window.length)
  const tgt = window.slice(0, len).split('').reverse().join('')
  const a = mirna.slice(0, len)
  let dH = 0
  let dS = 0
  if (a[0] === 'G' || a[0] === 'C') { /* GC_init = 0 */ }
  else { dH += 3.72; dS += 10.5 }
  for (let i = 0; i < len - 1; i++) {
    const k = `${a[i]}${a[i + 1]}/${tgt[i]}${tgt[i + 1]}`
    if (NN_DH[k] !== undefined) { dH += NN_DH[k]; dS += NN_DS[k] }
  }
  return Math.round((dH - T * (dS / 1000)) * 100) / 100
}
